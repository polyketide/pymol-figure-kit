#!/usr/bin/env python3
"""camera_solver.py — Coupled 2D-Visibility / Dash-Legibility / Label-Seating Camera Optimizer.

Combines Route-2 motif priors (`motif_frames.py`) with Route-1 vectorized NumPy 2D orthographic
scoring to select an occlusion-free, foreshortening-aware view + safe near-plane slab + exact
aspect-ratio framing (zero clipped sticks, zero guessed `orient`/`zoom`).
"""
from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import numpy as np

from .motif_frames import MotifFrame
from .pdb_io import StructureModel
from .residue_selector import SelectionPlan


def _rot_axis(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    a = axis / max(float(np.linalg.norm(axis)), 1e-12)
    c, s = math.cos(angle_rad), math.sin(angle_rad)
    ux, uy, uz = a
    K = np.array([[0.0, -uz, uy], [uz, 0.0, -ux], [-uy, ux, 0.0]], dtype=np.float64)
    return np.eye(3) + s * K + (1.0 - c) * (K @ K)


def _generate_candidates(motif: MotifFrame) -> List[Tuple[np.ndarray, float]]:
    """Generate candidate right-handed world->camera rotation matrices R (cols=[X,Y,Z]) + prior penalty."""
    R0 = motif.R0
    cands: List[Tuple[np.ndarray, float]] = []

    if motif.search_mode == "seam_360":
        # Rotate fully around the A->B seam X-axis so we find the clearest look down the seam
        x_ax = R0[:, 0]
        for deg in range(0, 360, 10):
            R_spin = _rot_axis(x_ax, math.radians(deg)) @ R0
            for pitch in (-15, 0, 15):
                R_p = _rot_axis(R_spin[:, 1], math.radians(pitch)) @ R_spin
                # Keep partner A on left (-X), small penalty for steep pitch
                cands.append((R_p, 0.01 * abs(pitch)))
        return cands

    if motif.search_mode == "local_one_side":
        # e.g. Heme side-elevation: keep distal up (+Y), scan azimuth around Y and mild elevation/roll
        hemispheres = [R0]
    else:
        # Check BOTH front (+Z0) and back (-Z0 rotated 180 deg around X0 so +X left/right polarity stays intact!)
        R_flip = np.column_stack([R0[:, 0], -R0[:, 1], -R0[:, 2]])
        hemispheres = [R0, R_flip]

    for R_base in hemispheres:
        # 5x5 pitch/yaw cone within +/-32 deg + 3 roll angles (-18, 0, +18)
        for pitch in (-30, -15, 0, 15, 30):
            for yaw in (-32, -16, 0, 16, 32):
                R_py = _rot_axis(R_base[:, 1], math.radians(yaw)) @ _rot_axis(R_base[:, 0], math.radians(pitch)) @ R_base
                for roll in (-16, 0, 16):
                    R_full = _rot_axis(R_py[:, 2], math.radians(roll)) @ R_py
                    prior_pen = 0.008 * (abs(pitch) + abs(yaw) + 0.7 * abs(roll))
                    cands.append((R_full, prior_pen))
    return cands


def _seg_intersect_2d(p1: np.ndarray, p2: np.ndarray, q1: np.ndarray, q2: np.ndarray) -> bool:
    """Strict interior 2D segment intersection (ignoring shared endpoints)."""
    if np.linalg.norm(p1 - q1) < 1e-3 or np.linalg.norm(p1 - q2) < 1e-3:
        return False
    if np.linalg.norm(p2 - q1) < 1e-3 or np.linalg.norm(p2 - q2) < 1e-3:
        return False

    def _ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) > (b[1] - a[1]) * (c[0] - a[0])

    return (_ccw(p1, q1, q2) != _ccw(p2, q1, q2)) and (_ccw(p1, p2, q1) != _ccw(p1, p2, q2))


def solve_optimal_camera(
    model: StructureModel,
    plan: SelectionPlan,
    motif: MotifFrame,
    width: int,
    height: int,
    *,
    margin_A: float = 2.6,
    far_pad_A: float = 14.0,
) -> Dict[str, object]:
    """Score ~150-220 motif-seeded views in pure NumPy and return optimal PyMOL 18-tuple view + breakdown."""
    # Gather drawn geometry sets
    lig_xyz = (
        np.vstack([model.residue_coords(lk) for lk in plan.ligand_keys])
        if plan.ligand_keys else np.zeros((0, 3), dtype=np.float64)
    )
    met_xyz = (
        np.vstack([model.residue_coords(mk) for mk in plan.metal_keys])
        if plan.metal_keys else np.zeros((0, 3), dtype=np.float64)
    )

    res_stick_xyz_list: List[np.ndarray] = []
    res_centers: List[np.ndarray] = []
    res_tips: List[np.ndarray] = []
    drawn_atom_set = set()
    for r in plan.residues:
        rg = model.residues[r.key]
        idxs = [rg.atom_map[an] for an in r.stick_atom_names if an in rg.atom_map]
        if not idxs:
            idxs = list(rg.atom_indices)
        drawn_atom_set.update(idxs)
        pts = model.xyz[idxs]
        res_stick_xyz_list.append(pts)
        res_centers.append(pts.mean(axis=0))
        anc_idx = rg.atom_map.get(r.anchor_atom, idxs[0])
        res_tips.append(model.xyz[anc_idx])

    for lk in plan.ligand_keys:
        drawn_atom_set.update(model.residues[lk].atom_indices)
    for mk in plan.metal_keys:
        drawn_atom_set.update(model.residues[mk].atom_indices)

    all_drawn_xyz = np.vstack(
        ([lig_xyz] if len(lig_xyz) else [])
        + ([met_xyz] if len(met_xyz) else [])
        + res_stick_xyz_list
    )
    focus_parts = ([lig_xyz] if len(lig_xyz) else []) + ([met_xyz] if len(met_xyz) else [])
    focus_xyz = np.vstack(focus_parts) if focus_parts else all_drawn_xyz

    # Target points whose occlusion must be prevented: ligand + metal + attack dash midpoints
    target_pts = [focus_xyz]
    atk_pairs = [(d.a_xyz, d.b_xyz) for d in plan.dashes if d.kind == "attack"]
    if atk_pairs:
        target_pts.append(np.vstack([0.5 * (a + b) for a, b in atk_pairs]))
    target_xyz = np.vstack(target_pts)

    # Potential occluders: (1) other drawn stick atoms in front of target, (2) nearby polymer CA atoms
    # (cartoon tube proxy within 20 A of focus center so we pick the open mouth side of the pocket!)
    drawn_idx_arr = np.array(sorted(drawn_atom_set), dtype=int)
    drawn_xyz_arr = model.xyz[drawn_idx_arr]
    center0 = focus_xyz.mean(axis=0)

    ca_idxs = np.array([
        a.idx for a in model.atoms
        if a.is_polymer and a.atom_name == "CA" and np.linalg.norm(a.xyz - center0) <= 20.0
    ], dtype=int)
    ca_xyz_arr = model.xyz[ca_idxs] if len(ca_idxs) else np.zeros((0, 3), dtype=np.float64)

    dash_ends = [(d.a_xyz, d.b_xyz, d.kind) for d in plan.dashes]
    res_centers_arr = np.vstack(res_centers) if res_centers else np.zeros((0, 3), dtype=np.float64)
    res_tips_arr = np.vstack(res_tips) if res_tips else np.zeros((0, 3), dtype=np.float64)

    # Ligand principal span in 3D for foreshortening normalization
    lig_span_3d = float(np.linalg.norm(lig_xyz.max(axis=0) - lig_xyz.min(axis=0))) if len(lig_xyz) > 1 else 10.0

    cands = _generate_candidates(motif)
    best_score = 1e18
    best_entry: Optional[dict] = None

    for R, prior_pen in cands:
        # Project targets, drawn sticks, and local cartoon CA atoms
        t_cam = (target_xyz - center0) @ R         # (Nt, 3)
        s_cam = (drawn_xyz_arr - center0) @ R      # (Ns, 3)

        # 1. Occlusion of target atoms/midpoints by foreground drawn sticks
        dx2 = (s_cam[:, 0:1] - t_cam[None, :, 0]) ** 2 + (s_cam[:, 1:2] - t_cam[None, :, 1]) ** 2
        dz = s_cam[:, 2:3] - t_cam[None, :, 2]     # > 0 means blocker is in front
        # Exclude self-match (<0.1 A) and require blocker >= 0.4 A in front within 0.65 A XY cylinder
        stick_occ = ((dx2 < 0.65 ** 2) & (dz > 0.45)).sum()

        # Cartoon front-wall occlusion (CA atoms within 2.5 A XY of focus and >= 3.5 A in front,
        # OR thick slab of cartoon within 14 A in front of pocket)
        cartoon_occ = 0.0
        if len(ca_xyz_arr):
            c_cam = (ca_xyz_arr - center0) @ R
            focus_r2 = max(9.0, (lig_span_3d * 0.45) ** 2)
            c_r2 = c_cam[:, 0] ** 2 + c_cam[:, 1] ** 2
            # Cartoon in front within 2.0..12.0 A of focus center
            front_mask = (c_r2 < focus_r2) & (c_cam[:, 2] > 2.0) & (c_cam[:, 2] < 14.0)
            cartoon_occ = float(front_mask.sum())

        # 2. Foreshortening of reactive attack dashes & ligand span
        foreshort_pen = 0.0
        for a3, b3 in atk_pairs:
            d3 = float(np.linalg.norm(b3 - a3))
            d2 = float(np.linalg.norm(((b3 - a3) @ R)[:2]))
            ratio = d2 / max(d3, 1e-6)
            if ratio < 0.65:
                foreshort_pen += (0.65 - ratio) * 10.0
        if len(lig_xyz) > 1:
            l_cam = (lig_xyz - center0) @ R
            span_2d = float(np.linalg.norm(l_cam[:, :2].max(axis=0) - l_cam[:, :2].min(axis=0)))
            ratio_l = span_2d / max(lig_span_3d, 1e-6)
            if ratio_l < 0.72:
                foreshort_pen += (0.72 - ratio_l) * 6.0

        # 3. Dash legibility: crossings + near-collinear dash pairs sharing an endpoint
        dash_cross = 0
        dash_collinear = 0
        if len(dash_ends) >= 2:
            d2_segs = [(((a - center0) @ R)[:2], ((b - center0) @ R)[:2], k) for a, b, k in dash_ends]
            for i in range(len(d2_segs)):
                p1, p2, _ = d2_segs[i]
                for j in range(i + 1, len(d2_segs)):
                    q1, q2, _ = d2_segs[j]
                    if _seg_intersect_2d(p1, p2, q1, q2):
                        dash_cross += 1
                    # Shared endpoint collinearity check (SOP §11)
                    for pa, pb in ((p1, p2), (p2, p1)):
                        for qa, qb in ((q1, q2), (q2, q1)):
                            if np.linalg.norm(pa - qa) < 1e-2:
                                v1 = pb - pa
                                v2 = qb - qa
                                n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
                                if n1 > 0.2 and n2 > 0.2:
                                    cos_a = float(np.dot(v1, v2) / (n1 * n2))
                                    if cos_a > 0.94:  # < ~20 deg
                                        dash_collinear += 1

        # 4. Residue crowding & label-seating friendliness
        crowd_pen = 0.0
        if len(res_tips_arr) >= 2:
            rc_cam = (res_centers_arr - center0) @ R
            rt_cam = (res_tips_arr - center0) @ R
            n_r = len(rt_cam)
            # Pairwise 2D distance between tips and between centroids
            d_tip = np.linalg.norm(rt_cam[:, None, :2] - rt_cam[None, :, :2], axis=-1)
            d_cen = np.linalg.norm(rc_cam[:, None, :2] - rc_cam[None, :, :2], axis=-1)
            iu, ju = np.triu_indices(n_r, k=1)
            for k in range(len(iu)):
                dt = float(d_tip[iu[k], ju[k]])
                dc = float(d_cen[iu[k], ju[k]])
                if dt < 2.2:
                    crowd_pen += (2.2 - dt) * 1.8
                if dc < 2.4:
                    crowd_pen += (2.4 - dc) * 1.2
            # Reward outward radial dispersion around center
            angles = np.sort(np.arctan2(rt_cam[:, 1], rt_cam[:, 0]))
            gaps = np.diff(np.concatenate([angles, [angles[0] + 2 * np.pi]]))
            min_gap = float(gaps.min())
            if min_gap < 0.22:
                crowd_pen += (0.22 - min_gap) * 6.0

        total = (
            1.8 * stick_occ
            + 0.35 * cartoon_occ
            + 2.0 * foreshort_pen
            + 3.5 * dash_cross
            + 2.2 * dash_collinear
            + 1.0 * crowd_pen
            + prior_pen
        )
        if total < best_score:
            best_score = total
            best_entry = {
                "R": R,
                "score": round(total, 3),
                "stick_occ": int(stick_occ),
                "cartoon_occ": int(cartoon_occ),
                "foreshort_pen": round(foreshort_pen, 3),
                "dash_cross": int(dash_cross),
                "dash_collinear": int(dash_collinear),
                "crowd_pen": round(crowd_pen, 3),
            }

    assert best_entry is not None
    R_best = best_entry["R"]

    # Solve exact orthographic frame & safe near/far slab (never clips any drawn atom!)
    o0 = all_drawn_xyz.mean(axis=0)
    cam = (all_drawn_xyz - o0) @ R_best
    lo, hi = cam.min(axis=0), cam.max(axis=0)
    c_mid = (lo + hi) / 2.0
    origin = o0 + R_best @ c_mid

    # Re-project relative to solved origin so z=0 is at origin
    cam_rel = (all_drawn_xyz - origin) @ R_best
    z_max_stick = float(cam_rel[:, 2].max())
    z_min_stick = float(cam_rel[:, 2].min())

    half_x = (float(hi[0] - lo[0]) / 2.0) + margin_A
    half_y = (float(hi[1] - lo[1]) / 2.0) + margin_A
    aspect = width / float(height)
    half_h = max(half_y, half_x / aspect)

    fov_deg = 20.0
    dist = half_h / math.tan(math.radians(fov_deg * 0.5))

    # Safe near clip: peel off foreground cartoon > 2.4 A in front of the nearest drawn stick/ligand atom,
    # clamped so near_clip >= max(2.0, dist * 0.05) (pymol v35 rule: never slice near camera origin)
    near_clip = max(2.0, dist * 0.05, dist - (z_max_stick + 2.6))
    far_clip = max(near_clip + 10.0, dist - (z_min_stick - far_pad_A))

    # PyMOL set_view 18-tuple: R_best columns [X, Y, Z] row-wise
    view_18 = (
        [round(float(v), 6) for v in R_best.flatten()]
        + [0.0, 0.0, round(-float(dist), 4)]
        + [round(float(v), 4) for v in origin]
        + [round(float(near_clip), 4), round(float(far_clip), 4), -fov_deg]
    )
    # Note: PyMOL sets orthoscopic=1 when cmd.set("orthoscopic", 1) is called, and stores negative FOV
    # when orthoscopic=1 in get_view()! We also call cmd.set("orthoscopic", 1) explicitly after set_view.

    return {
        "view_18": view_18,
        "R_best": R_best,
        "origin": origin,
        "dist": round(dist, 4),
        "near_clip": round(near_clip, 4),
        "far_clip": round(far_clip, 4),
        "half_h_A": round(half_h, 4),
        "half_w_A": round(half_h * aspect, 4),
        "n_candidates_evaluated": len(cands),
        "metrics": {k: v for k, v in best_entry.items() if k != "R"},
    }
