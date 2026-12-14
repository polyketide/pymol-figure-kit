#!/usr/bin/env python3
"""motif_frames.py — Motif-Intrinsic Canonical Coordinate Frames (R0) for Enzyme Active Sites & PPI Seams.

Route-2 normalization: maps arbitrary crystal/model world coordinates into a chemically meaningful
canonical right-handed screen basis (X=right, Y=up, Z=toward viewer, det=+1), so downstream camera
search starts from human biochemical conventions instead of inertia-tensor `orient`.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .pdb_io import StructureModel
from .residue_selector import SelectionPlan


@dataclass
class MotifFrame:
    name: str                  # 'adenine_motif', 'plp_motif', 'heme_motif', 'metal_center_motif', 'ppi_seam_motif', 'pocket_mouth_motif'
    R0: np.ndarray             # (3, 3) columns = [X, Y, Z], det(R0) = +1
    center: np.ndarray         # (3,) anchor center in world coords
    search_mode: str           # 'local_hemisphere' (check +Z/-Z), 'local_one_side' (e.g. heme), 'seam_360' (PPI)
    description: str = ""


def _unit(v: np.ndarray, fallback: Optional[np.ndarray] = None) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n > 1e-8:
        return v / n
    if fallback is not None:
        return fallback / max(float(np.linalg.norm(fallback)), 1e-8)
    return np.array([1.0, 0.0, 0.0], dtype=np.float64)


def _orthonormal_basis(x_hint: np.ndarray, z_hint: np.ndarray, y_sign_ref: Optional[np.ndarray] = None) -> np.ndarray:
    z = _unit(z_hint, np.array([0.0, 0.0, 1.0]))
    x_proj = x_hint - np.dot(x_hint, z) * z
    if float(np.linalg.norm(x_proj)) < 1e-6:
        # Pick any vector not parallel to z
        alt = np.array([1.0, 0.0, 0.0]) if abs(z[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        x_proj = alt - np.dot(alt, z) * z
    x = _unit(x_proj)
    y = np.cross(z, x)
    if y_sign_ref is not None and float(np.dot(y_sign_ref, y)) < 0:
        z = -z
        y = np.cross(z, x)
    R = np.column_stack([x, y, z])
    if np.linalg.det(R) < 0:
        z = -z
        y = np.cross(z, x)
        R = np.column_stack([x, y, z])
    return R


def _find_cycles_5_6(indices: Sequence[int], bonds: Dict[int, List[int]]) -> Tuple[List[List[int]], List[List[int]]]:
    """Detect simple 5- and 6-membered rings inside a small ligand atom subset."""
    idx_set = set(indices)
    rings5: Set[Tuple[int, ...]] = set()
    rings6: Set[Tuple[int, ...]] = set()
    adj = {u: [v for v in bonds.get(u, ()) if v in idx_set] for u in indices}

    def _dfs(start: int, cur: int, path: List[int], target_len: int, out_set: set):
        if len(path) == target_len:
            if start in adj[cur]:
                cyc = tuple(sorted(path))
                out_set.add(cyc)
            return
        for nxt in adj[cur]:
            if nxt == start:
                continue
            if nxt in path:
                continue
            if nxt < start:
                continue
            _dfs(start, nxt, path + [nxt], target_len, out_set)

    from typing import Set
    rings5 = set()
    rings6 = set()
    for s in sorted(indices):
        _dfs(s, s, [s], 5, rings5)
        _dfs(s, s, [s], 6, rings6)
    return [list(r) for r in sorted(rings5)], [list(r) for r in sorted(rings6)]


def _detect_heme_frame(model: StructureModel, plan: SelectionPlan) -> Optional[MotifFrame]:
    """Heme/porphyrin: horizontal tilted disc (~20 deg), axial Cys/His down (-Y), distal pocket up (+Y)."""
    hem_rg = None
    for lk in plan.ligand_keys:
        rg = model.residues[lk]
        if rg.resn.upper() in ("HEM", "HEC", "HEA", "HEB", "HDD", "SRM"):
            hem_rg = rg
            break
        if all(a in rg.atom_map for a in ("FE", "NA", "NB", "NC", "ND")):
            hem_rg = rg
            break
    if hem_rg is None or not all(a in hem_rg.atom_map for a in ("NA", "NB", "NC", "ND")):
        return None

    fe_xyz = model.xyz[hem_rg.atom_map["FE"]] if "FE" in hem_rg.atom_map else (
        model.xyz[[hem_rg.atom_map[a] for a in ("NA", "NB", "NC", "ND")]].mean(axis=0)
    )
    n_pts = model.xyz[[hem_rg.atom_map[a] for a in ("NA", "NB", "NC", "ND")]]
    centered = n_pts - n_pts.mean(axis=0)
    _, _, vt = np.linalg.svd(centered)
    n_vec = _unit(vt[-1])

    # Find axial protein coordinating atom (within 2.75 A of Fe) -> defines proximal (-Y)
    poly_idxs = model.polymer_atom_indices()
    d_fe = np.linalg.norm(model.xyz[poly_idxs] - fe_xyz, axis=-1)
    best_i = int(np.argmin(d_fe))
    if float(d_fe[best_i]) <= 2.85:
        axial_xyz = model.xyz[int(poly_idxs[best_i])]
        up_hint = _unit(fe_xyz - axial_xyz)
        if np.dot(n_vec, up_hint) < 0:
            n_vec = -n_vec
    else:
        up_hint = n_vec.copy()

    # Check if a co-bound substrate (e.g., CAM) exists -> place its X offset cleanly or use NA-NC
    other_ligs = [lk for lk in plan.ligand_keys if lk != hem_rg.key]
    if other_ligs:
        sub_c = np.vstack([model.residue_coords(lk) for lk in other_ligs]).mean(axis=0)
        x_hint = model.xyz[hem_rg.atom_map["NB"]] - model.xyz[hem_rg.atom_map["ND"]]
        # Slightly favor placing substrate off-center or readable side
        if abs(float(np.dot(_unit(sub_c - fe_xyz), _unit(x_hint)))) < 0.25:
            x_hint = model.xyz[hem_rg.atom_map["NA"]] - model.xyz[hem_rg.atom_map["NC"]]
    else:
        x_hint = model.xyz[hem_rg.atom_map["NB"]] - model.xyz[hem_rg.atom_map["ND"]]

    # Classic P450 side-elevation: view mostly edge-on with 22 deg upward tilt so macrocycle + Fe read cleanly
    x_ax = _unit(x_hint - np.dot(x_hint, n_vec) * n_vec)
    y_flat = _unit(n_vec)
    z_flat = _unit(np.cross(x_ax, y_flat))
    tilt = np.radians(22.0)
    z_cam = _unit(np.cos(tilt) * z_flat + np.sin(tilt) * y_flat)
    y_cam = _unit(np.cross(z_cam, x_ax))
    R0 = np.column_stack([x_ax, y_cam, z_cam])
    return MotifFrame(
        name="heme_motif",
        R0=R0,
        center=fe_xyz,
        search_mode="local_one_side",
        description="Porphyrin ring ~22° tilted side-elevation, proximal ligand down (-Y), distal substrate up (+Y)",
    )


def _detect_plp_frame(model: StructureModel, plan: SelectionPlan) -> Optional[MotifFrame]:
    """PLP / external aldimine: pyridine ring flat to camera, phosphate on one side, C4' adduct on other."""
    for lk in plan.ligand_keys:
        rg = model.residues[lk]
        # Name-based fast check (PLP / PMP / LLP)
        if all(a in rg.atom_map for a in ("N1", "C2", "C3", "C4", "C5", "C6")):
            pts = model.xyz[[rg.atom_map[a] for a in ("N1", "C2", "C3", "C4", "C5", "C6")]]
            _, _, vt = np.linalg.svd(pts - pts.mean(axis=0))
            z_hint = vt[-1]
            p_xyz = model.xyz[rg.atom_map["P"]] if "P" in rg.atom_map else model.xyz[rg.atom_map["C5"]]
            c4a = model.xyz[rg.atom_map["C4A"]] if "C4A" in rg.atom_map else model.xyz[rg.atom_map["C4"]]
            x_hint = c4a - p_xyz
            y_ref = model.xyz[rg.atom_map["O3"]] - model.xyz[rg.atom_map["N1"]] if "O3" in rg.atom_map else (model.xyz[rg.atom_map["C4"]] - model.xyz[rg.atom_map["N1"]])
            R0 = _orthonormal_basis(x_hint, z_hint, y_sign_ref=y_ref)
            return MotifFrame(
                name="plp_motif", R0=R0, center=pts.mean(axis=0), search_mode="local_hemisphere",
                description="PLP pyridine plane facing camera, phosphate–aldimine axis horizontal",
            )

        # Topology check for unnamed covalent PLP-adduct ligands (e.g. external aldimine LIG)
        r5, r6 = _find_cycles_5_6(rg.atom_indices, model.bonds)
        p_atoms = [i for i in rg.atom_indices if model.atoms[i].elem == "P"]
        if p_atoms and r6 and len(r5) == 0:
            # Find a 6-ring containing 1 N and 5 C (pyridine) within <= 4 covalent hops of P
            pyr_ring = None
            for cyc in r6:
                elems = [model.atoms[i].elem for i in cyc]
                if elems.count("N") == 1 and elems.count("C") == 5:
                    # BFS distance from pyridine ring atoms to any P atom
                    dist_map = {u: 0 for u in cyc}
                    q = list(cyc)
                    hit_p = False
                    while q:
                        cur = q.pop(0)
                        if cur in p_atoms and dist_map[cur] <= 4:
                            hit_p = True
                            break
                        if dist_map[cur] >= 4:
                            continue
                        for nxt in model.bonds.get(cur, ()):
                            if nxt not in dist_map:
                                dist_map[nxt] = dist_map[cur] + 1
                                q.append(nxt)
                    if hit_p:
                        pyr_ring = cyc
                        break
            if pyr_ring is not None:
                pts = model.xyz[pyr_ring]
                ring_c = pts.mean(axis=0)
                _, _, vt = np.linalg.svd(pts - ring_c)
                z_hint = vt[-1]
                p_xyz = model.xyz[p_atoms[0]]
                # Find furthest non-ring moiety centroid (e.g. amino-acid/SAH part attached at C4')
                other_pts = model.xyz[[i for i in rg.atom_indices if i not in pyr_ring]]
                far_pt = other_pts[int(np.argmax(np.linalg.norm(other_pts - p_xyz, axis=-1)))]
                x_hint = far_pt - p_xyz
                n_idx = [i for i in pyr_ring if model.atoms[i].elem == "N"][0]
                y_ref = ring_c - model.xyz[n_idx]
                R0 = _orthonormal_basis(x_hint, z_hint, y_sign_ref=y_ref)
                return MotifFrame(
                    name="plp_motif", R0=R0, center=ring_c, search_mode="local_hemisphere",
                    description="Topology-detected PLP pyridine adduct plane facing camera",
                )
    return None


def _detect_flavin_or_nicotinamide_frame(model: StructureModel, plan: SelectionPlan) -> Optional[MotifFrame]:
    """FAD/FMN or NAD/NAP/NDP: center camera on reactive isoalloxazine or nicotinamide ring, not distal AMP."""
    for lk in plan.ligand_keys:
        rg = model.residues[lk]
        ru = rg.resn.upper()
        # Flavin isoalloxazine ring (FAD / FMN)
        iso_req = ("N1", "C2", "N3", "C4", "C4X", "N5", "N10")
        iso_alt = ("N1", "C2", "N3", "C4", "C4A", "N5", "N10")
        iso_atoms = iso_req if all(a in rg.atom_map for a in iso_req) else (iso_alt if all(a in rg.atom_map for a in iso_alt) else None)
        if iso_atoms is not None or (ru in ("FAD", "FMN") and "N5" in rg.atom_map and "N10" in rg.atom_map):
            ring_keys = [a for a in ("N1", "C2", "N3", "C4", "C4X", "C4A", "N5", "C5X", "C5A", "C6", "C7", "C8", "C9", "C9A", "N10") if a in rg.atom_map]
            if len(ring_keys) >= 6:
                pts = model.xyz[[rg.atom_map[a] for a in ring_keys]]
                ring_c = pts.mean(axis=0)
                _, _, vt = np.linalg.svd(pts - ring_c)
                z_hint = vt[-1]
                p_ref = next((a for a in ("C1'", "PA", "P", "C6'") if a in rg.atom_map), ring_keys[-1])
                x_hint = model.xyz[rg.atom_map["N5"]] - model.xyz[rg.atom_map[p_ref]]
                y_ref = (model.xyz[rg.atom_map["O4"]] - model.xyz[rg.atom_map["N10"]]) if ("O4" in rg.atom_map and "N10" in rg.atom_map) else None
                R0 = _orthonormal_basis(x_hint, z_hint, y_sign_ref=y_ref)
                return MotifFrame(
                    name="adenine_motif",
                    R0=R0,
                    center=ring_c,
                    search_mode="local_hemisphere",
                    description="Flavin isoalloxazine reactive N5 plane facing camera (+X), ribityl/AMP tail left (-X)",
                )
        # Nicotinamide ring (NAD / NAP / NDP / NAI)
        nic_atoms = ("N1N", "C2N", "C3N", "C4N", "C5N", "C6N")
        if all(a in rg.atom_map for a in nic_atoms):
            pts = model.xyz[[rg.atom_map[a] for a in nic_atoms]]
            ring_c = pts.mean(axis=0)
            _, _, vt = np.linalg.svd(pts - ring_c)
            z_hint = vt[-1]
            c7 = rg.atom_map.get("C7N", rg.atom_map["C3N"])
            x_hint = model.xyz[c7] - model.xyz[rg.atom_map["N1N"]]
            y_ref = model.xyz[rg.atom_map["C4N"]] - model.xyz[rg.atom_map["N1N"]]
            R0 = _orthonormal_basis(x_hint, z_hint, y_sign_ref=y_ref)
            return MotifFrame(
                name="adenine_motif",
                R0=R0,
                center=ring_c,
                search_mode="local_hemisphere",
                description="Nicotinamide C4N hydride-transfer ring facing camera (+X), AMP tail left (-X)",
            )
    return None


def _detect_adenine_frame(model: StructureModel, plan: SelectionPlan) -> Optional[MotifFrame]:
    """SAM/SAH/NAD/ATP adenine: purine ring planar, adenine on right (+X), tail on left (-X), ribose OH up."""
    for lk in plan.ligand_keys:
        rg = model.residues[lk]
        if all(a in rg.atom_map for a in ("N1", "N3", "N6", "N7", "N9")):
            pts = model.xyz[[rg.atom_map[a] for a in ("N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9")]]
            z_hint = np.cross(
                model.xyz[rg.atom_map["N1"]] - model.xyz[rg.atom_map["N9"]],
                model.xyz[rg.atom_map["N7"]] - model.xyz[rg.atom_map["N3"]],
            )
            tail_atom = next((a for a in ("CA", "SD", "CG", "PA", "PN", "C5'") if a in rg.atom_map), "N9")
            x_hint = model.xyz[rg.atom_map["N6"]] - model.xyz[rg.atom_map[tail_atom]]
            y_ref = (model.xyz[rg.atom_map["O3'"]] - model.xyz[rg.atom_map["C4'"]]) if ("O3'" in rg.atom_map and "C4'" in rg.atom_map) else None
            R0 = _orthonormal_basis(x_hint, z_hint, y_sign_ref=y_ref)
            return MotifFrame(
                name="adenine_motif", R0=R0, center=pts.mean(axis=0), search_mode="local_hemisphere",
                description="Adenine ring right (+X), tail left (-X), ribose OH up (+Y)",
            )
        # Topology fallback for fused 5+6 ring with >=4 N atoms
        r5, r6 = _find_cycles_5_6(rg.atom_indices, model.bonds)
        for c5 in r5:
            for c6 in r6:
                shared = set(c5) & set(c6)
                if len(shared) == 2:
                    union = list(set(c5) | set(c6))
                    if sum(1 for i in union if model.atoms[i].elem == "N") >= 4:
                        pts = model.xyz[union]
                        ring_c = pts.mean(axis=0)
                        _, _, vt = np.linalg.svd(pts - ring_c)
                        z_hint = vt[-1]
                        lig_pts = model.xyz[rg.atom_indices]
                        far_tail = lig_pts[int(np.argmax(np.linalg.norm(lig_pts - ring_c, axis=-1)))]
                        x_hint = ring_c - far_tail
                        R0 = _orthonormal_basis(x_hint, z_hint)
                        return MotifFrame(
                            name="adenine_motif", R0=R0, center=ring_c, search_mode="local_hemisphere",
                            description="Topology-detected purine cofactor plane",
                        )
    return None


def _detect_metal_frame(model: StructureModel, plan: SelectionPlan) -> Optional[MotifFrame]:
    """Mononuclear non-heme metal active site: triad below (-Y), co-substrate/substrate above (+Y)."""
    if not plan.metal_keys:
        return None
    met_xyz = np.vstack([model.residue_coords(mk) for mk in plan.metal_keys]).mean(axis=0)
    coord_pts = [
        d.a_xyz for d in plan.dashes if d.kind == "metal"
    ]
    lig_pts = np.vstack([model.residue_coords(lk) for lk in plan.ligand_keys]) if plan.ligand_keys else met_xyz[None, :]
    if coord_pts:
        triad_c = np.mean(coord_pts, axis=0)
        y_hint = _unit(lig_pts.mean(axis=0) - triad_c)
    else:
        y_hint = _unit(lig_pts.mean(axis=0) - met_xyz)

    if len(plan.ligand_keys) >= 2:
        c0 = model.residue_coords(plan.ligand_keys[0]).mean(axis=0)
        c1 = model.residue_coords(plan.ligand_keys[1]).mean(axis=0)
        x_hint = c1 - c0
    else:
        _, _, vt = np.linalg.svd(lig_pts - lig_pts.mean(axis=0))
        x_hint = vt[0]
    x_ax = _unit(x_hint - np.dot(x_hint, y_hint) * y_hint)
    y_ax = _unit(y_hint)
    z_ax = _unit(np.cross(x_ax, y_ax))
    R0 = np.column_stack([x_ax, y_ax, z_ax])
    return MotifFrame(
        name="metal_center_motif",
        R0=R0,
        center=met_xyz,
        search_mode="local_hemisphere",
        description="Metal triad below (-Y), substrates separated horizontally (+X/-X)",
    )


def _pocket_mouth_frame(model: StructureModel, plan: SelectionPlan) -> MotifFrame:
    """Fallback active-site prior: find clearest protein-free pocket mouth cylinder (radius 5 A x 25 A)."""
    if plan.ligand_keys:
        lig_xyz = np.vstack([model.residue_coords(lk) for lk in plan.ligand_keys])
    elif plan.metal_keys:
        lig_xyz = np.vstack([model.residue_coords(mk) for mk in plan.metal_keys])
    else:
        lig_xyz = np.vstack([model.residue_coords(r.key) for r in plan.residues])
    c = lig_xyz.mean(axis=0)
    poly_xyz = model.xyz[model.polymer_atom_indices()]

    # 128 Fibonacci sphere directions
    n_dir = 128
    ga = np.pi * (3.0 - np.sqrt(5.0))
    idx = np.arange(n_dir, dtype=np.float64)
    y = 1.0 - (idx / (n_dir - 1.0)) * 2.0
    rad = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = ga * idx
    dirs = np.column_stack([np.cos(theta) * rad, y, np.sin(theta) * rad])

    rel = poly_xyz - c[None, :]
    # Project all polymer atoms onto all 128 directions in one vectorized pass
    proj = rel @ dirs.T  # (N_poly, 128)
    rel_sq = (rel ** 2).sum(axis=1, keepdims=True)
    perp_sq = np.maximum(0.0, rel_sq - proj ** 2)
    inside_cyl = (proj > 2.5) & (proj < 27.5) & (perp_sq <= 25.0)
    counts = inside_cyl.sum(axis=0)
    best_dir = dirs[int(np.argmin(counts))]

    _, _, vt = np.linalg.svd(lig_xyz - c)
    x_hint = vt[0]
    R0 = _orthonormal_basis(x_hint, best_dir)
    return MotifFrame(
        name="pocket_mouth_motif",
        R0=R0,
        center=c,
        search_mode="local_hemisphere",
        description="Pocket-mouth minimum-obstruction cylinder axis facing viewer",
    )


def _ppi_seam_frame(model: StructureModel, plan: SelectionPlan) -> MotifFrame:
    """PPI interface seam frame: Partner A on left (-X), Partner B on right (+X), interface plane vertical."""
    ca, cb = plan.focus_chains[0], plan.focus_chains[1]
    pts_a = np.vstack([model.residue_coords(r.key) for r in plan.residues if r.chain == ca]) if any(r.chain == ca for r in plan.residues) else model.xyz[model.polymer_atom_indices(ca)]
    pts_b = np.vstack([model.residue_coords(r.key) for r in plan.residues if r.chain == cb]) if any(r.chain == cb for r in plan.residues) else model.xyz[model.polymer_atom_indices(cb)]
    ca_c = pts_a.mean(axis=0)
    cb_c = pts_b.mean(axis=0)
    center = 0.5 * (ca_c + cb_c)
    x_ax = _unit(cb_c - ca_c)

    all_if = np.vstack([pts_a, pts_b])
    _, _, vt = np.linalg.svd(all_if - center)
    # Pick principal interface spread vector orthogonal to x_ax as Y
    y_cand = vt[0] - np.dot(vt[0], x_ax) * x_ax
    if float(np.linalg.norm(y_cand)) < 0.2:
        y_cand = vt[1] - np.dot(vt[1], x_ax) * x_ax
    y_ax = _unit(y_cand)
    z_ax = _unit(np.cross(x_ax, y_ax))
    R0 = np.column_stack([x_ax, y_ax, z_ax])
    return MotifFrame(
        name="ppi_seam_motif",
        R0=R0,
        center=center,
        search_mode="seam_360",
        description="PPI seam vertical: Chain A left (-X), Chain B right (+X)",
    )


def resolve_motif_frame(model: StructureModel, plan: SelectionPlan) -> MotifFrame:
    """Detect the highest-specificity canonical motif frame for a SelectionPlan."""
    if plan.mode == "ppi_interface":
        return _ppi_seam_frame(model, plan)
    for detector in (
        _detect_heme_frame,
        _detect_flavin_or_nicotinamide_frame,
        _detect_adenine_frame,
        _detect_plp_frame,
        _detect_metal_frame,
    ):
        mf = detector(model, plan)
        if mf is not None:
            return mf
    return _pocket_mouth_frame(model, plan)


def decompose_view_in_motif_frame(view_18: Sequence[float], motif: MotifFrame) -> Dict[str, float]:
    """Express an existing PyMOL 18-tuple camera relative to the canonical motif basis R0."""
    R_cam = np.array(view_18[:9], dtype=np.float64).reshape(3, 3)
    R_rel = motif.R0.T @ R_cam
    # Viewing axis Z_cam in R0 coordinates
    zx, zy, zz = R_rel[:, 2]
    elev = float(np.degrees(np.arcsin(np.clip(zy, -1.0, 1.0))))
    azim = float(np.degrees(np.arctan2(zx, zz)))
    roll = float(np.degrees(np.arctan2(R_rel[1, 0], R_rel[0, 0])))
    return {
        "motif": motif.name,
        "azimuth_deg": round(azim, 2),
        "elevation_deg": round(elev, 2),
        "roll_deg": round(roll, 2),
        "z_alignment_cos": round(float(zz), 4),
    }
