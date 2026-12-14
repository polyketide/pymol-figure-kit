#!/usr/bin/env python3
"""render_engine.py — 4-Pass Headless PyMOL Orchestrator, Semantic ID Decoder & CVD Auditor.

Drives `pymol -cq pymol_worker.py -- job.json`, composites the 3 opaque-white passes
(`_base`, `_s0`, `_s1`) with sticks cleanly in front of semi-transparent cartoon and
morphologically dilated black stick-only outlines, decodes `_idmap.png` into per-object pixel
ownership masks, and audits Machado 2009 color-vision-deficiency pixel delta-E76.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from PIL import Image

from .residue_selector import SelectionPlan


def find_pymol_binary() -> Optional[str]:
    env_bin = os.environ.get("PYMOL_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    on_path = shutil.which("pymol")
    if on_path:
        return on_path
    mac_default = "/opt/homebrew/bin/pymol"
    if Path(mac_default).exists():
        return mac_default
    return None


WORKER_SCRIPT = str(Path(__file__).resolve().parent / "pymol_worker.py")

# Locked House Color Palettes (0..1 RGB for PyMOL)
PRESETS: Dict[str, Dict[str, Any]] = {
    "house_active_site_3ray": {
        "stick_radius": 0.24,
        "ligand_stick_radius": 0.26,
        "cartoon_transparency": 0.65,
        "outline_gain": 1.25,
        "palette": {
            "cartoon_main": [0.760, 0.850, 0.880],
            "res_c": [0.610, 0.611, 0.610],
            "res_partner_c": [0.520, 0.630, 0.760],
            "lig_gold": [0.902, 0.624, 0.000],
            "lig_green": [0.180, 0.620, 0.360],
            "lig_blue": [0.350, 0.540, 0.780],
            "lig_heme": [0.420, 0.460, 0.520],
            "mark_c": [0.000, 0.702, 0.702],
            "metal_c": [0.612, 0.424, 0.329],
            "atk_c": [0.050, 0.550, 0.250],
            "hb_c": [0.300, 0.300, 0.300],
            "salt_c": [0.750, 0.350, 0.150],
        },
    },
    "ppi_interface_3ray": {
        "stick_radius": 0.22,
        "ligand_stick_radius": 0.25,
        "cartoon_transparency": 0.68,
        "outline_gain": 1.25,
        "palette": {
            "cartoon_main": [0.850, 0.850, 0.850],
            "ppi_a_car": [0.945, 0.730, 0.630],
            "ppi_b_car": [0.640, 0.790, 0.915],
            "ppi_a_c": [0.810, 0.430, 0.280],
            "ppi_b_c": [0.220, 0.470, 0.730],
            "res_c": [0.610, 0.611, 0.610],
            "res_partner_c": [0.350, 0.540, 0.780],
            "lig_gold": [0.902, 0.624, 0.000],
            "mark_c": [0.000, 0.702, 0.702],
            "metal_c": [0.612, 0.424, 0.329],
            "atk_c": [0.050, 0.550, 0.250],
            "hb_c": [0.300, 0.300, 0.300],
            "salt_c": [0.700, 0.220, 0.120],
        },
    },
    "emerald_3ray": {
        "stick_radius": 0.24,
        "ligand_stick_radius": 0.26,
        "cartoon_transparency": 0.65,
        "outline_gain": 1.25,
        "palette": {
            "cartoon_main": [0.000, 0.361, 0.263],
            "res_c": [0.610, 0.611, 0.610],
            "res_partner_c": [0.320, 0.520, 0.720],
            "lig_gold": [0.902, 0.624, 0.000],
            "lig_green": [0.180, 0.620, 0.360],
            "lig_blue": [0.350, 0.540, 0.780],
            "lig_heme": [0.720, 0.720, 0.720],
            "mark_c": [0.000, 0.702, 0.702],
            "metal_c": [0.612, 0.424, 0.329],
            "atk_c": [0.050, 0.550, 0.250],
            "hb_c": [0.300, 0.300, 0.300],
            "salt_c": [0.750, 0.350, 0.150],
        },
    },
}

LIGAND_COLOR_CYCLE = [
    ("lig_gold", "#B57800"),
    ("lig_green", "#1A7A43"),
    ("lig_blue", "#2B5B96"),
]

_CVD_MATRIX = {
    "deuteranopia": np.array([[0.367322, 0.860646, -0.227968],
                              [0.280085, 0.672501, 0.047413],
                              [-0.011820, 0.042940, 0.968881]], dtype=np.float64),
    "protanopia": np.array([[0.152286, 1.052583, -0.204868],
                            [0.114503, 0.786281, 0.099216],
                            [-0.003882, -0.048116, 1.051998]], dtype=np.float64),
    "tritanopia": np.array([[1.255528, -0.076749, -0.178779],
                            [-0.078411, 0.930809, 0.147602],
                            [0.004733, 0.691367, 0.303900]], dtype=np.float64),
}


def project_atom_to_uv(
    view_18: Sequence[float],
    xyz: Sequence[float],
    width: int,
    height: int,
    fov_deg: float = 20.0,
) -> Tuple[float, float]:
    """Exact orthographic projection matching PyMOL's `set_view` 18-float matrix."""
    ox, oy, oz = view_18[12], view_18[13], view_18[14]
    dx, dy, dz = xyz[0] - ox, xyz[1] - oy, xyz[2] - oz
    cx = view_18[0] * dx + view_18[3] * dy + view_18[6] * dz + view_18[9]
    cy = view_18[1] * dx + view_18[4] * dy + view_18[7] * dz + view_18[10]
    half_h = abs(view_18[11]) * math.tan(math.radians(fov_deg * 0.5))
    half_w = half_h * (width / float(height))
    u = 0.5 + cx / (2.0 * half_w)
    v = 0.5 - cy / (2.0 * half_h)
    return (float(u), float(v))


def _srgb_to_lab(rgb_0_255: np.ndarray) -> np.ndarray:
    arr = np.clip(rgb_0_255 / 255.0, 0.0, 1.0)
    lin = np.where(arr <= 0.04045, arr / 12.92, ((arr + 0.055) / 1.055) ** 2.4)
    M = np.array([
        [0.4124564, 0.3575761, 0.1804375],
        [0.2126729, 0.7151522, 0.0721750],
        [0.0193339, 0.1191920, 0.9503041],
    ], dtype=np.float64)
    xyz = lin @ M.T
    xyz_n = xyz / np.array([0.95047, 1.00000, 1.08883])
    eps = 216.0 / 24389.0
    kap = 24389.0 / 27.0
    f = np.where(xyz_n > eps, np.cbrt(xyz_n), (kap * xyz_n + 16.0) / 116.0)
    L = 116.0 * f[:, 1] - 16.0
    a = 500.0 * (f[:, 0] - f[:, 1])
    b = 200.0 * (f[:, 1] - f[:, 2])
    return np.column_stack([L, a, b])


def _simulate_cvd_srgb(rgb_0_255: np.ndarray, kind: str) -> np.ndarray:
    arr = np.clip(rgb_0_255 / 255.0, 0.0, 1.0)
    lin = np.where(arr <= 0.04045, arr / 12.92, ((arr + 0.055) / 1.055) ** 2.4)
    sim_lin = np.clip(lin @ _CVD_MATRIX[kind].T, 0.0, 1.0)
    sim = np.where(sim_lin <= 0.0031308, sim_lin * 12.92, 1.055 * (sim_lin ** (1.0 / 2.4)) - 0.055)
    return sim * 255.0


def merge_three_layers_and_audit(
    out_stem: str,
    width: int,
    height: int,
    dpi: int,
    gain: float = 1.25,
    keep_raw_layers: bool = False,
) -> Dict[str, Any]:
    """Composite 3-ray layers, decode semantic ID map, and audit Machado 2009 CVD delta-E76."""
    def _load(suffix: str) -> np.ndarray:
        return np.asarray(Image.open(f"{out_stem}{suffix}").convert("RGB")).astype(np.float64)

    base = _load("_base.png")
    s0 = _load("_s0.png")
    s1 = _load("_s1.png")
    id_img = np.asarray(Image.open(f"{out_stem}_idmap.png").convert("RGB")).astype(np.int32)

    assert base.shape == s0.shape == s1.shape == id_img.shape, "Layer shape mismatch!"

    def _lum(a: np.ndarray) -> np.ndarray:
        return a @ np.array([0.299, 0.587, 0.114])

    w = np.clip((_lum(s0) - _lum(s1)) / np.maximum(_lum(s0), 1.0), 0.0, 1.0)
    dilate = max(1, min(3, round(2.0 * width / 1854.0)))
    for _ in range(dilate):
        w = np.maximum.reduce([
            w,
            np.roll(w, 1, 0), np.roll(w, -1, 0),
            np.roll(w, 1, 1), np.roll(w, -1, 1),
        ])
    w = np.clip(w * gain, 0.0, 1.0)

    stick_mask = s0.min(axis=2) < 245
    flat = base.copy()
    flat[stick_mask] = s0[stick_mask]
    out = flat * (1.0 - w[..., None])

    outline_px = int((w > 0.30).sum())
    if outline_px == 0:
        raise RuntimeError("3-ray compositor detected 0 outline pixels (Pass 3 failed)")
    if int(stick_mask.sum()) == 0:
        raise RuntimeError("Render produced 0 stick pixels (blank/clipped frame)")

    out_png = f"{out_stem}.png"
    out_u8 = np.clip(out + 0.5, 0, 255).astype(np.uint8)
    Image.fromarray(out_u8).save(out_png, format="PNG")

    sticks_png = f"{out_stem}.sticks.png"
    Image.fromarray(np.clip(s1 + 0.5, 0, 255).astype(np.uint8)).save(sticks_png, format="PNG")

    manifest = json.loads(Path(f"{out_stem}_worker_manifest.json").read_text(encoding="utf-8"))
    H, W, _ = id_img.shape
    owner_id = np.zeros((H, W), dtype=np.int32)
    non_white = (id_img.min(axis=2) < 235)

    obs_rgb = np.array(manifest["obs_rgb255"], dtype=np.int32)
    best_dist = np.full((H, W), 999, dtype=np.int32)

    d_obs = np.abs(id_img - obs_rgb[None, None, :]).max(axis=2)
    m_obs = non_white & (d_obs <= 22)
    owner_id[m_obs] = -1
    best_dist[m_obs] = d_obs[m_obs]

    for obj in manifest["objects"]:
        trg = np.array(obj["rgb255"], dtype=np.int32)
        d_cur = np.abs(id_img - trg[None, None, :]).max(axis=2)
        hit = non_white & (d_cur <= 22) & (d_cur < best_dist)
        owner_id[hit] = int(obj["id"])
        best_dist[hit] = d_cur[hit]

    cartoon_mask = (base.min(axis=2) < 248) & (~stick_mask)

    view_used = manifest["view_used"]
    visible_objects: List[dict] = []
    dropped_invisible: List[str] = []
    for obj in manifest["objects"]:
        oid = int(obj["id"])
        ys, xs = np.where(owner_id == oid)
        n_px = int(len(xs))
        anc_uv = project_atom_to_uv(view_used, obj["anchor_xyz"], W, H) if obj.get("anchor_xyz") else None
        if n_px < 4:
            dropped_invisible.append(obj["obj_key"])
            continue
        cx_px, cy_px = float(xs.mean()), float(ys.mean())
        x0_px, y0_px, x1_px, y1_px = int(xs.min()), int(ys.min()), int(xs.max()), int(ys.max())

        anc_err_px = None
        if anc_uv is not None:
            ax_px = anc_uv[0] * W
            ay_px = anc_uv[1] * H
            anc_err_px = round(float(np.hypot(xs - ax_px, ys - ay_px).min()), 2)

        visible_objects.append({
            **obj,
            "n_px": n_px,
            "centroid_px": [round(cx_px, 2), round(cy_px, 2)],
            "bbox_px": [x0_px, y0_px, x1_px, y1_px],
            "anchor_uv": [round(anc_uv[0], 5), round(anc_uv[1], 5)] if anc_uv else None,
            "anchor_to_mask_min_px": anc_err_px,
        })

    cvd_audit: Dict[str, Any] = {}
    class_samples: Dict[str, np.ndarray] = {}
    if int(cartoon_mask.sum()) >= 50:
        class_samples["cartoon"] = np.median(out_u8[cartoon_mask], axis=0)
    lig_ids = [o["id"] for o in visible_objects if o["kind"] == "ligand"]
    res_ids = [o["id"] for o in visible_objects if o["kind"] == "residue"]
    if lig_ids:
        lm = np.isin(owner_id, lig_ids) & (w < 0.2)
        if int(lm.sum()) >= 20:
            class_samples["ligand"] = np.median(out_u8[lm], axis=0)
    if res_ids:
        rm = np.isin(owner_id, res_ids) & (w < 0.2)
        if int(rm.sum()) >= 20:
            class_samples["residue"] = np.median(out_u8[rm], axis=0)

    if len(class_samples) >= 2:
        keys = list(class_samples.keys())
        pts = np.vstack([class_samples[k] for k in keys])
        for mode_name in ("original", "deuteranopia", "protanopia", "tritanopia"):
            sim_pts = pts if mode_name == "original" else _simulate_cvd_srgb(pts, mode_name)
            labs = _srgb_to_lab(sim_pts)
            pair_de = {}
            for i in range(len(keys)):
                for j in range(i + 1, len(keys)):
                    de = float(np.linalg.norm(labs[i] - labs[j]))
                    pair_de[f"{keys[i]}_vs_{keys[j]}"] = round(de, 1)
            cvd_audit[mode_name] = pair_de

    np.savez_compressed(
        f"{out_stem}_masks.npz",
        owner_id=owner_id,
        stick_mask=stick_mask,
        cartoon_mask=cartoon_mask,
    )

    if not keep_raw_layers:
        for suf in ("_base.png", "_s0.png", "_s1.png", "_idmap.png"):
            p = f"{out_stem}{suf}"
            if os.path.exists(p):
                os.remove(p)

    return {
        "out_png": out_png,
        "sticks_png": sticks_png,
        "masks_npz": f"{out_stem}_masks.npz",
        "pse": f"{out_stem}.pse",
        "size_px": [W, H],
        "dpi": dpi,
        "dilate_px": dilate,
        "outline_px": outline_px,
        "stick_px": int(stick_mask.sum()),
        "cartoon_px": int(cartoon_mask.sum()),
        "view_used": view_used,
        "visible_objects": visible_objects,
        "dropped_invisible_labels": dropped_invisible,
        "cvd_delta_e76": cvd_audit,
    }


def build_and_render(
    structure_path: str,
    plan: SelectionPlan,
    view_18: Sequence[float],
    out_stem: str,
    *,
    preset_name: str = "house_active_site_3ray",
    width: int = 1800,
    height: int = 1350,
    dpi: int = 600,
    markers: Optional[List[dict]] = None,
    keep_raw_layers: bool = False,
) -> Dict[str, Any]:
    """Assemble job spec, invoke headless PyMOL 4-pass worker, composite 3-ray PNG & decode ID map."""
    if preset_name not in PRESETS:
        raise ValueError(f"Unknown preset {preset_name!r}; choose from {sorted(PRESETS)}")
    pymol_bin = find_pymol_binary()
    if not pymol_bin:
        raise RuntimeError("PyMOL executable not found on PATH or PYMOL_BIN")
    preset = PRESETS[preset_name]

    lig_specs = []
    cy_i = 0
    for lk in plan.ligand_keys:
        ch, rn, ri = lk
        if rn.upper() in ("HEM", "HEC", "HEA", "HEB"):
            cname, lhex = "lig_heme", "#404040"
        else:
            cname, lhex = LIGAND_COLOR_CYCLE[cy_i % len(LIGAND_COLOR_CYCLE)]
            cy_i += 1
        lig_specs.append({
            "obj_key": f"lig_{ch}_{rn}_{ri}",
            "chain": ch,
            "resn": rn,
            "resi": ri,
            "color_name": cname,
            "label_text": rn,
            "label_hex": lhex,
        })

    met_specs = []
    for mk in plan.metal_keys:
        ch, rn, ri = mk
        met_specs.append({
            "obj_key": f"met_{ch}_{rn}_{ri}",
            "chain": ch,
            "resn": rn,
            "resi": ri,
            "color_name": "metal_c",
            "scale": 0.45,
            "label_text": "Fe" if "FE" in rn.upper() else rn.capitalize(),
            "label_hex": "#7A3B1E",
        })

    anchor_chain = plan.focus_chains[0] if plan.focus_chains else None
    res_specs = []
    for r in plan.residues:
        if plan.mode == "ppi_interface" and len(plan.focus_chains) >= 2:
            if r.chain == plan.focus_chains[0]:
                cname, lhex = "ppi_a_c", "#B04623"
            else:
                cname, lhex = "ppi_b_c", "#1F5596"
        else:
            cross_chain = (anchor_chain is not None and r.chain != anchor_chain)
            cname = "res_partner_c" if cross_chain else "res_c"
            lhex = "#1F5596" if cross_chain else "#000000"
        res_specs.append({
            "obj_key": f"res_{r.chain}_{r.resn}_{r.resi}",
            "chain": r.chain,
            "resn": r.resn,
            "resi": r.resi,
            "stick_atom_names": r.stick_atom_names,
            "anchor_atom": r.anchor_atom,
            "color_name": cname,
            "label_text": r.label_text,
            "label_hex": lhex,
            "non_contact": r.non_contact,
        })

    dash_specs = []
    for d in plan.dashes:
        dash_specs.append({
            "name": d.name,
            "kind": d.kind,
            "a_chain": d.a_chain, "a_resi": d.a_resi, "a_atom": d.a_atom,
            "b_chain": d.b_chain, "b_resi": d.b_resi, "b_atom": d.b_atom,
            "dist": round(d.dist, 2),
            "a_xyz": [float(v) for v in d.a_xyz],
            "b_xyz": [float(v) for v in d.b_xyz],
        })

    wat_specs = [{"chain": w.chain, "resi": w.resi} for w in plan.waters]

    # Store caller-provided (relative) paths cleanly so outputs stay portable (zero host paths)
    job = {
        "structure_path": str(structure_path),
        "out_stem": str(out_stem),
        "mode": plan.mode,
        "width": width,
        "height": height,
        "dpi": dpi,
        "view_18": [float(x) for x in view_18],
        "cartoon_chains": plan.focus_chains,
        "stick_radius": preset["stick_radius"],
        "ligand_stick_radius": preset["ligand_stick_radius"],
        "cartoon_transparency": preset["cartoon_transparency"],
        "palette": preset["palette"],
        "ligands": lig_specs,
        "metals": met_specs,
        "waters": wat_specs,
        "residues": res_specs,
        "dashes": dash_specs,
        "markers": markers or [],
    }

    job_path = f"{out_stem}_job.json"
    Path(job_path).parent.mkdir(parents=True, exist_ok=True)
    Path(job_path).write_text(json.dumps(job, indent=2), encoding="utf-8")

    proc = subprocess.run(
        [pymol_bin, "-cq", WORKER_SCRIPT, "--", job_path],
        capture_output=True,
        text=True,
        timeout=240,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"pymol_worker failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )

    res = merge_three_layers_and_audit(
        str(out_stem),
        width=width,
        height=height,
        dpi=dpi,
        gain=preset["outline_gain"],
        keep_raw_layers=keep_raw_layers,
    )
    res["job_dict"] = job
    return res
