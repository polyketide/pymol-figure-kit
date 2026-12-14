#!/usr/bin/env python3
"""_pse_worker.py — Runs inside `pymol -cq _pse_worker.py -- <pse> <json> [png]`.

Pure PyMOL + Python stdlib. Introspects exact objects, atom representation bitmasks,
4.0 A shell stick-pruning ratio, view_18 camera matrix, global rendering settings, and RGB palette.
"""
from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
import sys

SETTING_KEYS = [
    "ray_trace_mode",
    "ray_trace_gain",
    "orthoscopic",
    "field_of_view",
    "antialias",
    "ambient",
    "direct",
    "reflect",
    "specular",
    "shininess",
    "depth_cue",
    "ray_shadows",
    "bg_rgb",
    "cartoon_transparency",
    "transparency",
    "stick_radius",
    "sphere_scale",
    "valence",
    "cartoon_side_chain_helper",
    "dash_gap",
    "dash_length",
    "dash_radius",
    "dash_width",
    "label_font_id",
    "label_size",
]

BUFFER_RESN = {"HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "ACT", "DMS", "CL", "NA", "K", "BR", "IOD"}


def _rgb_to_hex(rgb) -> str:
    r, g, b = [max(0, min(255, int(round(float(x) * 255)))) for x in rgb[:3]]
    return f"#{r:02x}{g:02x}{b:02x}"


def _parse_val(v):
    if v is None:
        return None
    s = str(v).strip()
    if s.startswith("[") or s.startswith("("):
        try:
            inner = s.strip("[]() ")
            return [round(float(p), 4) for p in inner.split(",") if p.strip()]
        except Exception:
            return s
    try:
        if "." in s or "e" in s.lower():
            return round(float(s), 4)
        return int(s)
    except Exception:
        return s


def main() -> int:
    args = sys.argv[1:]
    if "--" in args:
        args = args[args.index("--") + 1 :]
    if len(args) < 2:
        print("Usage: pymol -cq _pse_worker.py -- <pse_path> <out_json> [out_png]", file=sys.stderr)
        return 2

    pse_path, out_json_p = args[0], args[1]
    out_png_p = args[2] if len(args) >= 3 else ""
    from pymol import cmd

    cmd.reinitialize()
    cmd.load(pse_path)

    all_names = cmd.get_names("all")
    objects = [{"name": n, "type": cmd.get_type(n)} for n in all_names]
    total_atoms = int(cmd.count_atoms("(all)"))

    rep_atom_counts = {
        "sticks": 0, "spheres": 0, "surface": 0, "labels": 0,
        "cartoon": 0, "ribbon": 0, "lines": 0, "mesh": 0,
    }
    stick_poly_res = set()
    all_poly_res = set()
    het_species = set()
    cartoon_colors = Counter()
    stick_colors = Counter()
    sphere_colors = Counter()
    label_texts = set()

    def _collect(model, chain, resn, resi, reps, color, label, elem, atype):
        rkey = (model, chain, resn, resi)
        is_het = (atype == "HETATM")
        if not is_het:
            all_poly_res.add(rkey)
        elif resn.upper() not in BUFFER_RESN:
            het_species.add((chain, resn.upper(), resi))

        hx = None
        if reps & 1:
            rep_atom_counts["sticks"] += 1
            if not is_het:
                stick_poly_res.add(rkey)
            rgb = cmd.get_color_tuple(color)
            if rgb:
                hx = _rgb_to_hex(rgb)
                stick_colors[hx] += 1
        if reps & 2:
            rep_atom_counts["spheres"] += 1
            rgb = cmd.get_color_tuple(color)
            if rgb:
                sphere_colors[_rgb_to_hex(rgb)] += 1
        if reps & 4:
            rep_atom_counts["surface"] += 1
        if reps & 8:
            rep_atom_counts["labels"] += 1
        if label:
            label_texts.add(str(label).strip())
        if reps & 32:
            rep_atom_counts["cartoon"] += 1
            if hx is None:
                rgb = cmd.get_color_tuple(color)
                if rgb:
                    hx = _rgb_to_hex(rgb)
            if hx:
                cartoon_colors[hx] += 1
        if reps & 64:
            rep_atom_counts["ribbon"] += 1
        if reps & 128:
            rep_atom_counts["lines"] += 1
        if reps & 256:
            rep_atom_counts["mesh"] += 1

    cmd.iterate(
        "(all)",
        "_cb(model, chain, resn, resi, reps, color, label, elem, type)",
        space={"_cb": _collect},
    )

    shell_poly_res = set()
    try:
        lig_sel = "(hetatm and not resn HOH+WAT+DOD+SO4+PO4+GOL+EDO+PEG+ACT+DMS+CL+NA+K+BR+IOD)"
        if cmd.count_atoms(lig_sel) > 0:
            cmd.iterate(
                f"(polymer and (byres (polymer within 4.0 of {lig_sel})))",
                "_sh.add((model, chain, resn, resi))",
                space={"_sh": shell_poly_res},
            )
    except Exception:
        pass

    view_18 = [round(float(x), 5) for x in cmd.get_view()]
    slab_A = round(abs(view_18[16] - view_18[15]), 3) if len(view_18) >= 17 else None
    try:
        ext_min, ext_max = cmd.get_extent("(all)")
        extent = {"min": [round(float(x), 3) for x in ext_min], "max": [round(float(x), 3) for x in ext_max]}
    except Exception:
        extent = None

    settings = {}
    for k in SETTING_KEYS:
        try:
            settings[k] = _parse_val(cmd.get(k))
        except Exception:
            pass

    bg = settings.get("bg_rgb")
    if isinstance(bg, list) and len(bg) >= 3:
        settings["bg_rgb_hex"] = _rgb_to_hex(bg)

    render_method = "none"
    if out_png_p:
        Path(out_png_p).parent.mkdir(parents=True, exist_ok=True)
        if 0 < total_atoms <= 35000:
            render_method = "ray"
            cmd.ray(800, 600)
            cmd.png(out_png_p, dpi=300)
        else:
            render_method = "draw_fast"
            cmd.png(out_png_p, width=800, height=600, ray=0, dpi=300)

    payload = {
        "pse_path": pse_path,
        "total_atoms": total_atoms,
        "total_polymer_residues": len(all_poly_res),
        "objects": objects,
        "n_molecule_objects": sum(1 for o in objects if o["type"] == "object:molecule"),
        "n_measurement_objects": sum(1 for o in objects if o["type"] == "object:measurement"),
        "rep_atom_counts": rep_atom_counts,
        "n_stick_polymer_residues": len(stick_poly_res),
        "stick_polymer_residues": [
            {"model": m, "chain": c, "resn": rn, "resi": ri}
            for (m, c, rn, ri) in sorted(stick_poly_res)[:60]
        ],
        "n_shell_4A_polymer_residues": len(shell_poly_res),
        "human_stick_pruning_ratio": (
            round(len(stick_poly_res) / float(len(shell_poly_res)), 4)
            if len(shell_poly_res) > 0 and len(stick_poly_res) > 0 else None
        ),
        "het_species": [
            {"chain": c, "resn": rn, "resi": ri}
            for (c, rn, ri) in sorted(het_species)[:30]
        ],
        "n_pymol_labels": len(label_texts),
        "sample_pymol_labels": sorted(label_texts)[:25],
        "view_18": view_18,
        "slab_thickness_A": slab_A,
        "extent_A": extent,
        "settings": settings,
        "top_colors": {
            "cartoon": [{"hex": k, "atoms": v} for k, v in cartoon_colors.most_common(6)],
            "sticks": [{"hex": k, "atoms": v} for k, v in stick_colors.most_common(6)],
            "spheres": [{"hex": k, "atoms": v} for k, v in sphere_colors.most_common(4)],
        },
        "preview_png": out_png_p or None,
        "preview_render_method": render_method,
    }
    Path(out_json_p).parent.mkdir(parents=True, exist_ok=True)
    Path(out_json_p).write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    cmd.quit()
    return 0


if __name__ in ("__main__", "pymol"):
    rc = main()
    if rc:
        raise SystemExit(rc)
