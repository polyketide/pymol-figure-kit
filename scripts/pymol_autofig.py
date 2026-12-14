#!/usr/bin/env python3
"""pymol_autofig.py — End-to-End Publication-Grade Protein Structure Figure Engine.

Pipeline:
  1. Pure-Python PDB/mmCIF load & ligand/clash pre-flight (`autofig.pdb_io`)
  2. 3-Tier semantic residue selection & atom-level stick grammar (`autofig.residue_selector`)
  3. Motif-intrinsic canonical coordinate normalization (`autofig.motif_frames`)
  4. Coupled 2D visibility / dash-legibility / label-seating camera optimization (`autofig.camera_solver`)
  5. 4-pass headless PyMOL 3-ray compositing + semantic ID map + CVD audit (`autofig.render_engine`)
  6. Zero-baked-text owner-mode label seating + native PPTX/SVG/PDF/HTML & G1-G3 gate (`autofig.pptx_composer`, `autofig.html_report`)

Usage:
  python3 scripts/pymol_autofig.py --selftest
  python3 scripts/pymol_autofig.py --pdb examples/taud-active-site/1os7.cif --mode active_site --ligand AKG,TAU --out out/1os7 --html out/1os7.html
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
from typing import Any, Dict, List, Optional, Sequence
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

SCRIPTS_DIR = str(Path(__file__).resolve().parent)
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from autofig.camera_solver import solve_optimal_camera  # noqa: E402
from autofig.html_report import write_html_report  # noqa: E402
from autofig.label_layout import seat_panel_labels  # noqa: E402
from autofig.motif_frames import decompose_view_in_motif_frame, resolve_motif_frame  # noqa: E402
from autofig.pdb_io import (  # noqa: E402
    audit_ligands,
    clash_census,
    load_structure,
    parse_residue_tokens,
)
from autofig.pptx_composer import (  # noqa: E402
    MM_TO_PT,
    FigureSlide,
    compose_single_panel_figure,
    render_composed_preview,
    run_label_gate,
    write_pptx_slides,
    write_svg,
)
from autofig.render_engine import (  # noqa: E402
    build_and_render,
    find_pymol_binary,
    merge_three_layers_and_audit,
)
from autofig.residue_selector import select_active_site, select_ppi_interface  # noqa: E402


def _parse_attack_specs(raw_attacks: Sequence[str], model: Any, default_chain: Optional[str]) -> List[dict]:
    out = []
    for s in raw_attacks:
        if "->" not in s:
            continue
        left, right = [p.strip() for p in s.split("->", 1)]

        def _tok(t: str):
            parts = t.split(":")
            if len(parts) == 3:
                ch, res, at = parts
                if res.isdigit():
                    return (ch, None, res, at)
                for rg in model.residues.values():
                    if rg.chain == ch and rg.resn.upper() == res.upper():
                        return (ch, rg.resn, rg.resi, at)
                return (ch, res, "1", at)
            if len(parts) == 2 and default_chain:
                res, at = parts
                if res.isdigit():
                    return (default_chain, None, res, at)
                for rg in model.residues.values():
                    if rg.chain == default_chain and rg.resn.upper() == res.upper():
                        return (default_chain, rg.resn, rg.resi, at)
            return None

        a, b = _tok(left), _tok(right)
        if a and b:
            out.append({"a": a, "b": b})
    return out


def export_standalone_pml(
    job: Dict[str, Any],
    sidecar: Dict[str, Any],
    out_pml: str,
    rel_struct_path: str,
) -> str:
    """Write a standalone reproducible `.pml` script matching the 3-ray session settings & view."""
    pal = job.get("palette", {})
    view_18 = sidecar["camera"].get("view_18_used") or job["view_18"]
    stem = Path(out_pml).stem
    lines: List[str] = [
        f"# Reproducible PyMOL script (.pml) for {stem}",
        f"# Motif: {sidecar['motif']['name']} | Mode: {job['mode']} | Preset: {sidecar['preset']}",
        "reinitialize",
        "bg_color white",
        f"load {rel_struct_path}, prot",
        "remove solvent",
        "hide everything, all",
        "",
    ]
    for cname, rgb in sorted(pal.items()):
        lines.append(f"set_color {cname}, [{rgb[0]:.4f}, {rgb[1]:.4f}, {rgb[2]:.4f}]")

    lines.extend([
        "",
        "set orthoscopic, 1",
        "set field_of_view, 20.0",
        "set ray_trace_mode, 1",
        "set ray_trace_gain, 0.12",
        "set ray_shadows, 0",
        "set depth_cue, 0",
        "set specular, 0.05",
        "set valence, 0",
        "set cartoon_side_chain_helper, 1",
        f"set cartoon_transparency, {job.get('cartoon_transparency', 0.65)}",
        f"set stick_radius, {job.get('stick_radius', 0.24)}",
        "set dash_gap, 0.25",
        "set dash_length, 0.15",
        "set dash_radius, 0.075",
        "set ray_opaque_background, 1",
        "",
    ])

    ch_list = job.get("cartoon_chains") or []
    if job.get("mode") == "ppi_interface" and len(ch_list) >= 2:
        lines.append(f"show cartoon, prot and polymer and chain {ch_list[0]}+{ch_list[1]}")
        lines.append(f"color ppi_a_car, prot and polymer and chain {ch_list[0]}")
        lines.append(f"color ppi_b_car, prot and polymer and chain {ch_list[1]}")
    else:
        if ch_list:
            ch_sel = "+".join(ch_list)
            lines.append(f"show cartoon, prot and polymer and chain {ch_sel}")
        else:
            lines.append("show cartoon, prot and polymer")
        lines.append("color cartoon_main, prot and polymer")

    for lig in job.get("ligands", []):
        sel = f"prot and chain {lig['chain']} and resn {lig['resn']} and resi {lig['resi']}"
        lines.append(f"select {lig['obj_key']}, {sel}")
        lines.append(f"show sticks, {lig['obj_key']}")
        lines.append(f"color {lig['color_name']}, {lig['obj_key']}")
        lines.append(f"util.cnc {lig['obj_key']}")
        lines.append(f"set stick_radius, {job.get('ligand_stick_radius', 0.26)}, {lig['obj_key']}")

    for met in job.get("metals", []):
        sel = f"prot and chain {met['chain']} and resn {met['resn']} and resi {met['resi']}"
        lines.append(f"select {met['obj_key']}, {sel}")
        lines.append(f"show spheres, {met['obj_key']}")
        lines.append(f"color {met['color_name']}, {met['obj_key']}")
        lines.append(f"set sphere_scale, {met.get('scale', 0.45)}, {met['obj_key']}")

    for wat in job.get("waters", []):
        sel = f"prot and chain {wat['chain']} and resn HOH and resi {wat['resi']}"
        lines.append(f"show spheres, {sel}")
        lines.append(f"color red, {sel}")
        lines.append(f"set sphere_scale, 0.22, {sel}")

    for r in job.get("residues", []):
        atoms = "+".join(r["stick_atom_names"])
        sel = f"prot and chain {r['chain']} and resi {r['resi']} and name {atoms}"
        lines.append(f"select {r['obj_key']}, {sel}")
        lines.append(f"show sticks, {r['obj_key']}")
        lines.append(f"color {r['color_name']}, {r['obj_key']}")
        lines.append(f"util.cnc {r['obj_key']}")

    for d in job.get("dashes", []):
        sa = f"prot and chain {d['a_chain']} and resi {d['a_resi']} and name {d['a_atom']}"
        sb = f"prot and chain {d['b_chain']} and resi {d['b_resi']} and name {d['b_atom']}"
        dcol = (
            "metal_c" if d["kind"] == "metal"
            else ("salt_c" if d["kind"] == "salt_bridge" else ("atk_c" if d["kind"] == "attack" else "hb_c"))
        )
        lines.append(f"distance {d['name']}, ({sa}), ({sb})")
        lines.append(f"hide labels, {d['name']}")
        lines.append(f"set dash_color, {dcol}, {d['name']}")

    vtxt = ", \\\n  ".join(f"{float(v):.6f}" for v in view_18)
    lines.extend([
        "",
        f"set_view ( \\\n  {vtxt} \\\n)",
        "",
        f"# ray {job.get('width', 1500)}, {job.get('height', 1125)}",
        f"# png {stem}.png, dpi={job.get('dpi', 600)}",
    ])
    Path(out_pml).parent.mkdir(parents=True, exist_ok=True)
    Path(out_pml).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_pml


def generate_figure(
    pdb_path: str,
    out_stem: str,
    *,
    mode: str = "active_site",
    ligand_resns: Optional[Sequence[str]] = None,
    ligand_chain: Optional[str] = None,
    chains: Optional[Sequence[str]] = None,
    must_include_tokens: Optional[Sequence[str]] = None,
    attack_specs_raw: Optional[Sequence[str]] = None,
    markers: Optional[List[dict]] = None,
    max_residues: int = 10,
    preset_name: Optional[str] = None,
    width_px: int = 1800,
    height_px: int = 1350,
    dpi: int = 600,
    title: Optional[str] = None,
    subtitle: Optional[str] = None,
    footnote: Optional[str] = None,
    slide_w_mm: float = 152.0,
    slide_h_mm: float = 124.0,
    margin_A: float = 2.6,
    keep_raw_layers: bool = False,
    export_pdf: bool = False,
    out_html: Optional[str] = None,
) -> Dict[str, Any]:
    """Run the full 6-stage pipeline and return complete sidecar metadata (caller-relative paths)."""
    model = load_structure(pdb_path)
    if not model.atoms:
        raise RuntimeError(f"Empty structure: {pdb_path}")

    if mode == "ppi_interface":
        ch_list = list(chains) if chains else model.chains[:2]
        if len(ch_list) < 2:
            raise ValueError(f"ppi_interface needs >=2 chains, found {model.chains}")
        must_keys = parse_residue_tokens(model, must_include_tokens or [])
        plan = select_ppi_interface(
            model, ch_list[0], ch_list[1], must_include=must_keys, max_residues=max_residues
        )
        preset = preset_name or "ppi_interface_3ray"
    else:
        eff_lig_chain = ligand_chain
        if eff_lig_chain is None and attack_specs_raw:
            for sp in attack_specs_raw:
                tok = sp.split("->", 1)[0].strip().split(":")
                if len(tok) == 3 and len(tok[0]) <= 2:
                    eff_lig_chain = tok[0]
                    break
        lig_audit = audit_ligands(model, requested_resn=ligand_resns, requested_chain=eff_lig_chain)
        lig_keys = [c["key"] for c in lig_audit["selected_ligands"]]
        met_keys = [m["key"] for m in lig_audit["selected_metals"]]
        if not lig_keys and not met_keys:
            raise RuntimeError(f"No non-buffer ligands or metals found in {pdb_path}")
        chosen_ch = lig_audit["chosen_chain"]
        must_keys = parse_residue_tokens(model, must_include_tokens or [], default_chain=chosen_ch)
        atk_specs = _parse_attack_specs(attack_specs_raw or [], model, chosen_ch)
        plan = select_active_site(
            model,
            lig_keys,
            metal_keys=met_keys,
            must_include=must_keys,
            attack_specs=atk_specs,
            max_residues=max_residues,
        )
        plan.audit_warnings.extend(lig_audit["warnings"])
        preset = preset_name or "house_active_site_3ray"

    motif = resolve_motif_frame(model, plan)
    cam = solve_optimal_camera(model, plan, motif, width=width_px, height=height_px, margin_A=margin_A)

    render_res = build_and_render(
        pdb_path,
        plan,
        cam["view_18"],
        out_stem,
        preset_name=preset,
        width=width_px,
        height=height_px,
        dpi=dpi,
        markers=markers,
        keep_raw_layers=keep_raw_layers,
    )

    masks = np.load(render_res["masks_npz"])
    owner_id = masks["owner_id"]
    stick_mask = masks["stick_mask"]
    cartoon_mask = masks["cartoon_mask"]

    slide_w_pt = slide_w_mm * MM_TO_PT
    side_pad = 30.0
    rw = slide_w_pt - 2.0 * side_pad
    rh = rw * (height_px / float(width_px))
    rx = side_pad
    ry = 58.0
    needed_h_pt = ry + rh + 34.0 + 32.0
    if needed_h_pt > slide_h_mm * MM_TO_PT:
        slide_h_mm = needed_h_pt / MM_TO_PT
    rect_pt = (rx, ry, rw, rh)

    layout_res = seat_panel_labels(
        owner_id,
        stick_mask,
        cartoon_mask,
        render_res["visible_objects"],
        rect_pt,
        font_size_pt=7.0,
        bold=True,
    )

    base_name = Path(pdb_path).stem
    if title is None:
        if mode == "ppi_interface":
            title = f"{base_name}: Chain {plan.focus_chains[0]}-Chain {plan.focus_chains[1]} interface"
        else:
            l_txt = "+".join(lk[1] for lk in plan.ligand_keys)
            motif_lbl = motif.name.replace("_motif", "")
            title = f"{base_name}: {l_txt} active site ({motif_lbl})"
    if subtitle is None:
        subtitle = (
            f"Motif: {motif.name} | {len(plan.residues)} residues, "
            f"{len(plan.dashes)} contacts, {layout_res['n_leaders']} leaders"
        )
    if footnote is None:
        prov_bits = []
        if plan.notes:
            prov_bits.extend(plan.notes[:2])
        if plan.audit_warnings:
            prov_bits.extend(plan.audit_warnings[:1])
        if not prov_bits:
            prov_bits.append(
                f"Coordinates: {Path(pdb_path).name}; orthoscopic 3-ray compositing; "
                f"polar contacts <= 3.4 A (heavy-atom proxy, no explicit H)."
            )
        footnote = " ".join(prov_bits)[:210]

    comp_res = compose_single_panel_figure(
        out_stem,
        render_res["out_png"],
        layout_res,
        title=title,
        subtitle=subtitle,
        footnote=footnote,
        rect_pt=rect_pt,
        slide_w_mm=slide_w_mm,
        slide_h_mm=slide_h_mm,
        export_pdf=export_pdf,
    )

    sidecar = {
        "input_pdb": str(pdb_path),
        "mode": mode,
        "preset": preset,
        "motif": {
            "name": motif.name,
            "description": motif.description,
            "search_mode": motif.search_mode,
            "view_in_motif_frame": decompose_view_in_motif_frame(render_res["view_used"], motif),
        },
        "selection": {
            "focus_chains": plan.focus_chains,
            "ligands": [list(k) for k in plan.ligand_keys],
            "metals": [list(k) for k in plan.metal_keys],
            "waters": [
                {"key": list(w.key), "end_a": w.end_a_desc, "d_a": w.end_a_dist,
                 "end_b": w.end_b_desc, "d_b": w.end_b_dist}
                for w in plan.waters
            ],
            "residues": [
                {
                    "chain": r.chain, "resn": r.resn, "resi": r.resi, "tier": r.tier,
                    "min_dist": r.min_dist, "min_polar_dist": r.min_polar_dist,
                    "backbone_contact": r.backbone_contact,
                    "uses_backbone_stub": r.uses_backbone_stub,
                    "non_contact": r.non_contact, "role": r.role,
                    "stick_atoms": r.stick_atom_names,
                }
                for r in plan.residues
            ],
            "n_dashes": len(plan.dashes),
            "clash_census": (
                {k: v for k, v in plan.clash_info.items() if k != "excluded_residue_pairs"}
                if plan.clash_info else None
            ),
            "audit_warnings": plan.audit_warnings,
            "notes": plan.notes,
        },
        "camera": {
            "n_candidates": cam["n_candidates_evaluated"],
            "solver_metrics": cam["metrics"],
            "view_18_solved": cam["view_18"],
            "view_18_used": render_res["view_used"],
            "near_clip": cam["near_clip"],
            "far_clip": cam["far_clip"],
        },
        "render": {
            "out_png": render_res["out_png"],
            "pse": render_res["pse"],
            "size_px": render_res["size_px"],
            "outline_px": render_res["outline_px"],
            "stick_px": render_res["stick_px"],
            "dropped_invisible_labels": render_res["dropped_invisible_labels"],
            "cvd_delta_e76": render_res["cvd_delta_e76"],
            "max_anchor_to_mask_err_px": max(
                (o["anchor_to_mask_min_px"] or 0.0 for o in render_res["visible_objects"]),
                default=0.0,
            ),
        },
        "labels": layout_res,
        "outputs": comp_res,
    }
    out_pml = export_standalone_pml(render_res["job_dict"], sidecar, f"{out_stem}.pml", str(pdb_path))
    sidecar["outputs"]["pml"] = out_pml
    if out_html:
        sidecar["outputs"]["html_report"] = write_html_report(sidecar, out_html, render_res["out_png"])

    sidecar_path = f"{out_stem}.sidecar.json"
    Path(sidecar_path).write_text(json.dumps(sidecar, indent=2), encoding="utf-8")
    sidecar["sidecar_json"] = sidecar_path
    return sidecar


def run_selftest() -> int:
    """Pure-Python geometric/OOXML/HTML gates (CI-safe without PyMOL) + live PyMOL check if present."""
    fails: List[str] = []

    with tempfile.TemporaryDirectory(prefix="pymol_autofig_st_") as td:
        pdb_lines = [
            "ATOM      1  N   PRO A  10      -4.200   3.100   0.000  1.00 20.00           N",
            "ATOM      2  CA  PRO A  10      -3.000   2.300   0.000  1.00 20.00           C",
            "ATOM      3  CB  PRO A  10      -3.400   0.850   0.300  1.00 20.00           C",
            "ATOM      4  CG  PRO A  10      -4.850   0.950   0.500  1.00 20.00           C",
            "ATOM      5  CD  PRO A  10      -5.300   2.350   0.200  1.00 20.00           C",
            "ATOM      6  C   PRO A  10      -2.000   2.800   1.000  1.00 20.00           C",
            "ATOM      7  O   PRO A  10      -2.200   3.600   1.900  1.00 20.00           O",
            "ATOM      8  N   GLY A  11      -0.800   2.300   0.800  1.00 20.00           N",
            "ATOM      9  CA  GLY A  11       0.200   2.600   1.800  1.00 20.00           C",
            "ATOM     10  C   GLY A  11       1.400   1.800   1.500  1.00 20.00           C",
            "ATOM     11  O   GLY A  11       1.400   0.600   1.200  1.00 20.00           O",
            "ATOM     12  N   TRP A  12       6.000  -2.000   0.000  1.00 20.00           N",
            "ATOM     13  CA  TRP A  12       4.800  -1.400   0.000  1.00 20.00           C",
            "ATOM     14  C   TRP A  12       5.100   0.000   0.000  1.00 20.00           C",
            "ATOM     15  O   TRP A  12       6.200   0.500   0.000  1.00 20.00           O",
            "ATOM     16  CB  TRP A  12       3.600  -1.700   0.900  1.00 20.00           C",
            "ATOM     17  CG  TRP A  12       2.500  -2.200   0.000  1.00 20.00           C",
            "ATOM     18  NE1 TRP A  12       1.500  -2.400  -0.700  1.00 20.00           N",
            "ATOM     19  N   ASP A  13       9.500   4.000   0.000  1.00 20.00           N",
            "ATOM     20  CA  ASP A  13       8.500   3.000   0.000  1.00 20.00           C",
            "ATOM     21  C   ASP A  13       8.800   1.700   0.000  1.00 20.00           C",
            "ATOM     22  O   ASP A  13       9.900   1.200   0.000  1.00 20.00           O",
            "ATOM     23  CB  ASP A  13       7.500   3.200   1.100  1.00 20.00           C",
            "ATOM     24  OD1 ASP A  13       6.800   4.200   1.100  1.00 20.00           O",
            "ATOM     25  N   ARG C  50       2.500  -4.800  -1.500  1.00 20.00           N",
            "ATOM     26  CA  ARG C  50       2.200  -3.500  -1.000  1.00 20.00           C",
            "ATOM     27  C   ARG C  50       3.300  -2.800  -0.200  1.00 20.00           C",
            "ATOM     28  O   ARG C  50       4.400  -3.300  -0.100  1.00 20.00           O",
            "ATOM     29  NH1 ARG C  50       1.500  -3.800  -0.700  1.00 20.00           N",
            "HETATM   30  N1  LIG A 201       0.000   0.000   0.000  1.00 20.00           N",
            "HETATM   31  C2  LIG A 201      -1.200   0.600   0.000  1.00 20.00           C",
            "HETATM   32  N3  LIG A 201      -2.300  -0.200   0.000  1.00 20.00           N",
            "HETATM   33  C4  LIG A 201      -2.000  -1.500   0.000  1.00 20.00           C",
            "HETATM   34  C5  LIG A 201      -0.700  -1.900   0.000  1.00 20.00           C",
            "HETATM   35  N6  LIG A 201       0.400  -1.100   0.000  1.00 20.00           N",
            "HETATM   36  N1  LIG B 201      20.000  20.000  20.000  1.00 20.00           N",
            "HETATM   37  C2  LIG B 201      21.200  20.000  20.000  1.00 20.00           C",
            "HETATM   38  O   HOH S 301      -4.000  -1.500  -1.800  1.00 20.00           O",
            "HETATM   39  O   HOH S 302       0.900  -1.800  -2.200  1.00 20.00           O",
            "END",
        ]
        pdb_p = os.path.join(td, "syn.pdb")
        Path(pdb_p).write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")

        m = load_structure(pdb_p)
        au = audit_ligands(m)
        if au["chosen_chain"] != "A" or len(au["selected_ligands"]) != 1 or au["selected_ligands"][0]["n_atoms"] != 6:
            fails.append(f"ligand completeness selection failed: {au}")
        else:
            print("ligand_completeness_control: OK")

        cc = clash_census(m, "A", "C")
        if cc["locally_valid"] or cc["n_severe_clashes"] == 0:
            fails.append(f"clash_census failed: {cc}")
        else:
            print("clash_census_control: OK")

        plan = select_active_site(
            m, [au["selected_ligands"][0]["key"]],
            must_include=[("A", "ASP", "13"), ("A", "PRO", "10")],
            water_cutoff=3.5,
        )
        res_map = {r.resi: r for r in plan.residues}
        if "10" not in res_map or not {"N", "CA", "CB", "CG", "CD"}.issubset(set(res_map["10"].stick_atom_names)):
            fails.append("proline_ring_intact failed")
        else:
            print("proline_ring_intact: OK")

        if "11" not in res_map or not res_map["11"].uses_backbone_stub or not {"N", "CA", "C", "O"}.issubset(set(res_map["11"].stick_atom_names)):
            fails.append("backbone_stub failed")
        else:
            print("backbone_stub_control: OK")

        if not res_map["13"].non_contact:
            fails.append("non_contact flag missed")
        else:
            print("non_contact_flag_control: OK")

        wat_ids = {w.resi for w in plan.waters}
        if "301" in wat_ids or "302" not in wat_ids:
            fails.append(f"water_bridge_control failed: {wat_ids}")
        else:
            print("water_bridge_control: OK")

        # v0.2.1 Regression Controls (F1 covalent LLP, F2 glycan + spatial clustering, F3 flavin reactive head)
        llp_pdb = "\n".join([
            "ATOM      1  CA  LLP A  50      10.000  10.000  10.000  1.00 20.00           C",
            "ATOM      2  NZ  LLP A  50      11.500  10.000  10.000  1.00 20.00           N",
            "ATOM      3  C4A LLP A  50      12.800  10.000  10.000  1.00 20.00           C",
            "ATOM      4  O3  LLP A  50      13.600  11.000  10.000  1.00 20.00           O",
            "ATOM      5  N1  LLP A  50      14.500   9.000  10.000  1.00 20.00           N",
            "ATOM      6  NZ  LYS A  88      12.900  10.000  12.900  1.00 20.00           N",
            "HETATM    7 CA   CA  A 901      40.000  40.000  40.000  1.00 20.00          CA",
            "END",
        ]) + "\n"
        llp_p = os.path.join(td, "llp_syn.pdb")
        Path(llp_p).write_text(llp_pdb, encoding="utf-8")
        ml = load_structure(llp_p)
        al = audit_ligands(ml)
        if not al["selected_ligands"] or al["selected_ligands"][0]["resn"] != "LLP" or al["selected_metals"]:
            fails.append(f"llp_internal_aldimine_control failed: {al}")
        else:
            print("llp_internal_aldimine_control: OK")

        gly_pdb = "\n".join([
            "ATOM      1  CG  HIS A 100       0.000   0.000   0.000  1.00 20.00           C",
            "HETATM    2  O4' SAM A 301       3.000   0.000   0.000  1.00 20.00           O",
            "HETATM    3  SD  SAM A 301       5.500   0.000   0.000  1.00 20.00           S",
            "HETATM    4  C1  NAG A 401      28.000   0.000   0.000  1.00 20.00           C",
            "HETATM    5  C1  UNL A 402      30.000  30.000  30.000  1.00 20.00           C",
            "END",
        ]) + "\n"
        gly_p = os.path.join(td, "gly_syn.pdb")
        Path(gly_p).write_text(gly_pdb, encoding="utf-8")
        mg = load_structure(gly_p)
        ag = audit_ligands(mg)
        if [c["resn"] for c in ag["selected_ligands"]] != ["SAM"]:
            fails.append(f"glycan_pocket_clustering_control failed: {ag['selected_ligands']}")
        else:
            print("glycan_pocket_clustering_control: OK")

        flavin_pdb = "\n".join([
            "HETATM    1  N1  FMN A 201       0.000   0.000   0.000  1.00 20.00           N",
            "HETATM    2  C2  FMN A 201       1.300   0.000   0.000  1.00 20.00           C",
            "HETATM    3  N3  FMN A 201       2.000   1.200   0.000  1.00 20.00           N",
            "HETATM    4  C4  FMN A 201       1.300   2.400   0.000  1.00 20.00           C",
            "HETATM    5  O4  FMN A 201       2.000   3.400   0.000  1.00 20.00           O",
            "HETATM    6  C4X FMN A 201       0.000   2.400   0.000  1.00 20.00           C",
            "HETATM    7  N5  FMN A 201      -0.600   3.600   0.000  1.00 20.00           N",
            "HETATM    8  N10 FMN A 201      -1.200   1.200   0.000  1.00 20.00           N",
            "HETATM    9  P   FMN A 201      14.000   0.000   0.000  1.00 20.00           P",
            "ATOM     10  NE2 HIS A  55       0.000   3.600   3.100  1.00 20.00           N",
            "ATOM     11  N   GLY A  12      14.000   0.000   2.800  1.00 20.00           N",
            "END",
        ]) + "\n"
        fl_p = os.path.join(td, "flavin_syn.pdb")
        Path(fl_p).write_text(flavin_pdb, encoding="utf-8")
        mf_m = load_structure(fl_p)
        af_m = audit_ligands(mf_m)
        pf_m = select_active_site(mf_m, [af_m["selected_ligands"][0]["key"]], max_residues=1)
        f_frame = resolve_motif_frame(mf_m, pf_m)
        if pf_m.residues[0].resn != "HIS" or float(np.linalg.norm(f_frame.center - np.array([0.4, 2.0, 0.0]))) > 2.5:
            fails.append(f"flavin_reactive_head_control failed: res={pf_m.residues}, center={f_frame.center}")
        else:
            print("flavin_reactive_head_control: OK")

        # Pure-Python MotifFrame R0 + CameraSolver + Synthetic 3-ray compositor + OOXML gate + HTML report
        motif = resolve_motif_frame(m, plan)
        R0 = motif.R0
        if np.linalg.norm(R0.T @ R0 - np.eye(3)) > 1e-4 or abs(np.linalg.det(R0) - 1.0) > 1e-4:
            fails.append("MotifFrame R0 not valid SO(3)")
        else:
            print(f"motif_frame_so3_control: OK ({motif.name})")

        cam = solve_optimal_camera(m, plan, motif, width=400, height=300)
        if len(cam["view_18"]) != 18:
            fails.append("camera_solver did not return 18-tuple view")
        else:
            print(f"camera_solver_control: OK ({cam['n_candidates_evaluated']} candidates)")

        # Synthetic 12-blob dense label layout + PPTX gate + SVG + Mode B HTML check (zero PyMOL required)
        H_s, W_s = 300, 400
        owner = np.zeros((H_s, W_s), dtype=np.int32)
        stick = np.zeros((H_s, W_s), dtype=bool)
        cart = np.zeros((H_s, W_s), dtype=bool)
        objs = []
        for idx_b in range(12):
            ang = 2.0 * np.pi * idx_b / 12.0
            cx = int(round(200 + 68 * np.cos(ang)))
            cy = int(round(150 + 54 * np.sin(ang)))
            owner[cy - 6:cy + 7, cx - 6:cx + 7] = idx_b + 1
            stick[cy - 6:cy + 7, cx - 6:cx + 7] = True
            objs.append({
                "id": idx_b + 1, "obj_key": f"b_{idx_b}", "kind": "residue",
                "label_text": f"Res{idx_b + 101}", "color_hex": "#000000", "non_contact": False,
            })
        lay = seat_panel_labels(owner, stick, cart, objs, (30.0, 58.0, 320.0, 240.0), font_size_pt=7.0)
        if lay["n_labels"] != 12 or lay["leader_crossings"] != 0:
            fails.append(f"12-blob label_layout failed: {lay}")
        else:
            print(f"label_layout_control: OK (12 labels, {lay['n_leaders']} leaders, 0 crossings)")

        # Synthetic 3-pass render + compose + positive/negative PPTX gate
        syn_stem = os.path.join(td, "syn_3ray")
        base = np.full((H_s, W_s, 3), 255, dtype=np.uint8)
        base[80:220, 80:320] = [190, 215, 225]
        s0 = np.full((H_s, W_s, 3), 255, dtype=np.uint8)
        s0[stick] = [230, 159, 0]
        s1 = s0.copy()
        s1[143:157, 130:270] = [40, 40, 40]
        idmap = np.full((H_s, W_s, 3), 255, dtype=np.uint8)
        wobjs = []
        for o in objs:
            oid = o["id"]
            col = [30 + (oid * 17) % 180, 40 + (oid * 37) % 180, 50 + (oid * 53) % 180]
            idmap[owner == oid] = col
            wobjs.append({**o, "rgb255": col, "anchor_xyz": [0.0, 0.0, 0.0], "all_xyz": [[0.0, 0.0, 0.0]]})
        Image.fromarray(base).save(f"{syn_stem}_base.png", format="PNG")
        Image.fromarray(s0).save(f"{syn_stem}_s0.png", format="PNG")
        Image.fromarray(s1).save(f"{syn_stem}_s1.png", format="PNG")
        Image.fromarray(idmap).save(f"{syn_stem}_idmap.png", format="PNG")
        Path(f"{syn_stem}_worker_manifest.json").write_text(json.dumps({
            "view_used": cam["view_18"], "obs_rgb255": [10, 10, 10], "objects": wobjs,
        }), encoding="utf-8")
        m_res = merge_three_layers_and_audit(syn_stem, W_s, H_s, 300)
        comp = compose_single_panel_figure(
            syn_stem, m_res["out_png"], lay,
            title="Synthetic Active Site Test", subtitle="Sub-test | G1-G3 gate",
            footnote="Synthetic positive/negative verification.", rect_pt=(30.0, 58.0, 320.0, 240.0),
            slide_w_mm=152.0, slide_h_mm=124.0,
        )
        if not comp["label_gate"]["ok"] or comp["margins_pt"].get("min_margin_pt", 0.0) < 28.8:
            fails.append(f"Synthetic PPTX gate/margins failed: {comp}")
        else:
            print(f"native_ooxml_gate_control: OK (margin={comp['margins_pt']['min_margin_pt']}pt)")

        # Negative control: overlapping ink label MUST fail run_label_gate
        bad_sl = FigureSlide(slide_w_mm=152.0, slide_h_mm=124.0)
        bad_sl.add_picture("p", m_res["out_png"], 30.0, 58.0, 320.0, 240.0)
        bad_sl.add_textbox("bad_lbl", "Overlap", 180.0, 175.0, 28.0, 8.8, size_pt=7.0)
        bad_pptx = os.path.join(td, "bad.pptx")
        write_pptx_slides(bad_pptx, [bad_sl])
        if run_label_gate(bad_pptx)["ok"]:
            fails.append("Negative gate control failed: overlapping/dark label was not rejected")
        else:
            print("native_gate_negative_control: OK")

        # SVG XML + Mode B HTML validity
        ET.fromstring(Path(comp["svg"]).read_text(encoding="utf-8"))
        syn_sc = {
            "input_pdb": "syn.pdb", "mode": "active_site", "preset": "house_active_site_3ray",
            "motif": {"name": motif.name, "view_in_motif_frame": {"azimuth_deg": 0.0, "elevation_deg": 0.0, "roll_deg": 0.0}},
            "selection": {"residues": [{"chain": "A", "resn": "PRO", "resi": "10", "tier": 1, "role": "steric", "min_dist": 3.2, "stick_atoms": ["N", "CA"]}], "n_dashes": 1, "waters": []},
            "render": {"cvd_delta_e76": m_res["cvd_delta_e76"]},
            "labels": lay,
            "outputs": comp,
        }
        html_p = os.path.join(td, "syn.html")
        write_html_report(syn_sc, html_p, m_res["out_png"])
        if "data-en=" not in Path(html_p).read_text(encoding="utf-8"):
            fails.append("HTML bilingual report missing data-en markers")
        else:
            print("mode_b_html_svg_control: OK")

        # Live PyMOL 4-pass render test when pymol binary is available locally
        if find_pymol_binary():
            out_stem = os.path.join(td, "live_fig")
            res = generate_figure(
                pdb_p, out_stem,
                mode="active_site",
                must_include_tokens=["A:10", "A:13"],
                width_px=900, height_px=675, dpi=300,
                out_html=os.path.join(td, "live.html"),
            )
            max_err_px = res["render"]["max_anchor_to_mask_err_px"]
            if max_err_px > 2.0 or not res["outputs"]["label_gate"]["ok"] or not os.path.exists(res["outputs"]["pml"]):
                fails.append(f"Live PyMOL render gate failed: err={max_err_px}")
            else:
                print(f"live_pymol_4pass_control: OK (uv_err={max_err_px}px <= 2.0, .pml & .pptx PASS)")
        else:
            print("live_pymol_4pass_control: SKIPPED (no PyMOL binary on PATH; pure-Python gates PASS)")

    if fails:
        print("SELFTEST FAILED:")
        for f in fails:
            print("  -", f)
        return 1
    print("ALL SELFTEST GATES PASSED")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Publication-Grade Headless PyMOL Figure Engine")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--pdb", help="Input .pdb or .cif")
    ap.add_argument("--mode", choices=("active_site", "ppi_interface"), default="active_site")
    ap.add_argument("--ligand", help="Comma-separated ligand resn(s), e.g. AKG,TAU")
    ap.add_argument("--ligand-chain", help="Optional pinned ligand chain ID")
    ap.add_argument("--chains", help="Comma-separated chains for ppi_interface, e.g. A,B")
    ap.add_argument("--must-include", help="Comma-separated chain:resi tokens, e.g. A:56,B:238")
    ap.add_argument("--attack", action="append", default=[], help="Reaction distance e.g. A:10:OG->A:LIG:C4")
    ap.add_argument("--max-residues", type=int, default=10)
    ap.add_argument("--preset", help="house_active_site_3ray | ppi_interface_3ray | emerald_3ray")
    ap.add_argument("--size", default="1800x1350", help="WxH pixels")
    ap.add_argument("--dpi", type=int, default=600)
    ap.add_argument("--out", help="Output stem path")
    ap.add_argument("--html", help="Optional Mode B offline interactive HTML report path")
    ap.add_argument("--pdf", action="store_true", help="Export editable native vector .pdf if PyMuPDF installed")
    ap.add_argument("--title")
    ap.add_argument("--subtitle")
    ap.add_argument("--footnote")
    args = ap.parse_args()

    if args.selftest:
        return run_selftest()

    if not args.pdb or not args.out:
        ap.error("--pdb and --out are required unless --selftest is set")

    w_str, h_str = args.size.lower().split("x")
    res = generate_figure(
        args.pdb,
        args.out,
        mode=args.mode,
        ligand_resns=[x.strip() for x in args.ligand.split(",")] if args.ligand else None,
        ligand_chain=args.ligand_chain,
        chains=[x.strip() for x in args.chains.split(",")] if args.chains else None,
        must_include_tokens=[x.strip() for x in args.must_include.split(",")] if args.must_include else None,
        attack_specs_raw=args.attack,
        max_residues=args.max_residues,
        preset_name=args.preset,
        width_px=int(w_str),
        height_px=int(h_str),
        dpi=args.dpi,
        title=args.title,
        subtitle=args.subtitle,
        footnote=args.footnote,
        export_pdf=args.pdf,
        out_html=args.html,
    )
    print(json.dumps({
        "out_png": res["render"]["out_png"],
        "composed_png": res["outputs"]["composed_png"],
        "pptx": res["outputs"]["pptx"],
        "svg": res["outputs"]["svg"],
        "pml": res["outputs"]["pml"],
        "pdf": res["outputs"].get("pdf"),
        "html_report": res["outputs"].get("html_report"),
        "motif": res["motif"]["name"],
        "n_residues": len(res["selection"]["residues"]),
        "n_leaders": res["labels"]["n_leaders"],
        "label_gate_ok": res["outputs"]["label_gate"]["ok"],
        "min_margin_pt": res["outputs"]["margins_pt"].get("min_margin_pt"),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
