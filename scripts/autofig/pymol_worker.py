#!/usr/bin/env python3
"""pymol_worker.py — Executed inside headless `/opt/homebrew/bin/pymol -cq pymol_worker.py -- job.json`.

Performs 4 zero-baked-text ray-traced passes under an identical locked `set_view`:
  Pass 1: _base.png  (semi-transparent cartoon + sticks + spheres + dashes, ray_trace_mode=0)
  Pass 2: _s0.png    (sticks + spheres + dashes only, ray_trace_mode=0, untinted foreground sticks)
  Pass 3: _s1.png    (sticks + spheres + dashes only, ray_trace_mode=1, black outline)
  Pass 4: _idmap.png (flat unlit semantic ID map for exact pixel-owner masks)
Also saves `<out_stem>.pse` for interactive inspection/tweaking.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def _or_join(parts):
    if not parts:
        return "none"
    if len(parts) == 1:
        return parts[0]
    return "(" + " or ".join(parts) + ")"


def _sel_res(obj, chain, resi):
    return f"({obj} and chain {chain} and resi {resi})"


def _sel_atoms(obj, chain, resi, names):
    nm = "+".join(names)
    return f"({obj} and chain {chain} and resi {resi} and name {nm})"


def _build_id_palette(n):
    levels = [0, 51, 102, 153, 204]
    cols = []
    for r in levels:
        for g in levels:
            for b in levels:
                if (r, g, b) in ((0, 0, 0), (204, 204, 204)):
                    continue
                cols.append([r / 255.0, g / 255.0, b / 255.0, r, g, b])
    if n > len(cols):
        raise RuntimeError(f"Too many semantic IDs ({n} > {len(cols)})")
    return cols[:n]


def main():
    from pymol import cmd

    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
    # When invoked via `pymol -cq pymol_worker.py -- job.json`, PyMOL strips `--` or keeps script in argv
    argv = [a for a in argv if a != pymol_worker_path] if "pymol_worker_path" in locals() else argv
    if not argv or argv[0] == "--help":
        print("Usage: pymol -cq pymol_worker.py -- /abs/path/job.json")
        return 0
    job_path = argv[-1]
    job = json.loads(Path(job_path).read_text(encoding="utf-8"))

    out_stem = job["out_stem"]
    Path(out_stem).parent.mkdir(parents=True, exist_ok=True)
    width = int(job["width"])
    height = int(job["height"])
    dpi = int(job.get("dpi", 600))

    cmd.reinitialize()
    cmd.set("retain_order", 0)
    cmd.set("cif_use_auth", 1)
    cmd.load(job["structure_path"], "prot")

    n_all = cmd.count_atoms("prot")
    if n_all == 0:
        raise RuntimeError(f"Loaded 0 atoms from {job['structure_path']}")

    cmd.remove("hydrogens")
    cmd.remove('prot and not (alt ""+A)')

    # Global house style settings (anchored to #10 spec & pymol_deck_render.py v2.1)
    cmd.bg_color("white")
    cmd.hide("everything", "all")
    cmd.hide("labels", "all")

    settings = {
        "orthoscopic": 1,
        "valence": 0,
        "stick_radius": float(job.get("stick_radius", 0.24)),
        "cartoon_transparency": float(job.get("cartoon_transparency", 0.65)),
        "cartoon_fancy_helices": 0,
        "cartoon_smooth_loops": 0,
        "cartoon_side_chain_helper": 0,
        "ray_opaque_background": 1,
        "ray_shadows": 0,
        "antialias": 2,
        "specular": 0.0,
        "ambient": 0.50,
        "direct": 1.00,
        "reflect": 0.45,
        "shininess": 55,
        "depth_cue": 1,
        "fog_start": 0.74,
        "field_of_view": 20.0,
        "dash_gap": 0.28,
        "dash_length": 0.26,
        "dash_radius": 0.055,
    }
    for k, v in settings.items():
        cmd.set(k, v)

    # Register named palette colors
    palette = job["palette"]
    for cname, rgb in palette.items():
        cmd.set_color(cname, [float(rgb[0]), float(rgb[1]), float(rgb[2])])

    # Cartoon context (show all focus chains; or whole polymer for active_site if multi-chain)
    cartoon_chains = job.get("cartoon_chains") or []
    if job["mode"] == "ppi_interface" and len(cartoon_chains) >= 2:
        ca, cb = cartoon_chains[0], cartoon_chains[1]
        c_sel = f"prot and polymer and chain {ca}+{cb}"
        cmd.show("cartoon", c_sel)
        cmd.color("ppi_a_car", f"prot and polymer and chain {ca}")
        cmd.color("ppi_b_car", f"prot and polymer and chain {cb}")
        cmd.set("ray_interior_color", "grey85")
    else:
        c_sel = f"prot and polymer and chain {'+'.join(cartoon_chains)}" if cartoon_chains else "prot and polymer"
        cmd.show("cartoon", c_sel)
        cmd.color("cartoon_main", c_sel)
        cmd.set("ray_interior_color", "cartoon_main")

    # Show ligands
    semantic_objects = []  # list of dicts: {id_idx, name, kind, sel, label_text, color_hex}
    lig_stick_r = float(job.get("ligand_stick_radius", 0.26))
    for lig in job.get("ligands", []):
        lsel = _sel_res("prot", lig["chain"], lig["resi"]) + f" and resn {lig['resn']}"
        n_l = cmd.count_atoms(lsel)
        if n_l == 0:
            raise RuntimeError(f"Empty ligand selection: {lsel}")
        cmd.show("sticks", lsel)
        cmd.set("stick_radius", lig_stick_r, lsel)
        cname = lig["color_name"]
        cmd.color(cname, f"({lsel}) and elem C")
        cmd.util.cnc(lsel)
        semantic_objects.append({
            "obj_key": lig["obj_key"],
            "kind": "ligand",
            "sel": lsel,
            "label_text": lig["label_text"],
            "anchor_sel": lsel,
            "color_hex": lig["label_hex"],
        })

    # Show optional reaction-center marker sphere (e.g. C4'' / CG) keeping stick attached
    for mk in job.get("markers", []):
        msel = mk["sel"]
        if cmd.count_atoms(msel) > 0:
            cmd.show("spheres", msel)
            cmd.show("sticks", msel)
            cmd.set("sphere_scale", float(mk.get("scale", 0.28)), msel)
            cmd.color(mk.get("color_name", "mark_c"), msel)

    # Show metals
    for met in job.get("metals", []):
        msel = _sel_res("prot", met["chain"], met["resi"]) + f" and resn {met['resn']}"
        if cmd.count_atoms(msel) > 0:
            cmd.show("spheres", msel)
            cmd.set("sphere_scale", float(met.get("scale", 0.45)), msel)
            cmd.color(met.get("color_name", "metal_c"), msel)
            semantic_objects.append({
                "obj_key": met["obj_key"],
                "kind": "metal",
                "sel": msel,
                "label_text": met["label_text"],
                "anchor_sel": msel,
                "color_hex": met.get("label_hex", "#404040"),
            })

    # Show bridging waters (only verified true bridges)
    for wat in job.get("waters", []):
        wsel = _sel_res("prot", wat["chain"], wat["resi"]) + " and solvent"
        if cmd.count_atoms(wsel) > 0:
            cmd.show("spheres", wsel)
            cmd.set("sphere_scale", 0.24, wsel)
            cmd.color("red", wsel)

    # Show residues with exact atom grammar
    for res in job.get("residues", []):
        rsel = _sel_atoms("prot", res["chain"], res["resi"], res["stick_atom_names"])
        if cmd.count_atoms(rsel) == 0:
            continue
        cmd.show("sticks", rsel)
        cmd.set("stick_radius", float(job.get("stick_radius", 0.24)), rsel)
        cmd.color(res["color_name"], f"({rsel}) and elem C")
        cmd.util.cnc(rsel)
        anc_sel = _sel_atoms("prot", res["chain"], res["resi"], [res["anchor_atom"]])
        if cmd.count_atoms(anc_sel) == 0:
            anc_sel = rsel
        semantic_objects.append({
            "obj_key": res["obj_key"],
            "kind": "residue",
            "sel": rsel,
            "label_text": res["label_text"],
            "anchor_sel": anc_sel,
            "color_hex": res.get("label_hex", "#000000"),
            "non_contact": bool(res.get("non_contact", False)),
        })

    # Create distance dashes (labels ALWAYS hidden; attack dashes also tracked in semantic objects)
    dash_names = []
    attack_dash_objects = []
    for d in job.get("dashes", []):
        sa = f"prot and chain {d['a_chain']} and resi {d['a_resi']} and name {d['a_atom']}"
        sb = f"prot and chain {d['b_chain']} and resi {d['b_resi']} and name {d['b_atom']}"
        if cmd.count_atoms(sa) == 0 or cmd.count_atoms(sb) == 0:
            continue
        dname = d["name"]
        cmd.distance(dname, sa, sb, 6.0, mode=0)
        cmd.hide("labels", dname)
        if d["kind"] == "attack":
            cmd.set("dash_color", "atk_c", dname)
            cmd.set("dash_radius", 0.085, dname)
            cmd.set("dash_length", 0.28, dname)
            cmd.set("dash_gap", 0.22, dname)
            attack_dash_objects.append({
                "obj_key": dname,
                "kind": "attack_dash",
                "dname": dname,
                "label_text": f"{d['dist']:.1f} \u00c5",
                "a_xyz": d["a_xyz"],
                "b_xyz": d["b_xyz"],
                "color_hex": "#0D8C40",
            })
        elif d["kind"] == "salt_bridge":
            cmd.set("dash_color", "salt_c", dname)
            cmd.set("dash_radius", 0.065, dname)
        elif d["kind"] == "metal":
            cmd.set("dash_color", "hb_c", dname)
            cmd.set("dash_radius", 0.055, dname)
        else:
            cmd.set("dash_color", "hb_c", dname)
            cmd.set("dash_radius", 0.055, dname)
        dash_names.append((dname, d["kind"]))

    # Apply locked orthographic camera
    cmd.viewport(width, height)
    view_18 = [float(x) for x in job["view_18"]]
    cmd.set_view(view_18)
    cmd.set("orthoscopic", 1)
    cmd.set("field_of_view", 20.0)
    cmd.deselect()

    # Save reproducible session before rendering
    cmd.save(f"{out_stem}.pse")

    # Export exact 3D anchor coordinates as seen by PyMOL + view_used
    view_used = [float(x) for x in cmd.get_view()]
    for so in semantic_objects:
        coords = []
        cmd.iterate_state(1, so["anchor_sel"], "coords.append([x, y, z])", space={"coords": coords})
        so["anchor_xyz"] = coords[0] if coords else None
        all_c = []
        cmd.iterate_state(1, so["sel"], "all_c.append([x, y, z])", space={"all_c": all_c})
        so["all_xyz"] = all_c

    # ---- Pass 1: Base (semi-transparent cartoon + sticks + dashes, no outline) ----
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_trace_mode", 0)
    cmd.ray(width, height)
    cmd.png(f"{out_stem}_base.png", dpi=dpi)

    # ---- Pass 2: Sticks + spheres + dashes only, no outline ----
    cmd.hide("cartoon", "all")
    cmd.hide("surface", "all")
    cmd.ray(width, height)
    cmd.png(f"{out_stem}_s0.png", dpi=dpi)

    # ---- Pass 3: Sticks + spheres + dashes only, black outline ----
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_color", "black")
    cmd.ray(width, height)
    cmd.png(f"{out_stem}_s1.png", dpi=dpi)

    # ---- Pass 4: Flat unlit Semantic ID Map ----
    # Assign distinct flat RGBs to every labelled object + background polar dashes + waters
    n_ids = len(semantic_objects) + len(attack_dash_objects) + 2
    id_cols = _build_id_palette(n_ids)

    cmd.set("antialias", 0)
    cmd.set("ray_trace_mode", 0)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("light_count", 1)
    cmd.set("ambient", 1.0)
    cmd.set("direct", 0.0)
    cmd.set("reflect", 0.0)
    cmd.set("specular", 0.0)
    cmd.set("spec_reflect", 0.0)

    id_table = []
    idx_cursor = 0
    # Background unlabelled obstacle color (other dashes, waters)
    bg_obs_rgb = id_cols[idx_cursor]
    idx_cursor += 1
    cmd.set_color("id_obs", bg_obs_rgb[:3])
    cmd.color("id_obs", "prot and solvent")
    for dname, dkind in dash_names:
        if dkind != "attack":
            cmd.set("dash_color", "id_obs", dname)

    for so in semantic_objects:
        c = id_cols[idx_cursor]
        idx_cursor += 1
        cname = f"id_{idx_cursor}"
        cmd.set_color(cname, c[:3])
        cmd.color(cname, so["sel"])
        id_table.append({
            "id": idx_cursor,
            "obj_key": so["obj_key"],
            "kind": so["kind"],
            "label_text": so["label_text"],
            "color_hex": so["color_hex"],
            "non_contact": so.get("non_contact", False),
            "rgb255": [c[3], c[4], c[5]],
            "anchor_xyz": so["anchor_xyz"],
            "all_xyz": so["all_xyz"],
        })

    for ao in attack_dash_objects:
        c = id_cols[idx_cursor]
        idx_cursor += 1
        cname = f"id_{idx_cursor}"
        cmd.set_color(cname, c[:3])
        cmd.set("dash_color", cname, ao["dname"])
        mid_xyz = [0.5 * (ao["a_xyz"][k] + ao["b_xyz"][k]) for k in range(3)]
        id_table.append({
            "id": idx_cursor,
            "obj_key": ao["obj_key"],
            "kind": "attack_dash",
            "label_text": ao["label_text"],
            "color_hex": ao["color_hex"],
            "non_contact": False,
            "rgb255": [c[3], c[4], c[5]],
            "anchor_xyz": mid_xyz,
            "all_xyz": [ao["a_xyz"], ao["b_xyz"]],
        })

    cmd.ray(width, height)
    cmd.png(f"{out_stem}_idmap.png", dpi=dpi)

    manifest = {
        "width": width,
        "height": height,
        "dpi": dpi,
        "view_used": view_used,
        "obs_rgb255": [bg_obs_rgb[3], bg_obs_rgb[4], bg_obs_rgb[5]],
        "objects": id_table,
    }
    Path(f"{out_stem}_worker_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(f"[pymol_worker] rendered 4 passes + pse at {out_stem}")
    cmd.quit()
    return 0


# Execute unconditionally: PyMOL `pymol -cq script.py` runs with __name__ == 'pymol'
if __name__ in ("__main__", "pymol"):
    rc = main()
    if rc:
        raise SystemExit(rc)
