#!/usr/bin/env python3
"""pocket_cutaway -- cross-section of a ligand pocket: the PROTEIN is cut, the ligand is not.

Plain PyMOL (`show surface` + `clip near`) cuts every object, ligand included, and says nothing.
This driver renders separate layers through one camera and composites them depth-correctly:

  A  protein surface behind the cut plane          (surface lighting)
  M  same, other ray_interior_color                (A vs M = exact cut-face mask)
  J  A + ligand behind the plane, flat colour      (A vs J = ligand pixels not occluded)
  F  ligand in front of the plane                  (always nearest to the camera)
  S0/S1 whole ligand, stick style, without / with outline
  result = A + cut-face contour + S0 where the ligand is visible + outline on sticks only

Run with a Python that has numpy + Pillow; PyMOL is called as a subprocess.

  pocket_cutaway.py STRUCTURE --ligand "chain A and resn BTN" --protein "polymer and chain A" \
      --wall-color 0.8,1,1 --out figs/pocket [--style-from my_figure.py] [--view v.json | --scan 60] \
      [--named "A/79+A/108"]

Without --view the camera looks down the pocket mouth (the direction with the fewest protein atoms in a
5 A cylinder from the ligand centroid), and the plane is no longer put through the ligand: it moves toward the
camera until at most --max-lining-cut % (default 10) of the protein atoms within 4 A of the ligand, and no
side-chain atom of a --named residue, lie in front of it. --scan adds the mouth axis to its candidates and
scores the kept lining. A previous OUT.json fed back as --view reproduces the image only with --keep-frame.

Everything measured goes into OUT.json. Exit 2 = a gate refused; the message names the switch that
records the decision. Method, gates and defaults: README.md
"""
import json
import math
import os
import sys

# ---- defaults. --style-from overrides the stick block by READING an existing figure script. ----
STICKS = dict(valence=0, stick_radius=0.25, ray_shadows=0, antialias=2, specular=0.0, ambient=0.50,
              direct=1.00, reflect=0.45, shininess=55, ray_trace_color="black")
# Surface lighting is a separate block: under the stick lighting a surface saturates.
SURFACE = dict(ambient=0.66, direct=0.45, reflect=0.0, specular=0.0, ray_shadows=0, antialias=2,
               ambient_occlusion_mode=1, ambient_occlusion_scale=10, ambient_occlusion_smooth=8,
               surface_quality=2, solvent_radius=1.4, surface_mode=0, surface_cavity_mode=0,
               # 1 silently disables ray_interior_color: the cut face turns into visible back-faces
               two_sided_lighting=0,
               # fog is measured from the near plane, which is what a cut moves
               depth_cue=0, transparency=0, ray_trace_mode=0)
LIG_C, OUT_DILATE, OUT_GAIN = (0.902, 0.624, 0.0), 2, 1.25
DESIGN_W = 1854                                  # px width at which OUT_DILATE was chosen
NEAR_A = 5.0                                     # what counts as lining the ligand, angstrom
LINING_A = 4.0                                   # the wall the cut may not take away, angstrom
MOUTH_R, MOUTH_L = 5.0, 25.0                     # cylinder that finds the pocket mouth, angstrom

HEAVY = dict(ALA=5, ARG=11, ASN=8, ASP=8, CYS=6, GLN=9, GLU=9, GLY=4, HIS=10, ILE=8, LEU=8, LYS=9,
             MET=8, PHE=11, PRO=7, SER=6, THR=7, TRP=14, TYR=12, VAL=7)


# =================================================================== PyMOL worker
def worker(job):
    from pymol import cmd
    log = {}

    def coords(sel):
        out = []
        cmd.iterate_state(1, sel, "out.append((x,y,z))", space={"out": out})
        return out

    def depth(pts, v):
        R, o, dist = v[0:9], v[12:15], v[11]
        return [-(R[2] * (p[0] - o[0]) + R[5] * (p[1] - o[1]) + R[8] * (p[2] - o[2]) + dist) for p in pts]

    def refuse(msg):
        json.dump(dict(refused=msg, log=log), open(job["out"] + ".worker.json", "w"))
        print("REFUSED:", msg)
        cmd.quit(2)
        sys.exit(2)

    cmd.load(job["structure"], "m")
    cmd.remove("hydrogens")
    log["altloc_atoms"] = cmd.count_atoms('m and not alt ""')
    cmd.remove('m and not (alt ""+A)')
    lig = f"m and ({job['ligand']})"
    n_lig = cmd.count_atoms(lig)
    if not n_lig:
        refuse(f"ligand selection matches 0 atoms: {job['ligand']}")
    log["ligand_atoms"] = n_lig
    per = {}
    cmd.iterate(lig, "per[(chain,resn,resi)] = per.get((chain,resn,resi),0)+1", space={"per": per})
    log["ligand_residues"] = {"/".join(k): v for k, v in per.items()}
    if len(per) > 1 and not job["multi_ligand"]:
        refuse(f"ligand selection spans {len(per)} residues {sorted(per)}: pin one, or --multi-ligand")
    # gate: one residue in two pieces = atoms not modelled (a ligand missing one atom still looks complete)
    mdl = cmd.get_model(lig)
    pieces = fragments(len(mdl.atom), [tuple(b.index[:2]) for b in mdl.bond])
    el = {}
    cmd.iterate(lig, "e[elem] = e.get(elem,0)+1", space={"e": el})
    log["ligand_elements"], log["ligand_fragments"] = dict(sorted(el.items())), pieces
    if pieces > len(per) and not job["allow_fragmented"]:
        refuse(f"the ligand is {pieces} disconnected pieces ({n_lig} atoms, {log['ligand_elements']}): atoms are "
               "missing from the model. Use another chain, or --allow-fragmented and say so in the caption")
    prot = f"m and ({job['protein']}) and not ({lig})"
    if not cmd.count_atoms(prot):
        refuse(f"protein selection matches 0 atoms: {job['protein']}")

    # gate: a chain lining the pocket but absent from the surface draws a false opening
    lining = {}
    cmd.iterate(f"m and polymer and not ({lig}) within {NEAR_A} of ({lig})",
                "l[chain] = l.get(chain,0)+1", space={"l": lining})
    inside = set(cmd.get_chains(prot))
    log["lining_atoms_by_chain"] = lining
    missing = sorted(set(lining) - inside)
    if missing and not job["allow_missing_chain"]:
        refuse(f"chain(s) {missing} line the ligand within {NEAR_A} A ({lining}) but are not in --protein: "
               "the section would show an opening that is not there. Add them, or --allow-missing-chain")
    # gate: het groups in the pocket belong somewhere explicit
    het = {}
    cmd.iterate(f"m and not polymer and not solvent and not ({lig}) within {NEAR_A} of ({lig})",
                "h[(resn,chain,resi)] = 1", space={"h": het})
    kept = set((job["het_sticks"] or "").split("+")) | set((job["het_wall"] or "").split("+")) \
        | set((job["ignore_het"] or "").split("+"))
    loose = sorted(k for k in het if k[0] not in kept)
    if loose:
        refuse(f"non-polymer groups within {NEAR_A} A of the ligand are in neither object: {loose}. "
               "Assign each resn to --het-sticks, --het-wall or --ignore-het")
    log["het_near_ligand"] = ["/".join(k) for k in het]
    # report: unmodelled stretches and truncated side chains near the pocket also draw false openings
    gaps, trunc = [], []
    for ch in inside:
        ca = []
        cmd.iterate_state(1, f"{prot} and chain '{ch}' and name CA and polymer", "ca.append((resv,x,y,z))",
                          space={"ca": ca})
        ca = sorted(set(ca))
        ligxyz = coords(lig)
        for a, b in zip(ca, ca[1:]):
            if b[0] - a[0] > 1:
                d = min(min(math.dist(a[1:], p), math.dist(b[1:], p)) for p in ligxyz)
                if d < 15:
                    gaps.append(f"{ch}/{a[0]}-{b[0]} (flank {d:.1f} A from ligand)")
    cnt = {}
    cmd.iterate(f"byres ({prot} within 8 of ({lig}))",
                "c.setdefault((chain,resi,resn),set()).add(name)", space={"c": cnt})
    for (ch, ri, rn), names in cnt.items():
        want = HEAVY.get(rn)
        if want and len(names - {"OXT"}) < want:
            trunc.append(f"{ch}/{rn}{ri} {len(names - {'OXT'})}/{want} heavy atoms")
    log["unmodelled_gaps_within_15A"], log["truncated_residues_within_8A"] = gaps, sorted(trunc)

    # objects. create(), never `show surface` on part of m: a partial surface has holes at interfaces.
    wall = prot
    if job["het_wall"]:
        wall = f"({prot}) or (m and resn {job['het_wall']} within 15 of ({lig}))"
    cmd.create("prot", wall)
    cmd.flag("ignore", "prot", "clear")            # HETATM are ignored by surfaces unless cleared
    ls = lig
    if job["het_sticks"]:
        ls = f"({lig}) or (byres (m and resn {job['het_sticks']} within {NEAR_A} of ({lig})))"
    cmd.create("lig", ls)
    cmd.delete("m")
    log["protein_atoms"], log["stick_atoms"] = cmd.count_atoms("prot"), cmd.count_atoms("lig")

    # the wall the cut may not take away, and the residues the figure is about
    lin_sel = f"prot within {LINING_A} of lig"
    lin_xyz = coords(lin_sel)
    lin_res = {}
    # residues reported by name: the wider NEAR_A shell, so a 4.05 A contact is not left out of the caption
    cmd.iterate_state(1, f"byres (prot within {NEAR_A} of lig) and not name N+C+O+CA",
                      "r.setdefault((chain,resn,resi),[]).append((x,y,z))", space={"r": lin_res})
    named_xyz, log["named"] = [], {}
    for spec in job["named"]:
        ch, ri = spec.split("/")
        sel = f"prot and chain '{ch}' and resi {ri} and not name N+C+O+CA"
        pts = coords(sel)
        if not pts:
            refuse(f"--named {spec}: no side-chain atoms in the protein object (check chain/resi, or Gly)")
        rn = []
        cmd.iterate(f"prot and chain '{ch}' and resi {ri} and name CA", "rn.append(resn)", space={"rn": rn})
        log["named"][spec] = f"{rn[0] if rn else '?'}{ri}/{ch}, {len(pts)} side-chain atoms"
        named_xyz += pts
    log["lining_atoms_4A"] = len(lin_xyz)

    def lining_report(v, cut):
        zl = depth(lin_xyz, v)
        gone, part = [], []
        for (ch, rn, ri), pts in sorted(lin_res.items()):
            z = depth(pts, v)
            if max(z) < cut:
                gone.append(f"{rn}{ri}/{ch}")
            elif min(z) < cut:
                part.append(f"{rn}{ri}/{ch}")
        nz = depth(named_xyz, v)
        return dict(lining_cut_pct=round(100.0 * sum(z < cut for z in zl) / max(len(zl), 1), 1),
                    sidechains_removed=gone, sidechains_cut_through=part,
                    named_atoms_removed=sum(z < cut for z in nz))

    for n, c in (("wall_c", job["wall_color"]), ("cut_c", job["cut_color"]), ("flag_c", (1, 0, 1)),
                 ("lig_c", job["lig_c"])):
        cmd.set_color(n, list(c))
    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.color("wall_c", "prot")                    # every atom, so no element colour can reach the surface
    for i, (sel, c) in enumerate(job["patches"]):
        k = cmd.count_atoms(f"prot and ({sel})")
        if not k:
            refuse(f"patch matches 0 atoms: {sel}")
        cmd.set_color(f"patch{i}", list(c))
        cmd.color(f"patch{i}", f"prot and ({sel})")
        log.setdefault("patches", {})[sel] = k
    cmd.color("lig_c", "lig and elem C")
    cmd.util.cnc("lig")
    heavy = {}
    cmd.iterate("lig", "h[index] = color", space={"h": heavy})

    surf = dict(SURFACE, **job["surface"])
    stick = dict(STICKS, **job["sticks"])
    stick.pop("ray_trace_mode", None)
    stick["depth_cue"] = 0                         # fog would sit in the layer's alpha
    for k in ("valence", "stick_radius"):
        cmd.set(k, stick[k])
    cmd.set("orthoscopic", 1 if job["ortho"] else 0)
    cmd.set("ray_opaque_background", 0)
    for k in ("surface_quality", "solvent_radius", "surface_mode", "surface_cavity_mode"):
        cmd.set(k, surf[k])

    def mode_surface():
        for k, v in surf.items():
            cmd.set(k, v)

    def mode_sticks():
        for k, v in stick.items():
            cmd.set(k, v)

    def ray(tag, w, h):
        cmd.deselect()
        cmd.ray(w, h)
        cmd.png(f"{job['tmp']}/{tag}.png", dpi=600)

    def planes(v, near, far):
        v = list(v)
        v[15], v[16] = near, far
        cmd.set_view(v)

    def layers(prefix, v, w, h, full):
        zl = depth(coords("lig"), v)
        zp = depth(coords("prot"), v)
        zc = depth([job_center], v)[0]
        cut, why = plane_rule(zc, depth(lin_xyz, v), depth(named_xyz, v), job["max_lining_cut"], job["offset"])
        back = max(max(zp), max(zl)) + 8
        info = dict(cut_depth=cut, offset_from_centroid=round(cut - zc, 2), plane_rule=why,
                    atoms_in_front_of_cut=sum(z < cut for z in zl), atoms=len(zl),
                    lig_depth_minus_cut=[round(min(zl) - cut, 2), round(max(zl) - cut, 2)],
                    far_plane_minus_cut=round(back - cut, 2), **lining_report(v, cut))
        mode_surface()
        cmd.hide("everything")
        cmd.show("surface", "prot")
        planes(v, cut, back)
        cmd.set("ray_interior_color", "cut_c")
        ray(prefix + "A", w, h)
        cmd.set("ray_interior_color", "flag_c")
        ray(prefix + "M", w, h)
        cmd.set("ray_interior_color", "cut_c")
        cmd.color("flag_c", "lig")
        cmd.show("sticks", "lig")
        ray(prefix + "J", w, h)
        cmd.hide("surface")
        planes(v, min(zl) - 5, cut)
        ray(prefix + "F", w, h)
        for idx, c in heavy.items():
            cmd.color(c, f"lig and index {idx}")
        mode_sticks()
        planes(v, min(zl) - 5, max(zl) + 5)
        cmd.set("ray_trace_mode", 0)
        ray(prefix + "S0", w, h)
        if full:
            cmd.set("ray_trace_mode", 1)
            ray(prefix + "S1", w, h)
            cmd.set("ray_trace_mode", 0)
        return info

    xyz = coords("lig")
    job_center = [sum(p[i] for p in xyz) / len(xyz) for i in range(3)]
    log["cut_passes_through"] = "plane rule" if job["offset"] is None else \
        "ligand centroid" + (f" {job['offset']:+.1f} A" if job["offset"] else "")
    # the way out of the pocket; camera looks into it unless a view is given
    near = coords(f"prot within {MOUTH_L + MOUTH_R} of lig")
    m_n, m_z = mouth_pick(job_center, near, fib_dirs(600))
    log["mouth"] = dict(direction=[round(c, 3) for c in m_z], atoms_in_cylinder=m_n,
                        cylinder=f"r {MOUTH_R} A, 0-{MOUTH_L} A from the ligand centroid")
    if job["mode"] == "scan":
        cmd.set("surface_quality", 0)
        surf["surface_quality"], surf["antialias"], surf["ambient_occlusion_mode"] = 0, 0, 0
        rows = []
        dirs = fib_dirs(job["scan"]) + [m_z]       # the last candidate is the mouth axis
        for i, z in enumerate(dirs):
            cmd.set_view(view_from_z(z, xyz, job_center))
            cmd.zoom("lig", job["buffer"])
            v = cmd.get_view()
            info = layers(f"s{i:03d}", v, 320, 240, False)
            rows.append(dict(i=i, mouth_axis=(i == len(dirs) - 1), view=list(v), **info))
        json.dump(dict(log=log, rows=rows), open(job["out"] + ".worker.json", "w"))
    else:
        if job["view"]:
            cmd.set_view(job["view"])
            if job["buffer"] is not None and job["reframe"]:
                cmd.zoom("lig", job["buffer"])
        else:
            cmd.set_view(view_from_z(m_z, xyz, job_center))
            cmd.zoom("lig", job["buffer"])
        v = cmd.get_view()
        info = layers("f", v, job["w"], job["h"], True)
        # session: the cut scene a person can keep tuning (the composite itself is the PNG)
        mode_surface()
        cmd.show("surface", "prot")
        cmd.show("sticks", "lig")
        planes(v, info["cut_depth"], info["cut_depth"] + info["far_plane_minus_cut"])
        cmd.save(job["out"] + ".pse")
        json.dump(dict(log=log, view=list(v), info=info, surface=surf, sticks=stick),
                  open(job["out"] + ".worker.json", "w"))
    cmd.quit()


def fragments(n, bonds):
    root = list(range(n))

    def find(i):
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i
    for a, b in bonds:
        root[find(a)] = find(b)
    return len({find(i) for i in range(n)})


def _proj(d, z):
    k = sum(a * b for a, b in zip(d, z))
    p = [a - k * b for a, b in zip(d, z)]
    n = math.sqrt(sum(a * a for a in p))
    if n < 1e-6:
        a = [1.0, 0, 0] if abs(z[0]) < 0.9 else [0, 1.0, 0]
        return _proj(a, z)
    return [a / n for a in p]


def _plen(ab, z):
    d = [ab[1][k] - ab[0][k] for k in range(3)]
    k = sum(a * b for a, b in zip(d, z))
    return sum(a * a for a in d) - k * k


def fib_dirs(n):
    """n roughly even unit vectors on the sphere."""
    out = []
    for i in range(n):
        t = math.acos(1 - 2 * (i + 0.5) / n)
        f = math.pi * (1 + 5 ** 0.5) * i
        out.append([math.sin(t) * math.cos(f), math.sin(t) * math.sin(f), math.cos(t)])
    return out


def mouth_pick(center, pts, dirs, radius=MOUTH_R, length=MOUTH_L):
    """Direction from the ligand centroid with the fewest protein atoms in a cylinder (radius, 0..length):
    the way out of the pocket. Returns (atom count, direction)."""
    best = None
    for u in dirs:
        n = 0
        for p in pts:
            d = [p[0] - center[0], p[1] - center[1], p[2] - center[2]]
            s = d[0] * u[0] + d[1] * u[1] + d[2] * u[2]
            if 0 < s < length and d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - s * s < radius * radius:
                n += 1
        if best is None or n < best[0]:
            best = (n, u)
    return best


def view_from_z(z, ligxyz, center):
    """PyMOL view looking down -z (z points to the camera), screen x = longest ligand extent."""
    a, b = max(((p, q) for p in ligxyz for q in ligxyz), key=lambda pq: _plen(pq, z))
    x = _proj([b[k] - a[k] for k in range(3)], z)
    y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]]
    return [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2], 0, 0, -100, *center, 50, 150, -20.0]


def plane_rule(z_center, z_lining, z_named, max_lining_pct, offset=None):
    """Depth of the cut plane (smaller depth = nearer the camera; atoms with depth < cut are not drawn).

    A plane through the ligand centroid (where 'hidden %' and 'on cut face %' cross) looks natural, but both of
    those measure ligand pixels only, so their crossing always lies on the ligand and the near half of the
    pocket goes with it (streptavidin-biotin example: 38.5 % of the lining). Rule:
    start at the centroid and move toward the camera until at most max_lining_pct % of the lining atoms and
    no side-chain atom of a named residue lie in front. A given offset overrides the rule."""
    if offset is not None:
        return z_center + offset, "fixed offset"
    zl = sorted(z_lining)
    k = int(max_lining_pct / 100.0 * len(zl))
    lim = zl[k] - 0.01 if k < len(zl) else float("inf")
    nam = min(z_named) - 0.01 if z_named else float("inf")
    cut = min(z_center, lim, nam)
    why = "ligand centroid" if cut == z_center else \
        ("named residues kept" if cut == nam else f"lining cut <= {max_lining_pct:g} %")
    return cut, why


# =================================================================== compositing (numpy + Pillow)
def dilate(m, r):
    import numpy as np
    for _ in range(r):                             # shifts, not np.roll: roll wraps across the frame
        n = m.copy()
        np.maximum(n[1:], m[:-1], out=n[1:])
        np.maximum(n[:-1], m[1:], out=n[:-1])
        np.maximum(n[:, 1:], m[:, :-1], out=n[:, 1:])
        np.maximum(n[:, :-1], m[:, 1:], out=n[:, :-1])
        m = n
    return m


def over_white(a):
    al = a[..., 3:4] / 255.0
    return a[..., :3] * al + 255.0 * (1 - al)


def masks(A, M, J, F, S0):
    """cut face, ligand visible, ligand total -- boolean arrays."""
    import numpy as np
    cut = (np.abs(A[..., :3] - M[..., :3]).max(2) > 24) & (A[..., 3] > 127)
    back = np.abs(over_white(J) - over_white(A)).max(2) > 24
    front = F[..., 3] > 64
    lig = S0[..., 3] > 127
    return cut, (back | front) & lig, lig


def flood(seed, allowed):
    import numpy as np
    cur = seed & allowed
    while True:
        nxt = dilate(cur.astype(np.uint8), 1).astype(bool) & allowed
        if (nxt == cur).all():
            return cur
        cur = nxt


def report(cut, vis, lig, A, px_per_A):
    """numbers that decide whether the view shows the pocket."""
    import numpy as np
    k = max(1, cut.shape[1] // 460)                # topology does not need full resolution
    cut, vis, lig, A, px_per_A = cut[::k, ::k], vis[::k, ::k], lig[::k, ::k], A[::k, ::k], px_per_A / k
    void = ~cut
    near = dilate(lig.astype(np.uint8), max(1, int(3 * px_per_A))).astype(bool) & void
    comp = flood(vis if vis.any() else lig, void)
    edge = np.zeros_like(void)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    return dict(ligand_px=int(lig.sum()),
                ligand_hidden_pct=round(100.0 * int((lig & ~vis).sum()) / max(int(lig.sum()), 1), 1),
                # the opposite failure: plane BEHIND the pocket, ligand floating on solid protein
                ligand_on_cut_face_pct=round(100.0 * int((vis & cut).sum()) / max(int(lig.sum()), 1), 1),
                see_through_pct=round(100.0 * int((near & (A[..., 3] < 64)).sum()) / max(int(near.sum()), 1), 1),
                mouth_in_plane=bool((comp & edge).any() or (comp & (A[..., 3] < 8) & ~near).sum() > 50),
                cut_face_pct=round(100.0 * float(cut.mean()), 1))


def compose(A, S0, S1, cut, vis, gain, dil, contour_px, contour_rgb=(64, 64, 64)):
    import numpy as np
    base = over_white(A)
    if contour_px:
        c = cut.astype(np.uint8)
        # erode with the frame treated as cut face, so the image border never grows a line
        pad = np.pad(c, contour_px, constant_values=1)
        er = 1 - dilate(1 - pad, contour_px)
        er = er[contour_px:-contour_px, contour_px:-contour_px]
        line = cut & (er == 0)
        base[line] = contour_rgb
    v = dilate(vis.astype(np.uint8), 1).astype(bool)
    a = np.where(v, S0[..., 3] / 255.0, 0.0)[..., None]
    flat = S0[..., :3] * a + base * (1 - a)
    lum = np.array([0.299, 0.587, 0.114])
    l0, l1 = over_white(S0) @ lum, over_white(S1) @ lum
    w = dilate(np.clip((l0 - l1) / np.maximum(l0, 1.0), 0, 1), dil)
    w = np.clip(w * gain, 0, 1) * dilate(vis.astype(np.uint8), dil + 2)
    out = flat * (1 - w[..., None])
    assert np.abs(out - flat).max(axis=2)[w == 0].max(initial=0) == 0, "a pixel outside the outline changed"
    return np.clip(out + 0.5, 0, 255).astype(np.uint8)


def lab(rgb):
    c = [(x / 255 / 12.92) if x / 255 <= 0.04045 else ((x / 255 + 0.055) / 1.055) ** 2.4 for x in rgb]
    X = (0.4124 * c[0] + 0.3576 * c[1] + 0.1805 * c[2]) / 0.95047
    Y = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
    Z = (0.0193 * c[0] + 0.1192 * c[1] + 0.9505 * c[2]) / 1.08883
    f = [t ** (1 / 3) if t > 0.008856 else 7.787 * t + 16 / 116 for t in (X, Y, Z)]
    return (116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2]))


def style_from(path):
    """Read cmd.set constants (before the first ray) and LIG_C / OUTLINE_* from an existing figure script."""
    import ast
    tree = ast.parse(open(path, encoding="utf-8").read())
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
             and getattr(n.func.value, "id", "") == "cmd"]
    rays = [n.lineno for n in calls if n.func.attr == "ray"]
    first = min(rays) if rays else 10 ** 9
    got = {}
    for n in sorted(calls, key=lambda n: n.lineno):
        if n.func.attr == "set" and n.lineno < first and len(n.args) == 2 and \
                all(isinstance(a, ast.Constant) for a in n.args):
            got[n.args[0].value] = n.args[1].value
    sticks = {k: got[k] for k in STICKS if k in got}
    lost = sorted(set(STICKS) - set(sticks))
    if lost:
        sys.exit(f"--style-from: {path} does not set {lost}; refusing to fill the gaps silently")
    const = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") in ("LIG_C", "OUTLINE_DILATE", "OUTLINE_GAIN"):
            const[n.targets[0].id] = ast.literal_eval(n.value)
    return sticks, const


CUT_FOR_PALE, CUT_FOR_REST = "#999999", "#f2f2f2"
WALL_SHIFT_L = 7.3      # empirical: a rendered wall comes out about this many L* darker than its set colour


def auto_cut(wall):
    """Cut-face colour with the larger lightness gap to the wall AS RENDERED; hue does not survive CVD."""
    lw = lab([255 * c for c in wall])[0] - WALL_SHIFT_L
    gap = lambda h: abs(lab([255 * c for c in rgb(h)])[0] - lw)
    return max((CUT_FOR_PALE, CUT_FOR_REST), key=gap)


def rgb(s):
    v = [float(x) for x in s.split(",")] if "," in s else [int(s.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    if len(v) != 3 or max(v) > 1:
        sys.exit(f"colour must be r,g,b in 0-1 or #rrggbb: {s}")
    return v


def main():
    import argparse
    import shutil
    import subprocess
    import tempfile
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("structure", nargs="?")
    p.add_argument("--ligand")
    p.add_argument("--protein", default="polymer")
    p.add_argument("--out")
    p.add_argument("--wall-color", default="#c8c8c8", help="r,g,b (0-1) or #rrggbb")
    p.add_argument("--cut-color", default="auto",
                   help="cut face. auto = by wall lightness: pale wall #999999, "
                        "otherwise #f2f2f2; or r,g,b / #rrggbb")
    p.add_argument("--patch", action="append", default=[], help='"selection:#rrggbb" painted on the wall')
    p.add_argument("--style-from", help="an existing figure script; its stick settings are read, not copied")
    p.add_argument("--view", help="JSON list of 18 floats, or a previous OUT.json")
    p.add_argument("--keep-frame", action="store_true", help="with --view: do not re-zoom on the ligand")
    p.add_argument("--scan", type=int, default=0, help="try N directions, keep the best; writes OUT.scan.png")
    p.add_argument("--offset", type=float, default=None,
                   help="cut plane from ligand centroid, A (+ = away from camera). Default: the plane rule "
                        "(move toward the camera until <= --max-lining-cut %% of the lining and no --named atom is cut)")
    p.add_argument("--max-lining-cut", type=float, default=10.0,
                   help="%% of protein atoms within 4 A of the ligand that may lie in front of the plane (rule + gate)")
    p.add_argument("--named", default="", help='residues the figure is about, "A/79+A/108": their side chains are never cut')
    p.add_argument("--allow-named-cut", action="store_true", help="with a fixed --offset: accept a cut named residue")
    p.add_argument("--buffer", type=float, default=12.0)
    p.add_argument("--size", default="1854x1286")
    p.add_argument("--probe", type=float, default=1.4, help="solvent_radius; anything but 1.4 changes the shape")
    p.add_argument("--quality", type=int, default=2)
    p.add_argument("--ao-scale", type=float, default=10.0, help="0 = off; 25 turns the pocket wall black")
    p.add_argument("--contour", type=int, default=3, help="cut-face contour width in px, 0 = none")
    p.add_argument("--ortho", action="store_true")
    p.add_argument("--het-sticks")
    p.add_argument("--het-wall")
    p.add_argument("--ignore-het")
    p.add_argument("--multi-ligand", action="store_true")
    p.add_argument("--allow-missing-chain", action="store_true")
    p.add_argument("--allow-fragmented", action="store_true")
    # 10 %: at 20 % hidden a whole functional group of a cofactor can disappear behind the wall and still pass
    p.add_argument("--max-hidden", type=float, default=10.0, help="refuse above this %% of ligand pixels hidden")
    p.add_argument("--max-on-face", type=float, default=25.0, help="refuse above this %% of ligand pixels drawn on the cut face")
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        return selftest()
    if not (a.structure and a.ligand and a.out):
        p.error("STRUCTURE, --ligand and --out are required")
    import numpy as np
    from PIL import Image
    sticks, const = style_from(a.style_from) if a.style_from else ({}, {})
    wall = rgb(a.wall_color)
    cutc = rgb(auto_cut(wall) if a.cut_color == "auto" else a.cut_color)
    w, h = (int(x) for x in a.size.split("x"))
    view = None
    if a.view:
        d = json.load(open(a.view))
        view = d["view"] if isinstance(d, dict) else d
        assert len(view) == 18, "--view needs 18 floats"
    mac = "/Applications/PyMOL.app/Contents/MacOS/PyMOL"
    pym = os.environ.get("PYMOL_BIN") or shutil.which("pymol") or (mac if os.path.exists(mac) else None)
    if not pym:
        sys.exit("PyMOL not found: put `pymol` on PATH or set PYMOL_BIN to the PyMOL executable")
    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="pocket-cutaway-")
    ao = dict(ambient_occlusion_mode=1, ambient_occlusion_scale=a.ao_scale) if a.ao_scale else \
        dict(ambient_occlusion_mode=0)
    job = dict(structure=os.path.abspath(a.structure), ligand=a.ligand, protein=a.protein, out=out, tmp=tmp,
               wall_color=wall, cut_color=cutc, lig_c=const.get("LIG_C", LIG_C), sticks=sticks,
               surface=dict(surface_quality=a.quality, solvent_radius=a.probe, **ao), view=view,
               reframe=not a.keep_frame, offset=a.offset, max_lining_cut=a.max_lining_cut,
               named=[x for x in a.named.split("+") if x], buffer=a.buffer, w=w, h=h, ortho=a.ortho, scan=a.scan,
               patches=[(s.rsplit(":", 1)[0], rgb(s.rsplit(":", 1)[1])) for s in a.patch],
               het_sticks=a.het_sticks, het_wall=a.het_wall, ignore_het=a.ignore_het,
               multi_ligand=a.multi_ligand, allow_missing_chain=a.allow_missing_chain,
               allow_fragmented=a.allow_fragmented)

    def run(mode):
        job["mode"] = mode
        jp = os.path.join(tmp, f"{mode}.json")
        json.dump(job, open(jp, "w"))
        wj = out + ".worker.json"
        if os.path.exists(wj):
            os.remove(wj)
        r = subprocess.run([pym, "-cq", os.path.abspath(__file__)], env=dict(os.environ, POCKET_JOB=jp),
                           capture_output=True, text=True)
        if not os.path.exists(wj):
            sys.exit(f"PyMOL produced nothing:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
        d = json.load(open(wj))
        os.remove(wj)
        if "refused" in d:
            print("REFUSED:", d["refused"])
            sys.exit(2)
        return d

    def load(tag):
        return np.asarray(Image.open(f"{tmp}/{tag}.png").convert("RGBA")).astype(float)

    def ppa(width_px):
        # zoom fits the ligand sphere + buffer into the short side; good enough for a 3 A neighbourhood
        return width_px / 40.0

    scan_rows = None
    if a.scan:
        d = run("scan")
        rows = d["rows"]
        for r in rows:
            L = {t: load(f"s{r['i']:03d}{t}") for t in ("A", "M", "J", "F", "S0")}
            cut, vis, lig = masks(*(L[t] for t in ("A", "M", "J", "F", "S0")))
            r.update(report(cut, vis, lig, L["A"], ppa(320)))
        big = max(r["ligand_px"] for r in rows)
        for r in rows:
            # the lining the plane keeps is part of the score, not only the ligand
            r["score"] = round(float(r["ligand_px"]) / big * (1 - r["ligand_hidden_pct"] / 100)
                               * (1 - r["ligand_on_cut_face_pct"] / 100)
                               * (1 - r["see_through_pct"] / 100) * (1 - r["lining_cut_pct"] / 100)
                               + 0.25 * r["mouth_in_plane"], 3)
        rows.sort(key=lambda r: -r["score"])
        job["view"] = rows[0]["view"]
        job["reframe"] = True
        scan_rows = [{k: r[k] for k in ("i", "score", "mouth_axis", "ligand_hidden_pct", "ligand_on_cut_face_pct",
                                        "see_through_pct", "lining_cut_pct", "offset_from_centroid", "mouth_in_plane",
                                        "view")} for r in rows[:8]]
        sheet = Image.new("RGB", (4 * 320, 2 * 240), "white")
        for k, r in enumerate(rows[:8]):
            A, S0 = load(f"s{r['i']:03d}A"), load(f"s{r['i']:03d}S0")
            L = {t: load(f"s{r['i']:03d}{t}") for t in ("M", "J", "F")}
            cut, vis, lig = masks(A, L["M"], L["J"], L["F"], S0)
            im = compose(A, S0, S0, cut, vis, 1, 0, 1)
            sheet.paste(Image.fromarray(im), ((k % 4) * 320, (k // 4) * 240))
        sheet.save(out + ".scan.png")
        print("scan: best", {k: rows[0][k] for k in ("i", "score", "mouth_axis", "ligand_hidden_pct",
                                                     "ligand_on_cut_face_pct", "see_through_pct", "lining_cut_pct",
                                                     "offset_from_centroid", "mouth_in_plane")})
    d = run("final")
    L = {t: load("f" + t) for t in ("A", "M", "J", "F", "S0", "S1")}
    cut, vis, lig = masks(L["A"], L["M"], L["J"], L["F"], L["S0"])
    assert cut.any(), "cut face is empty: the plane misses the protein (or two_sided_lighting is on)"
    rep = report(cut, vis, lig, L["A"], ppa(w))
    dil = max(1, round(const.get("OUTLINE_DILATE", OUT_DILATE) * w / DESIGN_W))
    im = compose(L["A"], L["S0"], L["S1"], cut, vis, const.get("OUTLINE_GAIN", OUT_GAIN), dil, a.contour)
    assert im.min() < 255, "blank render"
    Image.fromarray(im).save(out + ".png", dpi=(600, 600))
    wallm = ~cut & (L["A"][..., 3] > 250) & ~dilate(lig.astype(np.uint8), 2).astype(bool)
    lum = L["A"][..., :3] @ np.array([0.299, 0.587, 0.114])
    med = lambda m: [float(x) for x in np.median(L["A"][m][:, :3], axis=0)] if m.any() else [255.0] * 3
    cw, cc = med(wallm), med(cut)
    meas = dict(wall_rgb=cw, cut_rgb=cc,
                dL_wall_cut=round(lab(cw)[0] - lab(cc)[0], 1),
                dE76_wall_cut=round(math.dist(lab(cw), lab(cc)), 1),
                dE76_wall_white=round(math.dist(lab(cw), lab([255] * 3)), 1),
                dE76_cut_white=round(math.dist(lab(cc), lab([255] * 3)), 1),
                wall_luminance_p5_p95=[round(float(np.percentile(lum[wallm], q)), 0) for q in (5, 95)] if wallm.any() else None,
                wall_black_pct=round(100.0 * float((lum[wallm] < 40).mean()), 1) if wallm.any() else None,
                wall_saturated_pct=round(100.0 * float((L["A"][wallm][:, :3].max(1) >= 254).mean()), 1) if wallm.any() else None)
    dev = ["depth_cue 0 in both layers (fog is measured from the near plane, which the cut moves)",
           "surface layer uses its own lighting block; the stick settings saturate a surface"]
    if a.probe != 1.4:
        dev.append(f"solvent_radius {a.probe} (not 1.4): the surface is a different object; say so in the caption")
    side = dict(tool="pocket_cutaway.py", het_decisions=dict(sticks=a.het_sticks, wall=a.het_wall, ignored=a.ignore_het), structure=os.path.basename(a.structure), ligand=a.ligand, protein=a.protein,
                view=d["view"], cut_color=dict(asked=a.cut_color, used=[round(255 * c) for c in cutc]),
                cut=dict(passes_through=d["log"]["cut_passes_through"], **d["info"]),
                composite=rep, measured=meas, checks=d["log"], surface_settings=d["surface"],
                stick_settings=d["sticks"], style_from=a.style_from, deviations=dev, scan=scan_rows,
                caption_must_say=["protein in front of the cut plane removed; ligand drawn whole",
                                  f"{d['info']['lining_cut_pct']} % of the pocket lining (protein atoms within "
                                  f"{LINING_A:g} A of the ligand) lies in front of the plane and is not drawn"
                                  + (f"; side chains not drawn: {', '.join(d['info']['sidechains_removed'])}"
                                     if d['info']['sidechains_removed'] else ""),
                                  f"molecular surface, probe {a.probe} A",
                                  f"ligand pixels hidden behind protein: {rep['ligand_hidden_pct']} %; "
                                  f"drawn over the cut face: {rep['ligand_on_cut_face_pct']} %"]
                + [f"unmodelled near the pocket: {g}" for g in d["log"]["unmodelled_gaps_within_15A"]])
    json.dump(side, open(out + ".json", "w"), indent=1, ensure_ascii=False)
    shutil.rmtree(tmp, ignore_errors=True)
    print(json.dumps(dict(composite=rep, measured=meas, cut=side["cut"], mouth=d["log"]["mouth"],
                          lining=d["log"]["lining_atoms_by_chain"],
                          gaps=d["log"]["unmodelled_gaps_within_15A"],
                          truncated=d["log"]["truncated_residues_within_8A"]), ensure_ascii=False))
    print("wrote", out + ".png / .json / .pse")
    if abs(meas["dL_wall_cut"]) < 15:              # hue does not survive red-green deficiency, luminance does
        print(f"NOTE: wall and cut face differ by only {meas['dL_wall_cut']} L*; the contour is carrying the "
              f"distinction. --cut-color auto would give {auto_cut(wall)}")
    inf = d["info"]
    if inf["named_atoms_removed"] and not a.allow_named_cut:
        print(f"REFUSED: {inf['named_atoms_removed']} side-chain atom(s) of the --named residues lie in front of "
              "the plane and are not drawn; drop the fixed --offset, or --allow-named-cut on purpose")
        return 2
    if inf["lining_cut_pct"] > a.max_lining_cut:
        print(f"REFUSED: {inf['lining_cut_pct']} % of the pocket lining is cut away (> {a.max_lining_cut}); "
              f"side chains not drawn: {inf['sidechains_removed']}. Drop the fixed --offset, or raise "
              "--max-lining-cut on purpose")
        return 2
    if rep["ligand_hidden_pct"] > a.max_hidden:
        print(f"REFUSED: {rep['ligand_hidden_pct']} % of the ligand is hidden (> {a.max_hidden}) with "
              f"{inf['lining_cut_pct']} % of the lining cut; the pocket mouth is narrower than the ligand from this "
              "side. Use --scan (it scores the lining too), raise --max-lining-cut, or --max-hidden on purpose")
        return 2
    if rep["ligand_on_cut_face_pct"] > a.max_on_face:
        print(f"REFUSED: {rep['ligand_on_cut_face_pct']} % of the ligand lies on the cut face (> {a.max_on_face}): "
              "the plane is behind the pocket and the ligand would float on solid protein; lower --offset, "
              "--scan, or raise --max-on-face on purpose")
        return 2
    return 0


def selftest():
    """Compositing logic on synthetic layers; no PyMOL, no network."""
    import numpy as np
    H, W = 60, 80
    Z = lambda: np.zeros((H, W, 4))
    A = Z()
    A[5:55, 5:75] = (200, 200, 200, 255)           # cut face ...
    A[20:40, 25:80] = (150, 220, 225, 255)         # ... with a void (wall behind) running to the right edge
    M = A.copy()
    M[5:55, 5:75, :3] = (255, 0, 255)
    M[20:40, 25:80] = A[20:40, 25:80]
    S0 = Z()
    S0[28:32, 15:60] = (230, 159, 0, 255)          # ligand: x 15-25 is under the cut face
    J = A.copy()
    J[28:32, 40:60] = (255, 0, 255, 255)           # visible part behind the plane
    F = Z()
    F[28:32, 30:40] = (255, 0, 255, 255)           # part in front of the plane
    cut, vis, lig = masks(A, M, J, F, S0)
    assert not cut[30, 50] and cut[10, 10]
    assert vis[30, 35] and vis[30, 50] and not vis[30, 18] and lig[30, 18]
    r = report(cut, vis, lig, A, 1)
    assert abs(r["ligand_hidden_pct"] - 100 * 15 / 45) < 0.2, r
    assert r["mouth_in_plane"], r
    assert r["ligand_on_cut_face_pct"] == 0, r
    G = F.copy(); G[28:32, 15:25] = (255, 0, 255, 255)       # plane behind: ligand end in front, over solid
    _, v3, l3 = masks(A, M, J, G, S0)
    q = report(cut, v3, l3, A, 1)
    assert q["ligand_hidden_pct"] < r["ligand_hidden_pct"] and q["ligand_on_cut_face_pct"] > 20, q
    B = A.copy(); B[20:40, 70:80] = (200, 200, 200, 255); Mb = M.copy(); Mb[20:40, 70:80] = (255, 0, 255, 255)
    c2, v2, l2 = masks(B, Mb, J, F, S0)
    c2[:, 70:] = True
    assert not report(c2, vis, lig, B, 1)["mouth_in_plane"], "closed pocket reported as open"
    S1 = S0.copy(); S1[28, 15:60, :3] = 0
    im = compose(A, S0, S1, cut, vis, 1.0, 1, 2)
    assert tuple(im[30, 18]) == (200, 200, 200), "hidden ligand was painted over the protein"
    assert tuple(im[30, 50]) == (230, 159, 0), "visible ligand lost"
    assert tuple(im[21, 24]) == (64, 64, 64) or tuple(im[19, 50]) == (64, 64, 64), "no contour at the void edge"
    assert tuple(im[0, 0]) == (255, 255, 255)
    assert auto_cut([0.8, 1, 1]) == "#999999" and auto_cut([0.55, 0.7, 0.65]) == "#f2f2f2"
    assert auto_cut([0.05, 0.05, 0.05]) == "#f2f2f2" and auto_cut([1, 1, 1]) == "#999999"
    assert fragments(4, [(0, 1), (1, 2), (2, 3)]) == 1 and fragments(4, [(0, 1), (2, 3)]) == 2
    # mouth: a shell of atoms around the origin with the +x cap missing -> the mouth points to +x
    shell = [[8 * u[0], 8 * u[1], 8 * u[2]] for u in fib_dirs(400) if u[0] < 0.6]
    n_m, z_m = mouth_pick([0, 0, 0], shell, fib_dirs(300))
    assert z_m[0] > 0.85 and n_m == 0, (n_m, z_m)
    v = view_from_z(z_m, [[-3, 0, 0], [3, 0.5, 0], [0, 1, 0]], [0, 0, 0])
    assert abs(v[2] - z_m[0]) < 1e-9 and len(v) == 18
    # plane rule: lining symmetric around the centroid (depth 0); a cut at the centroid takes half of it
    lin = [k / 10.0 - 5 for k in range(101)]                 # depths -5 .. +5
    old = sum(z < 0.0 for z in lin) / len(lin)
    cut, why = plane_rule(0.0, lin, [], 10.0)
    new = sum(z < cut for z in lin) / len(lin)
    assert old > 0.45 and new <= 0.10 and cut < 0 and why.startswith("lining"), (old, new, cut, why)
    cut2, why2 = plane_rule(0.0, lin, [-4.5, 1.0], 10.0)    # a named residue nearer than the 10 % point wins
    assert cut2 < -4.5 and why2 == "named residues kept" and not any(z < cut2 for z in [-4.5, 1.0])
    assert plane_rule(0.0, [1.0, 2.0], [], 10.0) == (0.0, "ligand centroid")   # nothing in front: stay
    assert plane_rule(2.0, lin, [], 10.0, offset=-1.5) == (0.5, "fixed offset")
    e = np.zeros((9, 9), np.uint8); e[0, 4] = 1
    assert dilate(e, 2)[-1].sum() == 0, "dilate wraps across the frame"
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
        f.write("LIG_C=[1,0,0]\ncmd.set('valence', 0)\ncmd.ray(1,1)\n")
    try:
        style_from(f.name)
        raise AssertionError("style_from accepted an incomplete generator")
    except SystemExit:
        pass
    finally:
        os.unlink(f.name)
    print("selftest OK")
    return 0


if os.environ.get("POCKET_JOB"):                   # inside `pymol -cq`; __file__ is not ours there
    worker(json.load(open(os.environ["POCKET_JOB"])))
elif __name__ == "__main__":
    sys.exit(main())
