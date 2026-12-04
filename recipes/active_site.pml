# active_site.pml — reusable enzyme active-site figures with a metal cofactor and a co-substrate; adapt freely.
# Substitute the {PLACEHOLDERS}. Produces TWO complementary figures: A = substrate↔protein binding mode,
# B = pocket surface cradling the substrate. Conventions:
#   * interaction network = SUBSTRATE ↔ PROTEIN (not cofactor↔protein)
#   * metal cofactor = ANCHOR: sphere + coordination dashes only, NOT in the interaction network
#   * co-substrate = show chelating the metal, keep OUT of the network by default
#   * NO hydrogens in a binding-mode figure
#   * confirm ligand identity first: an analogue and the real co-substrate carry different residue names
# Placeholders: {PDB} file; {SUB}=substrate resn; {COF}=co-substrate resn; {METAL}=metal resn;
#               {POCKET_RESI}=pocket residues, e.g. 12+45+88; {METAL_RESI}=metal-ligating residues.

# ============================ FIGURE A — binding mode + interactions ============================
reinitialize
bg_color white
load {PDB}, m
remove hydrogens                      # never show H in a binding-mode figure
set_color res_ochre,    [0.80, 0.706, 0.235]
set_color sub_orange,   [0.80, 0.424, 0.047]
set_color cof_green,    [0.243, 0.588, 0.243]
set_color metal_orange, [0.902, 0.502, 0.102]
hide everything
set valence, 0
set cartoon_side_chain_helper, 1
show cartoon, m and polymer
color grey80, m and polymer
set cartoon_transparency, 0.55
select sub,    m and resn {SUB}
select cof,    m and resn {COF}
select metal,  m and resn {METAL}
select pocket, m and resi {POCKET_RESI}          # residues that CONTACT the substrate
show sticks, pocket and sidechain
show sticks, sub
show sticks, cof
color grey60,      pocket and elem C
color sub_orange,  sub and elem C
color cof_green,   cof and elem C
color res_ochre,   (m and resi {METAL_RESI}) and elem C
color red,  (pocket sub cof) and elem O
color blue, (pocket sub cof) and elem N
show spheres, metal
color metal_orange, metal
set sphere_scale, 0.4, metal
# metal ANCHOR: coordination dashes only (not part of the interaction network)
distance coord, metal, (not resn {METAL}) within 2.6 of metal
color grey30, coord
# interaction NETWORK: substrate ↔ protein polar contacts (cofactor deliberately excluded)
distance netw, (sub), (polymer and (elem N+O)), 3.4, mode=2
color marine, netw
hide labels
set dash_gap, 0.3
set dash_radius, 0.05
set stick_radius, 0.18, (pocket sub cof)
set ray_shadows, 0
set ambient, 0.55
set specular, 0.2
set fog_start, 0.55
set antialias, 2
set ray_opaque_background, 1
orient (metal or sub or cof or pocket)
zoom (metal or sub or cof or pocket), 1.4
ray 2000, 1500
png fig_A_binding_mode.png, dpi=300

# ================================ FIGURE B — pocket surface ================================
reinitialize
bg_color white
load {PDB}, m
remove hydrogens
set_color sub_orange,   [0.80, 0.424, 0.047]
set_color metal_orange, [0.902, 0.502, 0.102]
set_color cof_green,    [0.243, 0.588, 0.243]
hide everything
set valence, 0
show surface, m and polymer
set surface_quality, 1
color grey85, m and polymer
select wall, byres (polymer within 5 of resn {SUB})
color wheat, wall
set transparency, 0.30
show sticks, resn {SUB}
color sub_orange, (resn {SUB}) and elem C
color red,  (resn {SUB}) and elem O
color blue, (resn {SUB}) and elem N
set stick_radius, 0.28, resn {SUB}
show spheres, resn {SUB}
set sphere_scale, 0.32, resn {SUB}
set sphere_transparency, 0.30, resn {SUB}
show sticks, resn {COF}
color cof_green, (resn {COF}) and elem C
show spheres, resn {METAL}
color metal_orange, resn {METAL}
set sphere_scale, 0.4, resn {METAL}
# two_sided_lighting 1 disables ray_interior_color (measured: 47 % of the pixels change); 0 keeps the
# ray_interior_color below as a flat cut face. For a real cross-section do not clip by hand:
# scripts/pocket_cutaway.py (see README.md).
set two_sided_lighting, 0
set ray_interior_color, grey60
set ray_shadows, 0
set ambient, 0.5
set antialias, 2
set ray_opaque_background, 1
orient resn {SUB}
zoom resn {SUB}, 7
ray 2000, 1500
png fig_B_pocket.png, dpi=300
