# Reproducible PyMOL script (.pml) for taud_1os7
# Motif: metal_center_motif | Mode: active_site | Preset: house_active_site_3ray
reinitialize
bg_color white
load 1os7.cif, prot
remove solvent
hide everything, all

set_color atk_c, [0.0500, 0.5500, 0.2500]
set_color cartoon_main, [0.7600, 0.8500, 0.8800]
set_color hb_c, [0.3000, 0.3000, 0.3000]
set_color lig_blue, [0.3500, 0.5400, 0.7800]
set_color lig_gold, [0.9020, 0.6240, 0.0000]
set_color lig_green, [0.1800, 0.6200, 0.3600]
set_color lig_heme, [0.4200, 0.4600, 0.5200]
set_color mark_c, [0.0000, 0.7020, 0.7020]
set_color metal_c, [0.6120, 0.4240, 0.3290]
set_color res_c, [0.6100, 0.6110, 0.6100]
set_color res_partner_c, [0.5200, 0.6300, 0.7600]
set_color salt_c, [0.7500, 0.3500, 0.1500]

set orthoscopic, 1
set field_of_view, 20.0
set ray_trace_mode, 1
set ray_trace_gain, 0.12
set ray_shadows, 0
set depth_cue, 0
set specular, 0.05
set valence, 0
set cartoon_side_chain_helper, 1
set cartoon_transparency, 0.65
set stick_radius, 0.24
set dash_gap, 0.25
set dash_length, 0.15
set dash_radius, 0.075
set ray_opaque_background, 1

show cartoon, prot and polymer and chain A
color cartoon_main, prot and polymer
select lig_A_TAU_401, prot and chain A and resn TAU and resi 401
show sticks, lig_A_TAU_401
color lig_gold, lig_A_TAU_401
util.cnc lig_A_TAU_401
set stick_radius, 0.26, lig_A_TAU_401
select lig_A_AKG_501, prot and chain A and resn AKG and resi 501
show sticks, lig_A_AKG_501
color lig_green, lig_A_AKG_501
util.cnc lig_A_AKG_501
set stick_radius, 0.26, lig_A_AKG_501
select met_A_FE2_302, prot and chain A and resn FE2 and resi 302
show spheres, met_A_FE2_302
color metal_c, met_A_FE2_302
set sphere_scale, 0.45, met_A_FE2_302
show spheres, prot and chain A and resn HOH and resi 546
color red, prot and chain A and resn HOH and resi 546
set sphere_scale, 0.22, prot and chain A and resn HOH and resi 546
select res_A_ASP_101, prot and chain A and resi 101 and name CA+CB+CG+OD1+OD2
show sticks, res_A_ASP_101
color res_c, res_A_ASP_101
util.cnc res_A_ASP_101
select res_A_HIS_255, prot and chain A and resi 255 and name CA+CB+CG+ND1+CD2+CE1+NE2
show sticks, res_A_HIS_255
color res_c, res_A_HIS_255
util.cnc res_A_HIS_255
select res_A_HIS_99, prot and chain A and resi 99 and name CA+CB+CG+ND1+CD2+CE1+NE2
show sticks, res_A_HIS_99
color res_c, res_A_HIS_99
util.cnc res_A_HIS_99
select res_A_HIS_70, prot and chain A and resi 70 and name CA+CB+CG+ND1+CD2+CE1+NE2
show sticks, res_A_HIS_70
color res_c, res_A_HIS_70
util.cnc res_A_HIS_70
select res_A_ARG_270, prot and chain A and resi 270 and name CA+CB+CG+CD+NE+CZ+NH1+NH2
show sticks, res_A_ARG_270
color res_c, res_A_ARG_270
util.cnc res_A_ARG_270
select res_A_ARG_266, prot and chain A and resi 266 and name CA+CB+CG+CD+NE+CZ+NH1+NH2
show sticks, res_A_ARG_266
color res_c, res_A_ARG_266
util.cnc res_A_ARG_266
select res_A_THR_126, prot and chain A and resi 126 and name CA+CB+OG1+CG2
show sticks, res_A_THR_126
color res_c, res_A_THR_126
util.cnc res_A_THR_126
select res_A_ASN_95, prot and chain A and resi 95 and name CA+CB+CG+OD1+ND2
show sticks, res_A_ASN_95
color res_c, res_A_ASN_95
util.cnc res_A_ASN_95
select res_A_VAL_102, prot and chain A and resi 102 and name N+CA+C+O+CB+CG1+CG2
show sticks, res_A_VAL_102
color res_c, res_A_VAL_102
util.cnc res_A_VAL_102
select res_A_MET_268, prot and chain A and resi 268 and name CA+CB+CG+SD+CE
show sticks, res_A_MET_268
color res_c, res_A_MET_268
util.cnc res_A_MET_268
distance met_1, (prot and chain A and resi 101 and name OD1), (prot and chain A and resi 302 and name FE)
hide labels, met_1
set dash_color, metal_c, met_1
distance hb_2, (prot and chain A and resi 101 and name OD1), (prot and chain A and resi 501 and name O1)
hide labels, hb_2
set dash_color, hb_c, hb_2
distance met_3, (prot and chain A and resi 255 and name NE2), (prot and chain A and resi 302 and name FE)
hide labels, met_3
set dash_color, metal_c, met_3
distance met_4, (prot and chain A and resi 99 and name NE2), (prot and chain A and resi 302 and name FE)
hide labels, met_4
set dash_color, metal_c, met_4
distance hb_5, (prot and chain A and resi 70 and name NE2), (prot and chain A and resi 401 and name O3)
hide labels, hb_5
set dash_color, hb_c, hb_5
distance hb_6, (prot and chain A and resi 70 and name NE2), (prot and chain A and resi 401 and name O1)
hide labels, hb_6
set dash_color, hb_c, hb_6
distance hb_7, (prot and chain A and resi 270 and name NH1), (prot and chain A and resi 401 and name O1)
hide labels, hb_7
set dash_color, hb_c, hb_7
distance hb_8, (prot and chain A and resi 270 and name NH1), (prot and chain A and resi 501 and name O1)
hide labels, hb_8
set dash_color, hb_c, hb_8
distance hb_9, (prot and chain A and resi 266 and name NH2), (prot and chain A and resi 501 and name O4)
hide labels, hb_9
set dash_color, hb_c, hb_9
distance hb_10, (prot and chain A and resi 266 and name NH1), (prot and chain A and resi 501 and name O3)
hide labels, hb_10
set dash_color, hb_c, hb_10
distance hb_11, (prot and chain A and resi 126 and name OG1), (prot and chain A and resi 501 and name O4)
hide labels, hb_11
set dash_color, hb_c, hb_11
distance hb_12, (prot and chain A and resi 95 and name OD1), (prot and chain A and resi 501 and name O5)
hide labels, hb_12
set dash_color, hb_c, hb_12
distance hb_13, (prot and chain A and resi 102 and name N), (prot and chain A and resi 401 and name O2)
hide labels, hb_13
set dash_color, hb_c, hb_13
distance watA_14, (prot and chain A and resi 546 and name O), (prot and chain A and resi 501 and name O3)
hide labels, watA_14
set dash_color, hb_c, watA_14
distance watB_15, (prot and chain A and resi 546 and name O), (prot and chain A and resi 266 and name NH1)
hide labels, watB_15
set dash_color, hb_c, watB_15

set_view ( \
  0.639656, \
  0.638707, \
  -0.427660, \
  -0.755675, \
  0.420698, \
  -0.501964, \
  -0.140692, \
  0.644257, \
  0.751757, \
  0.000000, \
  0.000000, \
  -62.645699, \
  30.591801, \
  79.143997, \
  26.110701, \
  54.465199, \
  82.226097, \
  20.000000 \
)

# ray 1500, 1125
# png taud_1os7.png, dpi=600
