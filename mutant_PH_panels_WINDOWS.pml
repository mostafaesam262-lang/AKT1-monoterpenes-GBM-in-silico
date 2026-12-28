reinitialize
bg_color white
set ray_opaque_background, on
set antialias, 1
set cartoon_fancy_helices, 0
set cartoon_transparency, 0.35
set stick_quality, 24
set label_color, black
set label_outline_color, white
set label_size, 18
set depth_cue, 0

# ============ PANEL K: E17K mutant PH (2UZR) + docked 4IP reference ============
delete all
load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/2UZR_clean.pdb, rec
hide everything, rec
show cartoon, rec
color marine, rec

load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/2UZR_4IP_out_m1.mol2, ip4
hide everything, ip4
show sticks, ip4
set stick_radius, 0.25, ip4
color magenta, (ip4 and elem C)
color red, (ip4 and elem O)
color orange, (ip4 and elem P)

select pocket, byres (rec within 4.0 of ip4)
show sticks, (pocket and not name N+C+O)
set stick_radius, 0.16, pocket
color green, (pocket and elem C)
color blue, (pocket and elem N)
color red, (pocket and elem O)

# Highlight mutated residue LYS17 (E17K)
select mut17, (resi 17 and name CA+C+N+O+CB+CG+CD+CE+NZ)
show sticks, mut17
color orange, (mut17 and elem C)
color blue, (mut17 and elem N)
label (mut17 and name CA), "%s%s" % (resn, resi)

label (pocket and name CA and not mut17), "%s%s" % (resn, resi)
orient ip4
zoom ip4, 5.0
clip slab, 12
draw 2400, 1800
png C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/figures/pymol_campaignB_v2/Fig4_K_E17K_PH_4IP_reference.png, ray=0
save C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/figures/pymol_campaignB_v2/Fig4_K_E17K_PH_4IP_reference.pse

# ============ PANEL L: WT (1UNQ) vs E17K (2UZR) superposition + 4IP overlay + residue 17 ============
delete all
load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/1UNQ_clean.pdb, wtph
load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/2UZR_clean.pdb, e17kph
align e17kph and name CA, wtph and name CA

hide everything, wtph or e17kph
show cartoon, wtph or e17kph
color salmon, wtph
color marine, e17kph
set cartoon_transparency, 0.30

# Native 4IP from WT (cyan)
load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/1UNQ_4IP.mol2, native4ip
hide everything, native4ip
show sticks, native4ip
set stick_radius, 0.22, native4ip
color cyan, (native4ip and elem C)
color red, (native4ip and elem O)
color orange, (native4ip and elem P)

# Docked 4IP in E17K (magenta)
load C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/pymol_work/campaignB/2UZR_4IP_out_m1.mol2, dock4ip
hide everything, dock4ip
show sticks, dock4ip
set stick_radius, 0.22, dock4ip
color magenta, (dock4ip and elem C)
color red, (dock4ip and elem O)
color orange, (dock4ip and elem P)

# Highlight residue 17 in both WT (GLU17) and E17K (LYS17)
select res17, (resi 17 and name CA+C+N+O)
show sticks, res17
color red, (wtph and resi 17 and elem C)
color tv_orange, (e17kph and resi 17 and elem C)
color blue, (res17 and elem N)
color red, (res17 and elem O)

orient native4ip
zoom native4ip, 6.0
clip slab, 12
label (wtph and resi 17 and name CA), "WT %s%s" % (resn, resi)
label (e17kph and resi 17 and name CA), "E17K %s%s" % (resn, resi)
draw 2400, 1800
png C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/figures/pymol_campaignB_v2/Fig4_L_WT_vs_E17K_superposition_4IP.png, ray=0
save C:/Users/Dr/Desktop/PhD/Insilico work/DOCKING/FINAL_14R_PACKAGE/figures/pymol_campaignB_v2/Fig4_L_WT_vs_E17K_superposition_4IP.pse
