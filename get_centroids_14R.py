import os, numpy as np

PKG = os.path.expanduser("~/docking/FINAL_14R_PACKAGE")
RAW = os.path.join(PKG, "raw_pdb")
VAL = os.path.join(PKG, "validation")

def centroid(path):
    pts = []
    for l in open(path, errors="ignore"):
        if l.startswith(("ATOM","HETATM")) and l[76:78].strip() != "H":
            try:
                pts.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            except ValueError:
                pass
    return np.mean(pts, axis=0) if pts else np.array([0.0, 0.0, 0.0])

centers = {}

# New 5: clean co-crystal centroids + verified RELA/HMGB1 pockets
for rec, fname, sz in [
    ("PTGS2", "5KIR_RCX_ligand.pdb", 22.0),
    ("NOS2",  "4NOS_inhibitor.pdb",  22.0),
    ("FNTA",  "2IEJ_STN48_ligand.pdb", 22.0),
]:
    c = centroid(os.path.join(VAL, fname))
    centers[rec] = (float(c[0]), float(c[1]), float(c[2]), sz)
    print(f"{rec} center from {fname}: {c[0]:.3f}, {c[1]:.3f}, {c[2]:.3f}")

centers["RELA"]  = (-5.070, 69.905, 50.028, 30.0)
centers["HMGB1"] = (-0.508, -0.341, -0.090, 22.0)
centers["TP53"]  = (-60.620, 28.200, 62.440, 24.0)
centers["CALR"]  = (16.050, 18.400, 24.240, 22.0)

# Original 7: use the co-crystal centroids computed earlier (good pockets)
orig_fixed = {
    "AKT1":   (7.198, -4.330, 22.064, 22.0),
    "BAX":    (12.000, 5.000, 18.000, 22.0),
    "BCL2":   (-0.210, 9.374, 7.186, 22.0),
    "CASP3":  (35.394, 35.191, 31.028, 20.0),
    "CASP9":  (7.811, 38.117, 22.628, 24.0),
    "MMP9":   (0.125, 51.895, 17.164, 20.0),
    "PIK3CA": (-3.716, -9.738, 15.610, 22.0),
}
for k, v in orig_fixed.items():
    centers[k] = v

order = ["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR",
         "RELA","PTGS2","NOS2","HMGB1","FNTA"]
grid_path = os.path.join(PKG, "scripts", "receptor_grids_14R.txt")
with open(grid_path, "w") as f:
    for rec in order:
        cx, cy, cz, sz = centers[rec]
        f.write(f"{rec:<7s} {cx:8.3f} {cy:8.3f} {cz:8.3f} {sz:4.1f}\n")
print("\n=== Updated receptor_grids_14R.txt ===")
print(open(grid_path).read())
