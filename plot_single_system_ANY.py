import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) < 2:
    print("Usage: python plot_single_system_ANY.py <SYSTEM_NAME>")
    sys.exit(1)

SYSTEM = sys.argv[1]
BASE = os.path.expanduser("~/MD_work/MD_ANALYSIS")
SYS_DIR = os.path.join(BASE, SYSTEM)
OUT_DIR = os.path.join(SYS_DIR, "figures")
os.makedirs(OUT_DIR, exist_ok=True)
COLOR = "#d62728"

def load_xvg(p):
    d = []
    if not os.path.exists(p):
        return np.array([])
    for line in open(p):
        if line.startswith(("@","#")): continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                d.append([float(parts[0]), float(parts[1])])
            except ValueError:
                pass
    return np.array(d)

PLOTS = [
    ("rmsd_backbone.xvg", "Backbone RMSD (nm)", "Backbone RMSD"),
    ("rmsd_ligand.xvg",   "Ligand RMSD (nm)",   "Ligand RMSD"),
    ("numcontacts.xvg",   "Number of contacts (<0.35 nm)", "Ligand-protein contacts"),
    ("mindist.xvg",       "Minimum distance (nm)", "Minimum ligand-protein distance"),
    ("gyrate.xvg",        "Radius of gyration (nm)", "Radius of gyration"),
    ("sasa.xvg",          "SASA (nm2)",         "Solvent-accessible surface area"),
    ("rmsf_ca.xvg",       "RMSF (nm)",          "Ca RMSF per residue"),
]

for fname, ylab, title in PLOTS:
    arr = load_xvg(os.path.join(SYS_DIR, fname))
    if len(arr) == 0:
        print(f"  {SYSTEM}: missing {fname}")
        continue
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(arr[:,0], arr[:,1], lw=1.2, color=COLOR)
    ax.set_xlabel("Time (ns)" if "rmsf" not in fname else "Residue number")
    ax.set_ylabel(ylab)
    ax.set_title(f"{SYSTEM} - {title}", fontsize=12)
    ax.grid(alpha=0.3)
    mean = float(np.mean(arr[:,1])); std = float(np.std(arr[:,1]))
    ax.text(0.98, 0.96, f"mean = {mean:.3f}\nSD = {std:.3f}",
            transform=ax.transAxes, ha="right", va="top",
            fontsize=10, bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    plt.tight_layout()
    out = os.path.join(OUT_DIR, fname.replace(".xvg", ".png"))
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"OK {out}")