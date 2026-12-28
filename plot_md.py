import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.expanduser("~/MD_work/MD_ANALYSIS")
FIG  = os.path.join(BASE, "comparison")
os.makedirs(FIG, exist_ok=True)

SYSTEMS = ["WT_PH_alpha","WT_PH_beta","WT_PH_camphene",
           "AKT1_alpha","AKT1_beta","AKT1_camphene"]
COLORS = {"WT_PH_alpha":"#1f77b4","WT_PH_beta":"#ff7f0e","WT_PH_camphene":"#2ca02c",
          "AKT1_alpha":"#d62728","AKT1_beta":"#9467bd","AKT1_camphene":"#8c564b"}

def load_xvg(p):
    d = []
    for line in open(p):
        if line.startswith(("@","#")): continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                d.append([float(parts[0]), float(parts[1])])
            except ValueError:
                pass
    return np.array(d)

def plot(name, ylab, file):
    fig, ax = plt.subplots(figsize=(9, 5))
    rows = []
    for sys in SYSTEMS:
        f = os.path.join(BASE, sys, file)
        if not os.path.exists(f): continue
        a = load_xvg(f)
        if len(a) == 0: continue
        ax.plot(a[:,0], a[:,1], lw=1.2, color=COLORS[sys], label=sys)
        rows.append({"system": sys, "metric": name,
                     "mean": round(float(np.mean(a[:,1])), 3),
                     "std":  round(float(np.std(a[:,1])), 3),
                     "min":  round(float(np.min(a[:,1])), 3),
                     "max":  round(float(np.max(a[:,1])), 3)})
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylab)
    ax.set_title(name)
    ax.legend(fontsize=9, loc="best")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    out = os.path.join(FIG, f"{name.lower().replace(' ','_')}.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"OK {out}")
    return rows

all_rows = []
all_rows += plot("Backbone RMSD", "RMSD (nm)", "rmsd_backbone.xvg")
all_rows += plot("Ligand RMSD",   "RMSD (nm)", "rmsd_ligand.xvg")
all_rows += plot("Radius of gyration", "Rg (nm)", "gyrate.xvg")
all_rows += plot("SASA",         "Area (nm2)", "sasa.xvg")
all_rows += plot("Minimum distance", "nm", "mindist.xvg")
all_rows += plot("Number of contacts", "n contacts", "numcontacts.xvg")

df = pd.DataFrame(all_rows)
df.to_csv(os.path.join(BASE, "SUMMARY_MD.csv"), index=False)
print(f"\nOK SUMMARY_MD.csv ({len(df)} rows)")
print()
print(df.to_string(index=False))

# RMSF (per-residue)
fig, axes = plt.subplots(1, 2, figsize=(14,5))
groups = [("WT_PH", ["WT_PH_alpha","WT_PH_beta","WT_PH_camphene"]),
          ("AKT1",  ["AKT1_alpha","AKT1_beta","AKT1_camphene"])]
any_rmsf = False
for ax, (title, syslist) in zip(axes, groups):
    for sys in syslist:
        f = os.path.join(BASE, sys, "rmsf_ca.xvg")
        if not os.path.exists(f): continue
        a = load_xvg(f)
        if len(a)==0: continue
        ax.plot(a[:,0], a[:,1], lw=1.0, color=COLORS[sys], label=sys)
        any_rmsf = True
    ax.set_xlabel("Residue number")
    ax.set_ylabel("RMSF (nm)")
    ax.set_title(f"{title} - Ca RMSF")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
if any_rmsf:
    plt.tight_layout()
    out = os.path.join(FIG, "rmsf_per_residue.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    print(f"OK {out}")
plt.close()