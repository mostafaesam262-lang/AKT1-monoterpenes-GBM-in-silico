import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#DDDDDD",
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

BASE = os.path.expanduser("~/MD_work/docking_contact_analysis")
OUT  = os.path.join(BASE, "FIGURES_9R", "per_receptor")
os.makedirs(OUT, exist_ok=True)

residues = pd.read_csv(os.path.join(BASE, "MASTER_binding_residues_PRIMARY_9receptors.csv"))

RECEPTORS = ["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR"]
LIG_LABEL = {"alpha_pinene":"α-Pinene",
             "beta_phellandrene":"β-Phellandrene",
             "camphene":"Camphene"}
LIG_COLOR = {"alpha_pinene":"#E67E22",
             "beta_phellandrene":"#2980B9",
             "camphene":"#27AE60"}

def parse(s):
    if pd.isna(s) or not isinstance(s, str): return []
    return [r.strip() for r in s.split(",") if r.strip()]

for rec in RECEPTORS:
    sub = residues[residues["receptor"] == rec]
    if sub.empty:
        print(f"  skip {rec}")
        continue

    all_res = set()
    per_lig = {}
    for _, r in sub.iterrows():
        res_list = parse(r["binding_residues"])
        per_lig[r["ligand"]] = set(res_list)
        all_res.update(res_list)

    all_res = sorted(all_res)
    M = np.zeros((len(all_res), 3))
    for j, lig in enumerate(["alpha_pinene","beta_phellandrene","camphene"]):
        for i, r in enumerate(all_res):
            if r in per_lig.get(lig, set()):
                M[i, j] = 1

    fig, ax = plt.subplots(figsize=(max(7, len(all_res)*0.45), 4))
    x = np.arange(len(all_res))
    width = 0.27
    for j, lig in enumerate(["alpha_pinene","beta_phellandrene","camphene"]):
        ax.bar(x + j*width - width, M[:, j], width,
               label=LIG_LABEL[lig], color=LIG_COLOR[lig],
               edgecolor="white", linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(all_res, rotation=45, ha="right", fontsize=9)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["", "contact"])
    ax.set_title(f"{rec} — contact residues for each monoterpene")
    ax.legend(loc="upper right")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, f"{rec}_contacts.png"), bbox_inches="tight")
    plt.close()
    print(f"  OK {rec}_contacts.png ({len(all_res)} residues)")

print("\nDONE →", OUT)