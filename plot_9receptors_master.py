import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# ============================================================
# STANDARDIZED FORMAT
# ============================================================
plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#DDDDDD",
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

BASE = os.path.expanduser("~/MD_work/docking_contact_analysis")
OUT  = os.path.join(BASE, "FIGURES_9R")
os.makedirs(OUT, exist_ok=True)

# ---- Load data ----
residues = pd.read_csv(os.path.join(BASE, "MASTER_binding_residues_PRIMARY_9receptors.csv"))
affinity = pd.read_csv(os.path.join(BASE, "MASTER_docking_affinities_9receptors.csv"), index_col=0)

RECEPTORS = ["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR"]
LIGANDS   = ["alpha_pinene","beta_phellandrene","camphene"]
LIG_LABEL = {"alpha_pinene":"α-Pinene","beta_phellandrene":"β-Phellandrene","camphene":"Camphene"}
LIG_COLOR = {"alpha_pinene":"#E67E22","beta_phellandrene":"#2980B9","camphene":"#27AE60"}

def parse_residues(s):
    if pd.isna(s) or not isinstance(s, str): return set()
    return set(r.strip() for r in s.split(","))

rows = []
for _, r in residues.iterrows():
    for res in parse_residues(r["binding_residues"]):
        rows.append({"receptor": r["receptor"], "ligand": r["ligand"], "residue": res})
long = pd.DataFrame(rows)

# ============================================================
# FIG 1 — Affinity heatmap (square)
# ============================================================
fig, ax = plt.subplots(figsize=(7, 6))
sns.heatmap(affinity, annot=True, fmt=".2f", cmap="RdYlGn_r",
            vmin=-6, vmax=-3, linewidths=0.5, linecolor="white",
            cbar_kws={"label":"Vina affinity (kcal/mol)","shrink":0.7}, ax=ax)
ax.set_title("Docking affinity — 9 receptors × 3 ligands", pad=12)
ax.set_xlabel("Ligand"); ax.set_ylabel("Receptor")
ax.set_xticklabels(["α-Pinene","β-Phellandrene","Camphene"], rotation=0)
ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
ax.grid(False)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "01_affinity_heatmap.png"), bbox_inches="tight")
plt.close()
print("01_affinity_heatmap.png")

# ============================================================
# FIG 2 — Affinity barchart (wide)
# ============================================================
fig, ax = plt.subplots(figsize=(12, 5))
x = np.arange(len(RECEPTORS))
width = 0.27
for i, lig in enumerate(LIGANDS):
    vals = [affinity.loc[r, lig] for r in RECEPTORS]
    bars = ax.bar(x + i*width - width, vals, width,
                  label=LIG_LABEL[lig], color=LIG_COLOR[lig],
                  edgecolor="white", linewidth=0.5)
ax.set_xticks(x); ax.set_xticklabels(RECEPTORS)
ax.set_ylabel("Vina affinity (kcal/mol)")
ax.set_title("Docking affinity per receptor — 9 receptors × 3 ligands")
ax.axhline(y=-4.5, color="gray", linestyle=":", linewidth=1, alpha=0.6)
ax.legend(loc="lower right")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "02_affinity_barchart.png"), bbox_inches="tight")
plt.close()
print("02_affinity_barchart.png")

# ============================================================
# FIG 3 — Residue count barchart (wide)
# ============================================================
counts = residues.pivot(index="receptor", columns="ligand", values="n_residues").reindex(RECEPTORS)[LIGANDS]
fig, ax = plt.subplots(figsize=(12, 5))
x = np.arange(len(RECEPTORS))
width = 0.27
for i, lig in enumerate(LIGANDS):
    vals = counts[lig].values
    ax.bar(x + i*width - width, vals, width,
           label=LIG_LABEL[lig], color=LIG_COLOR[lig],
           edgecolor="white", linewidth=0.5)
    for xi, v in zip(x + i*width - width, vals):
        if v > 0:
            ax.text(xi, v+0.15, str(int(v)), ha="center", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(RECEPTORS)
ax.set_ylabel("Number of contact residues")
ax.set_title("Contact residue count — 9 receptors × 3 ligands")
ax.legend(loc="upper right")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "03_residue_count_barchart.png"), bbox_inches="tight")
plt.close()
print("03_residue_count_barchart.png")

# ============================================================
# FIG 4 — Binary heatmap receptor × residue (wide)
# ============================================================
binary = (long.assign(v=1)
              .pivot_table(index="receptor", columns="residue",
                           values="v", aggfunc="max", fill_value=0)
              .reindex(RECEPTORS, fill_value=0))
binary = binary[binary.sum(axis=0).sort_values(ascending=False).index]

fig, ax = plt.subplots(figsize=(max(14, binary.shape[1]*0.3), 5))
sns.heatmap(binary, cmap="Blues", linewidths=0.4, linecolor="white",
            cbar_kws={"label":"Contact (any ligand)","shrink":0.6}, ax=ax)
ax.set_title("Receptor × residue contact map — 9 receptors", pad=10)
ax.set_xlabel("Residue"); ax.set_ylabel("")
ax.set_xticklabels(ax.get_xticklabels(), rotation=90, fontsize=7)
ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
ax.grid(False)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "04_residue_contact_map.png"), bbox_inches="tight")
plt.close()
print("04_residue_contact_map.png")

# ============================================================
# FIG 5 — Residue frequency (wide, horizontal)
# ============================================================
freq = long.groupby("residue").agg(n_rec=("receptor","nunique"),
                                   n_pairs=("ligand","size")).reset_index()
freq = freq.sort_values(["n_rec","n_pairs"], ascending=False).head(25)

fig, ax = plt.subplots(figsize=(11, 6))
ax.barh(freq["residue"][::-1], freq["n_pairs"][::-1],
        color="#4c72b0", edgecolor="white", linewidth=0.5)
for i, (res, n_rec, n_pair) in enumerate(zip(freq["residue"][::-1],
                                              freq["n_rec"][::-1],
                                              freq["n_pairs"][::-1])):
    ax.text(n_pair + 0.05, i, f"{n_rec} rec", va="center", fontsize=8, color="#555555")
ax.set_xlabel("Number of (receptor, ligand) pairs contacting this residue")
ax.set_title("Most-frequently contacted residues across 9 receptors")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "05_residue_frequency.png"), bbox_inches="tight")
plt.close()
print("05_residue_frequency.png")

# ============================================================
# FIG 6 — Contact-count heatmap (square)
# ============================================================
mat = counts.fillna(0)
fig, ax = plt.subplots(figsize=(7, 6))
sns.heatmap(mat, annot=True, fmt=".0f", cmap="YlGnBu",
            linewidths=0.5, linecolor="white",
            cbar_kws={"label":"Number of contact residues","shrink":0.7}, ax=ax)
ax.set_title("Contact residue counts — 9 receptors × 3 ligands", pad=12)
ax.set_xticklabels(["α-Pinene","β-Phellandrene","Camphene"], rotation=0)
ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
ax.grid(False)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "06_contact_count_heatmap.png"), bbox_inches="tight")
plt.close()
print("06_contact_count_heatmap.png")

print("\nALL MASTER FIGURES DONE →", OUT)