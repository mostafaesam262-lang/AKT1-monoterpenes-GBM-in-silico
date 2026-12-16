import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "figure.dpi": 300, "savefig.dpi": 300,
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#DDDDDD",
    "grid.linestyle": "--", "grid.linewidth": 0.5,
})

BASE = os.path.expanduser("~/MD_work/docking_contact_analysis")
OUT  = os.path.join(BASE, "FIGURES_9R")
os.makedirs(OUT, exist_ok=True)

residues = pd.read_csv(os.path.join(BASE, "MASTER_binding_residues_PRIMARY_9receptors.csv"))

RECEPTORS = ["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR"]
LIGANDS   = ["alpha_pinene","beta_phellandrene","camphene"]
LIG_LABEL = {"alpha_pinene":"α-Pinene",
             "beta_phellandrene":"β-Phellandrene",
             "camphene":"Camphene"}
LIG_COLOR = {"alpha_pinene":"#E67E22",
             "beta_phellandrene":"#2980B9",
             "camphene":"#27AE60"}

def parse(s):
    if pd.isna(s) or not isinstance(s,str): return set()
    return set(r.strip() for r in s.split(",") if r.strip())

# Build long table
rows = []
for _, r in residues.iterrows():
    for res in parse(r["binding_residues"]):
        rows.append({"receptor": r["receptor"], "ligand": r["ligand"], "residue": res})
long = pd.DataFrame(rows)

# ============================================================
# NEW FIGURE: Which residues are shared by all 3 ligands
# within each receptor?
# ============================================================
data = []
for rec in RECEPTORS:
    sub = long[long["receptor"] == rec]
    per_lig = {lig: set(sub[sub["ligand"]==lig]["residue"]) for lig in LIGANDS}
    all3   = per_lig["alpha_pinene"] & per_lig["beta_phellandrene"] & per_lig["camphene"]
    any2   = set()
    for i, a in enumerate(LIGANDS):
        for b in LIGANDS[i+1:]:
            any2 |= per_lig[a] & per_lig[b]
    union = per_lig["alpha_pinene"] | per_lig["beta_phellandrene"] | per_lig["camphene"]
    data.append({
        "receptor": rec,
        "total_unique": len(union),
        "shared_by_all_3": len(all3),
        "shared_by_2": len(any2) - len(all3),
        "unique_to_1": len(union) - len(any2),
    })

df = pd.DataFrame(data).set_index("receptor")

fig, ax = plt.subplots(figsize=(11, 5.5))
x = range(len(df))
ax.bar(x, df["shared_by_all_3"], color="#27AE60", label="Contacted by all 3 ligands")
ax.bar(x, df["shared_by_2"], bottom=df["shared_by_all_3"],
       color="#F1C40F", label="Contacted by exactly 2 ligands")
ax.bar(x, df["unique_to_1"],
       bottom=df["shared_by_all_3"]+df["shared_by_2"],
       color="#E74C3C", label="Unique to 1 ligand")

for i, (a3, a2, a1) in enumerate(zip(df["shared_by_all_3"],
                                     df["shared_by_2"],
                                     df["unique_to_1"])):
    if a3 > 0: ax.text(i, a3/2, str(a3), ha="center", va="center", color="white", fontsize=10, fontweight="bold")
    if a2 > 0: ax.text(i, a3 + a2/2, str(a2), ha="center", va="center", color="black", fontsize=10, fontweight="bold")
    if a1 > 0: ax.text(i, a3+a2+a1/2, str(a1), ha="center", va="center", color="white", fontsize=10, fontweight="bold")

ax.set_xticks(list(x))
ax.set_xticklabels(df.index)
ax.set_ylabel("Number of contact residues")
ax.set_title("Contact-residue sharing across ligands — per receptor")
ax.legend(loc="upper right", fontsize=10)
ax.grid(alpha=0.3, axis="y")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "07_ligand_sharing_per_receptor.png"), bbox_inches="tight")
plt.close()
print("07_ligand_sharing_per_receptor.png")

# ============================================================
# TABLE: residues shared by all 3 ligands, per receptor
# ============================================================
print("\nResidues shared by ALL 3 ligands per receptor:")
print("=" * 70)
for rec in RECEPTORS:
    sub = long[long["receptor"] == rec]
    per_lig = {lig: set(sub[sub["ligand"]==lig]["residue"]) for lig in LIGANDS}
    shared = per_lig["alpha_pinene"] & per_lig["beta_phellandrene"] & per_lig["camphene"]
    print(f"\n{rec}:  {len(shared)} shared residues")
    if shared:
        print(f"  {', '.join(sorted(shared))}")