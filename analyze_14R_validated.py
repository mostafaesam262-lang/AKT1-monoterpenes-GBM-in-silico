import os, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

PKG = os.path.expanduser("~/docking/FINAL_14R_PACKAGE")
POSES = os.path.join(PKG, "poses")
TAB = os.path.join(PKG, "tables")
FIG = os.path.join(PKG, "figures")
FIG_PR = os.path.join(FIG, "per_receptor")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG_PR, exist_ok=True)

sns.set_style("whitegrid")
plt.rcParams["font.family"] = "DejaVu Sans"

RECEPTORS = ["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR",
             "RELA","PTGS2","NOS2","HMGB1","FNTA"]
CIDS = [("6654","α-Pinene"), ("11142","β-Phellandrene"), ("6616","Camphene")]
AA3 = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
       "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
CUTOFF = 4.0

def vina_score(log):
    if not os.path.exists(log):
        return np.nan
    with open(log, errors="ignore") as f:
        for line in f:
            m = re.match(r"^\s*1\s+(-?\d+(?:\.\d+)?)", line)
            if m:
                return float(m.group(1))
    return np.nan

def load_pose_coords(path):
    coords, in_model = [], False
    with open(path, errors="ignore") as f:
        for line in f:
            if line.startswith("MODEL 1"):
                in_model = True
                continue
            if in_model and line.startswith("ENDMDL"):
                break
            if in_model and line.startswith(("ATOM","HETATM")):
                try:
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                except ValueError:
                    pass
    if not coords:
        with open(path, errors="ignore") as f:
            for line in f:
                if line.startswith(("ATOM","HETATM")):
                    try:
                        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    except ValueError:
                        pass
    return np.array(coords)

def load_receptor_residues(pdbqt):
    res = {}
    with open(pdbqt, errors="ignore") as f:
        for line in f:
            if not line.startswith(("ATOM","HETATM")):
                continue
            rn = line[17:20].strip()
            if rn not in AA3:
                continue
            key = f"{rn}{line[22:26].strip()}"
            try:
                res.setdefault(key, []).append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                pass
    return {k: np.array(v) for k, v in res.items()}

aff_rows, contact_rows, res_long_rows = [], [], []

for rec in RECEPTORS:
    rec_pdbqt = os.path.join(PKG, "receptors", f"{rec}_receptor.pdbqt")
    res_dict = load_receptor_residues(rec_pdbqt)

    for cid, lig_name in CIDS:
        log_path = os.path.join(POSES, f"{rec}_CID_{cid}.log")
        out_path = os.path.join(POSES, f"{rec}_CID_{cid}_out.pdbqt")

        score = vina_score(log_path)
        aff_rows.append({"Receptor": rec, "Ligand": lig_name, "CID": cid, "Affinity": score})

        if os.path.exists(out_path):
            lig_xyz = load_pose_coords(out_path)
            contacts = []
            if len(lig_xyz) > 0:
                for rkey, rxyz in res_dict.items():
                    diff = rxyz[:, None, :] - lig_xyz[None, :, :]
                    dist = np.sqrt((diff**2).sum(axis=2))
                    if dist.min() <= CUTOFF:
                        contacts.append(rkey)
            contacts = sorted(set(contacts))
            contact_rows.append({
                "Receptor": rec, "Ligand": lig_name, "CID": cid,
                "NumContacts": len(contacts), "Residues": ";".join(contacts)
            })
            for r in contacts:
                res_long_rows.append({"Receptor": rec, "Ligand": lig_name, "Residue": r})

aff_df = pd.DataFrame(aff_rows)
aff_pivot = aff_df.pivot(index="Receptor", columns="Ligand", values="Affinity")
aff_pivot = aff_pivot.reindex(RECEPTORS)[["α-Pinene","β-Phellandrene","Camphene"]]
aff_pivot.to_csv(os.path.join(TAB, "MASTER_docking_affinities_14receptors.csv"))

print("\n=== UPDATED Affinity Matrix (kcal/mol) ===")
print(aff_pivot.round(2).to_string())

contact_df = pd.DataFrame(contact_rows)
contact_df.to_csv(os.path.join(TAB, "MASTER_binding_residues_PRIMARY_14receptors.csv"), index=False)
res_long = pd.DataFrame(res_long_rows)
res_long.to_csv(os.path.join(TAB, "MASTER_residue_contacts_long_14R.csv"), index=False)

sharing = []
for rec in RECEPTORS:
    sub = contact_df[contact_df["Receptor"] == rec]
    sets = {row["Ligand"]: set(row["Residues"].split(";")) if row["Residues"] else set()
            for _, row in sub.iterrows()}
    for _, lname in CIDS:
        sets.setdefault(lname, set())
    all_res = set().union(*sets.values())
    l3 = ["α-Pinene","β-Phellandrene","Camphene"]
    s3 = sorted([r for r in all_res if all(r in sets[l] for l in l3)])
    s2 = sorted([r for r in all_res if sum(r in sets[l] for l in l3) == 2])
    s1 = sorted([r for r in all_res if sum(r in sets[l] for l in l3) == 1])
    sharing.append({
        "Receptor": rec, "Shared_3": len(s3), "Shared_2": len(s2),
        "Unique_1": len(s1), "Consensus_Anchors_All3": ";".join(s3)
    })
share_df = pd.DataFrame(sharing)
share_df.to_csv(os.path.join(TAB, "MASTER_residue_sharing_per_receptor_14R.csv"), index=False)

pal = {"α-Pinene":"#E66101","β-Phellandrene":"#5E81AC","Camphene":"#2CA25F"}

# 01 Affinity heatmap
plt.figure(figsize=(7.5, 7.0))
ax = sns.heatmap(aff_pivot, annot=True, fmt=".2f", cmap="RdYlGn_r",
                 vmin=-6.5, vmax=-3.0, linewidths=0.8,
                 cbar_kws={"label": "Vina affinity (kcal/mol)"})
ax.set_title("Docking affinity — 14 receptors × 3 ligands", fontweight="bold")
ax.set_xlabel("")
ax.set_ylabel("Receptor")
plt.xticks(rotation=0)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "01_affinity_heatmap.png"), dpi=300)
plt.close()

# 02 Affinity grouped bar chart
plt.figure(figsize=(10.0, 6.5))
ap = aff_df.copy()
ap["Receptor"] = pd.Categorical(ap["Receptor"], categories=RECEPTORS[::-1], ordered=True)
sns.barplot(data=ap, y="Receptor", x="Affinity", hue="Ligand", palette=pal)
plt.title("Docking affinity — 14 receptors × 3 ligands", fontweight="bold")
plt.xlabel("Vina affinity (kcal/mol)")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "02_affinity_barchart.png"), dpi=300)
plt.close()

# 03 Contact residue count
plt.figure(figsize=(11.0, 6.0))
cp = contact_df.copy()
cp["Receptor"] = pd.Categorical(cp["Receptor"], categories=RECEPTORS, ordered=True)
sns.barplot(data=cp, x="Receptor", y="NumContacts", hue="Ligand", palette=pal)
plt.xticks(rotation=45, ha="right")
plt.title("Contact residue count — 14 receptors × 3 ligands", fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "03_residue_count_barchart.png"), dpi=300)
plt.close()

# 04 Residue contact map
if len(res_long) > 0:
    plt.figure(figsize=(13.0, 8.0))
    sns.scatterplot(data=res_long, x="Residue", y="Receptor", hue="Ligand", palette=pal, s=45)
    plt.xticks(rotation=90, fontsize=7)
    plt.title("Residue contact map — 14 receptors × 3 ligands", fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "04_residue_contact_map.png"), dpi=300)
    plt.close()

    # 05 Residue frequency
    freq = res_long.groupby("Residue")["Ligand"].nunique().sort_values(ascending=False).head(30)
    plt.figure(figsize=(9.5, 6.0))
    sns.barplot(x=freq.values, y=freq.index, hue=freq.index, palette="viridis", legend=False)
    plt.title("Most-frequent contact residues across 14 receptors", fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "05_residue_frequency.png"), dpi=300)
    plt.close()

# 06 Contact count heatmap
cnt_pivot = contact_df.pivot(index="Receptor", columns="Ligand", values="NumContacts").reindex(RECEPTORS)
plt.figure(figsize=(6.8, 7.8))
ax = sns.heatmap(cnt_pivot, annot=True, fmt="d", cmap="Blues", linewidths=0.8,
                 cbar_kws={"label": "Contact residues (≤ 4 Å)"})
ax.set_title("Contact-count matrix — 14 receptors", fontweight="bold")
ax.set_xlabel("")
ax.set_ylabel("Receptor")
plt.xticks(rotation=0)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "06_contact_count_heatmap.png"), dpi=300)
plt.close()

# 07 Ligand sharing stacked bar
sp = share_df.copy()
sp["Receptor"] = pd.Categorical(sp["Receptor"], categories=RECEPTORS, ordered=True)
sm = sp.melt(id_vars="Receptor", value_vars=["Shared_3","Shared_2","Unique_1"],
             var_name="Sharing", value_name="Count")
sm["Sharing"] = sm["Sharing"].replace({
    "Shared_3":"Contacted by all 3 ligands",
    "Shared_2":"Contacted by exactly 2 ligands",
    "Unique_1":"Unique to 1 ligand"
})
plt.figure(figsize=(11.0, 6.0))
sns.barplot(data=sm, x="Receptor", y="Count", hue="Sharing",
            palette={"Contacted by all 3 ligands":"#2CA25F",
                     "Contacted by exactly 2 ligands":"#F2C12E",
                     "Unique to 1 ligand":"#E34A33"})
plt.xticks(rotation=45, ha="right")
plt.title("Contact-residue sharing across ligands — 14 receptors", fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "07_ligand_sharing_per_receptor.png"), dpi=300)
plt.close()

# Per-receptor figures
for rec in RECEPTORS:
    sub = res_long[res_long["Receptor"] == rec] if len(res_long) > 0 else pd.DataFrame()
    plt.figure(figsize=(8.5, 4.5))
    if len(sub) > 0:
        sns.scatterplot(data=sub, x="Residue", y="Ligand", hue="Ligand", palette=pal, s=80, legend=False)
        plt.xticks(rotation=90, fontsize=8)
    else:
        plt.text(0.5, 0.5, "No contacts", ha="center")
    plt.title(f"{rec} — contact residues", fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_PR, f"{rec}_contacts.png"), dpi=300)
    plt.close()

print("\nAll validated tables and figures regenerated successfully.")
