import os
import numpy as np
import pandas as pd

BASE = os.path.expanduser("~/MD_work/additional_targets")

# TARGETED poses only (not blind)
RECEPTORS = {
    "TP53": ("TP53_chainA.pdb", ["CID_6654", "CID_11142", "CID_6616"]),
    "CALR": ("CALR_clean.pdb",   ["CID_6654", "CID_11142", "CID_6616"]),
}

LIGAND_NAMES = {
    "CID_6654": "alpha_pinene",
    "CID_11142": "beta_phellandrene",
    "CID_6616": "camphene",
}

AA_STANDARD = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS",
               "ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
CUTOFF = 4.0


def load_receptor(pdb):
    ids, names, xyz = [], [], []
    with open(pdb) as f:
        for line in f:
            if not line.startswith(("ATOM","HETATM")): continue
            rn = line[17:20].strip()
            if rn not in AA_STANDARD: continue
            try:
                resid = int(line[22:26])
                xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                ids.append(resid); names.append(rn)
            except ValueError:
                continue
    return np.array(ids), np.array(names), np.array(xyz)


def load_pose(path):
    coords, in_mode = [], False
    with open(path) as f:
        for line in f:
            if line.startswith("MODEL 1"): in_mode = True; continue
            if in_mode and line.startswith("ENDMDL"): break
            if in_mode and line.startswith(("ATOM","HETATM")):
                try:
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                except ValueError: pass
    if not coords:
        with open(path) as f:
            for line in f:
                if line.startswith(("ATOM","HETATM")):
                    try:
                        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    except ValueError: pass
    return np.array(coords)


print("=" * 100)
print(f"{'Receptor':6s} | {'Ligand':20s} | {'n':>3s} | Binding residues (4 Å cutoff)")
print("=" * 100)

summary = []

for rec, (pdb, cids) in RECEPTORS.items():
    ids, names, xyz = load_receptor(pdb)
    print(f"\n### {rec}  ({len(xyz)} atoms, {len(set(ids))} residues)\n")
    for cid in cids:
        # TARGETED pose (not BLIND_)
        pose_file = os.path.join(BASE, f"{rec}_{cid}_out.pdbqt")
        if not os.path.exists(pose_file):
            print(f"  {cid:10s} MISSING: {pose_file}")
            continue
        lig = load_pose(pose_file)
        if len(lig) == 0: continue
        contacts = {}
        for la in lig:
            d = np.linalg.norm(xyz - la, axis=1)
            for idx in np.where(d < CUTOFF)[0]:
                k = (int(ids[idx]), str(names[idx]))
                contacts[k] = contacts.get(k, 0) + 1
        res_list = [f"{rn}{r}" for (r, rn) in sorted(contacts.keys())]
        lig_name = LIGAND_NAMES[cid]
        body = ", ".join(res_list) if res_list else "NONE"
        print(f"  {lig_name:20s} | {len(contacts):>3d} | {body}")
        summary.append({
            "receptor": rec, "ligand": lig_name, "cid": cid,
            "n_residues": len(contacts), "binding_residues": body,
        })

df = pd.DataFrame(summary)
df.to_csv("targeted_summary_TP53_CALR.csv", index=False)
print(f"\n✅ targeted_summary_TP53_CALR.csv ({len(df)} rows)")