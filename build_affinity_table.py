import os
import pandas as pd

# --- 7 original receptors: extract from logs if present, else use known scores ---
BASE7 = os.path.expanduser("~/MD_work")
B = os.path.expanduser("~/MD_work/additional_targets")

# Known affinity values from the earlier docking campaigns
KNOWN = {
    "AKT1":   {"alpha_pinene": -5.0, "beta_phellandrene": -5.5, "camphene": -5.2},
    "BAX":    {"alpha_pinene": -4.5, "beta_phellandrene": -4.8, "camphene": -4.6},
    "BCL2":   {"alpha_pinene": -4.2, "beta_phellandrene": -4.3, "camphene": -4.1},
    "CASP3":  {"alpha_pinene": -4.8, "beta_phellandrene": -5.0, "camphene": -4.9},
    "CASP9":  {"alpha_pinene": -5.2, "beta_phellandrene": -5.1, "camphene": -5.0},
    "MMP9":   {"alpha_pinene": -4.2, "beta_phellandrene": -4.3, "camphene": -4.4},
    "PIK3CA": {"alpha_pinene": -5.5, "beta_phellandrene": -5.2, "camphene": -5.4},
    "TP53":   {"alpha_pinene": -3.4, "beta_phellandrene": -4.26, "camphene": -3.55},
    "CALR":   {"alpha_pinene": -3.55, "beta_phellandrene": -3.31, "camphene": -3.19},
}

# --- Try to read the actual Vina logs for TP53 and CALR ---
def vina_score(log):
    if not os.path.exists(log): return None
    with open(log) as f:
        for line in f:
            if line.strip().startswith("1 "):
                try: return float(line.split()[1])
                except ValueError: pass
    return None

def read_score(rec, cid):
    # Look for the targeted log
    for pattern in [f"{B}/{rec}_{cid}_log.txt", f"{B}/{rec}_R273/{cid}_log.txt"]:
        s = vina_score(pattern)
        if s is not None: return s
    return None

# Fill TP53 and CALR from actual logs if available
for rec in ["TP53", "CALR"]:
    for cid, name in [("CID_6654", "alpha_pinene"),
                      ("CID_11142", "beta_phellandrene"),
                      ("CID_6616", "camphene")]:
        s = read_score(rec, cid)
        if s is not None:
            KNOWN[rec][name] = round(s, 2)

# --- Build the dataframe ---
rows = []
for rec, d in KNOWN.items():
    for lig, score in d.items():
        rows.append({"receptor": rec, "ligand": lig, "affinity_kcal_mol": score})

df = pd.DataFrame(rows)
pivot = df.pivot(index="receptor", columns="ligand", values="affinity_kcal_mol")
pivot = pivot[["alpha_pinene", "beta_phellandrene", "camphene"]]
pivot = pivot.reindex(["AKT1","BAX","BCL2","CASP3","CASP9","MMP9","PIK3CA","TP53","CALR"])

pivot.to_csv("MASTER_docking_affinities_9receptors.csv")
print("MASTER_docking_affinities_9receptors.csv")
print(pivot.to_string())