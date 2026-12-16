import pandas as pd
import os

old = pd.read_csv("binding_residues_summary_9receptors.csv")
new = pd.read_csv(os.path.expanduser("~/MD_work/additional_targets/targeted_summary_TP53_CALR.csv"))

# Table A: primary screen (7 original + TP53 + CALR)
PRIMARY_7 = ["AKT1", "BAX", "BCL2", "CASP3", "CASP9", "MMP9", "PIK3CA"]
primary_old = old[old["receptor"].isin(PRIMARY_7)]
table_a = pd.concat([primary_old, new], ignore_index=True)
table_a = table_a.sort_values(["receptor", "ligand"]).reset_index(drop=True)
table_a.to_csv("MASTER_binding_residues_PRIMARY_9receptors.csv", index=False)
print(f"Table A - PRIMARY 9 receptors: {len(table_a)} rows")
print(table_a.to_string(index=False))

# Table B: AKT isoforms (separate)
AKT_ISO = ["AKT1", "AKT2", "AKT3"]
table_b = old[old["receptor"].isin(AKT_ISO)].sort_values(["receptor", "ligand"]).reset_index(drop=True)
table_b.to_csv("MASTER_binding_residues_AKT_ISOFORMS.csv", index=False)
print(f"\nTable B - AKT isoforms (separate): {len(table_b)} rows")
print(table_b.to_string(index=False))