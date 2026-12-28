import os

PKG = os.path.expanduser("~/docking/FINAL_14R_PACKAGE")
RAW = os.path.join(PKG, "raw_pdb")
VAL = os.path.join(PKG, "validation")
os.makedirs(VAL, exist_ok=True)

skip_het = {"HOH","ZN","MG","CA","NA","CL","SO4","GOL","EDO","ACT","FMT","HEM","H4B","NAG","NDG","BOG"}

def extract_ligand(pdb_path, out_path):
    lines = open(pdb_path, errors="ignore").read().splitlines()
    # First try residue names with >4 heavy atoms that are not in skip_het
    het_lines = []
    for l in lines:
        if l.startswith("HETATM"):
            rn = l[17:20].strip()
            if rn not in skip_het:
                het_lines.append(l)
    # If nothing, take all HETATM except water
    if not het_lines:
        het_lines = [l for l in lines if l.startswith("HETATM") and l[17:20].strip() != "HOH"]
    with open(out_path, "w") as f:
        for l in het_lines:
            f.write(l + "\n")
        f.write("END\n")
    # Print residue names found for audit
    rns = sorted(set(l[17:20].strip() for l in het_lines))
    print(f"{os.path.basename(pdb_path)} -> {os.path.basename(out_path)}: ligand resnames = {rns} ({len(het_lines)} atoms)")

extract_ligand(os.path.join(RAW, "5KIR.pdb"), os.path.join(VAL, "5KIR_RCX_ligand.pdb"))
extract_ligand(os.path.join(RAW, "4NOS.pdb"), os.path.join(VAL, "4NOS_inhibitor.pdb"))
extract_ligand(os.path.join(RAW, "2IEJ.pdb"), os.path.join(VAL, "2IEJ_STN48_ligand.pdb"))
