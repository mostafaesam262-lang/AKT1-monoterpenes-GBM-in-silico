import os

PKG = os.path.expanduser("~/docking/FINAL_14R_PACKAGE")
RAW = os.path.join(PKG, "raw_pdb")
VAL = os.path.join(PKG, "validation")

# receptor: (raw_pdb, ligand_resname, output_pdb)
MAP = {
    "AKT1":   ("3CQW.pdb", "CQW", "AKT1_native_ligand.pdb"),
    "BCL2":   ("8HTS.pdb", "N2L", "BCL2_native_ligand.pdb"),
    "CASP9":  ("1JXQ.pdb", "PHQ", "CASP9_native_ligand.pdb"),
    "MMP9":   ("6ESM.pdb", "B9Z", "MMP9_native_ligand.pdb"),
    "PIK3CA": ("4JPS.pdb", "1LT", "PIK3CA_native_ligand.pdb"),
    "PTGS2":  ("5KIR.pdb", "RCX", "PTGS2_native_ligand.pdb"),
    "NOS2":   ("4NOS.pdb", "ITU", "NOS2_native_ligand.pdb"),
    "FNTA":   ("2IEJ.pdb", "S48", "FNTA_native_ligand.pdb"),
}

for rec, (pdb_name, resn, out_name) in MAP.items():
    src = os.path.join(RAW, pdb_name)
    out = os.path.join(VAL, out_name)
    lines = []
    for l in open(src, errors="ignore"):
        l = l.rstrip("\r\n")
        if l.startswith("HETATM") and l[17:20].strip() == resn:
            # keep only blank or A altLoc to avoid duplicate atoms
            altloc = l[16] if len(l) > 16 else " "
            if altloc not in (" ", "A"):
                continue
            # pad/truncate to standard 80 columns
            l = l.ljust(80)[:80]
            lines.append(l)
    with open(out, "w", newline="\n") as f:
        for l in lines:
            f.write(l + "\n")
        f.write("END\n")
    print(f"{rec}: {pdb_name} [{resn}] -> {out_name} ({len(lines)} heavy/alt-A atoms)")
