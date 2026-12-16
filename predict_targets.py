"""
Local SwissTargetPrediction-style pipeline for terpene compounds.

Method (mirrors SwissTargetPrediction's core logic, at small scale):
  1. Parse query SMILES, generate 2D depiction and an optimized 3D conformer.
  2. Compute physicochemical descriptors.
  3. Compute 2D similarity (ECFP4 / Morgan Tanimoto) AND 3D shape similarity
     (volumetric shape Tanimoto after alignment) between the query and every
     reference ligand in reference_library.py.
  4. For each target, keep the best (2D, 3D) combined score across all
     reference ligands annotated with that target -> ranked target list.

Outputs per compound:
  - structures/<name>_2d.png
  - structures/<name>_3d.sdf / .pdb
  - reports/<name>_report.html  (2D image + interactive 3D viewer + tables)
"""
import json
import os
from rdkit import Chem
from rdkit.Chem import AllChem, Draw, Descriptors, rdMolDescriptors, rdShapeHelpers
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.DataStructs import TanimotoSimilarity

from reference_library_v2 import REFERENCE_LIGANDS

QUERIES = {
    "alpha-Pinene": "CC1=CCC2CC1C2(C)C",
    "beta-Phellandrene": "CC(C)C1CCC(=C)C=C1",
    "Camphene": "CC1(C2CCC(C2)C1=C)C",
}

OUTDIR_STRUCT = "structures"
OUTDIR_REPORT = "reports"
os.makedirs(OUTDIR_STRUCT, exist_ok=True)
os.makedirs(OUTDIR_REPORT, exist_ok=True)


def embed_3d(mol):
    """Add Hs, embed a 3D conformer, optimize with MMFF (fallback UFF)."""
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    cid = AllChem.EmbedMolecule(mol, params)
    if cid < 0:
        AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=42)
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    return mol


def compute_descriptors(mol2d):
    return {
        "Formula": rdMolDescriptors.CalcMolFormula(mol2d),
        "MW (g/mol)": round(Descriptors.MolWt(mol2d), 2),
        "LogP (Crippen)": round(Descriptors.MolLogP(mol2d), 2),
        "TPSA (A^2)": round(rdMolDescriptors.CalcTPSA(mol2d), 2),
        "H-bond donors": rdMolDescriptors.CalcNumHBD(mol2d),
        "H-bond acceptors": rdMolDescriptors.CalcNumHBA(mol2d),
        "Rotatable bonds": rdMolDescriptors.CalcNumRotatableBonds(mol2d),
        "Ring count": rdMolDescriptors.CalcNumRings(mol2d),
        "Fraction Csp3": round(rdMolDescriptors.CalcFractionCSP3(mol2d), 2),
        "Heavy atoms": mol2d.GetNumHeavyAtoms(),
    }


def morgan_fp(mol2d):
    return AllChem.GetMorganFingerprintAsBitVect(mol2d, 2, nBits=2048)


def shape_similarity(query3d, ref3d):
    """Align ref onto query using Open3DAlign (O3A) -- which aligns molecules
    by pharmacophoric/MMFF-feature correspondence rather than requiring an
    identical atom-for-atom substructure match (needed since query and
    reference molecules are usually different compounds) -- then return a
    3D volumetric shape Tanimoto (1 = identical shape, 0 = no overlap)."""
    try:
        q = Chem.Mol(query3d)
        r = Chem.Mol(ref3d)
        o3a = AllChem.GetO3A(r, q)  # (probe, ref)
        o3a.Align()
        dist = rdShapeHelpers.ShapeTanimotoDist(q, r)
        return max(0.0, 1.0 - dist)
    except Exception:
        # Fall back: try a simple crude estimate via PMI (principal moments
        # of inertia) shape descriptor similarity if O3A fails (e.g. no
        # MMFF parameters for an atom type).
        try:
            from rdkit.Chem import Descriptors3D
            q = query3d
            r = ref3d
            qd = [Descriptors3D.NPR1(q), Descriptors3D.NPR2(q)]
            rd = [Descriptors3D.NPR1(r), Descriptors3D.NPR2(r)]
            dist = ((qd[0] - rd[0]) ** 2 + (qd[1] - rd[1]) ** 2) ** 0.5
            return max(0.0, 1.0 - dist)
        except Exception:
            return 0.0


def main():
    # Pre-embed reference ligands once (dedupe by SMILES)
    ref_cache = {}
    for name, smi, target, tclass, uniprot, evidence, note in REFERENCE_LIGANDS:
        if smi not in ref_cache:
            m2 = Chem.MolFromSmiles(smi)
            if m2 is None:
                continue
            fp = morgan_fp(m2)
            m3 = embed_3d(m2)
            ref_cache[smi] = {"mol2d": m2, "fp": fp, "mol3d": m3}

    all_results = {}

    for qname, qsmi in QUERIES.items():
        qmol2d = Chem.MolFromSmiles(qsmi)
        qmol2d_clean = Chem.Mol(qmol2d)
        AllChem.Compute2DCoords(qmol2d_clean)
        qfp = morgan_fp(qmol2d)
        qmol3d = embed_3d(qmol2d)

        # --- Save 2D image ---
        drawer = rdMolDraw2D.MolDraw2DCairo(500, 400)
        drawer.DrawMolecule(qmol2d_clean)
        drawer.FinishDrawing()
        png_path = os.path.join(OUTDIR_STRUCT, f"{qname.replace(' ', '_')}_2d.png")
        with open(png_path, "wb") as f:
            f.write(drawer.GetDrawingText())

        # --- Save 3D structures (SDF with Hs, and molblock string for viewer) ---
        sdf_path = os.path.join(OUTDIR_STRUCT, f"{qname.replace(' ', '_')}_3d.sdf")
        writer = Chem.SDWriter(sdf_path)
        writer.write(qmol3d)
        writer.close()
        molblock_3d = Chem.MolToMolBlock(qmol3d)

        # --- descriptors ---
        desc = compute_descriptors(qmol2d)

        # --- similarity scan against reference library ---
        per_target_best = {}  # target -> best record
        for name, smi, target, tclass, uniprot, evidence, note in REFERENCE_LIGANDS:
            if smi not in ref_cache:
                continue
            ref = ref_cache[smi]
            sim2d = TanimotoSimilarity(qfp, ref["fp"])
            sim3d = shape_similarity(qmol3d, ref["mol3d"])
            combined = 0.5 * sim2d + 0.5 * sim3d
            rec = {
                "target": target, "target_class": tclass, "uniprot": uniprot,
                "ref_ligand": name, "note": note, "evidence": evidence,
                "sim2d": round(sim2d, 3), "sim3d": round(sim3d, 3),
                "combined": round(combined, 3),
            }
            if target not in per_target_best or combined > per_target_best[target]["combined"]:
                per_target_best[target] = rec

        ranked = sorted(per_target_best.values(), key=lambda r: r["combined"], reverse=True)

        all_results[qname] = {
            "smiles": qsmi,
            "descriptors": desc,
            "png": png_path,
            "sdf": sdf_path,
            "molblock_3d": molblock_3d,
            "targets": ranked,
        }
        print(f"\n=== {qname} ===")
        for r in ranked:
            print(f"  {r['combined']:.3f}  (2D {r['sim2d']:.2f} / 3D {r['sim3d']:.2f})  "
                  f"{r['target']}  [{r['target_class']}]  via {r['ref_ligand']}")

    with open("all_results.json", "w") as f:
        json.dump(all_results, f, indent=2)

    return all_results


if __name__ == "__main__":
    main()
