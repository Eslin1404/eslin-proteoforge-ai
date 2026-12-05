# ==================================================
# MODULE 6: LIGAND PREPARATION
# YB-1 AI Drug Discovery
# ==================================================

import os
import shutil
import subprocess
import pandas as pd

from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem


# ==================================================
# 1. PROJECT PATHS
# ==================================================

PROJECT_DIR = Path(__file__).resolve().parents[2]

INPUT_CSV = PROJECT_DIR / "data/cleaned_compounds/cleaned_compounds.csv"

OUTPUT_DIR = PROJECT_DIR / "data/prepared_ligands"

SDF_DIR = OUTPUT_DIR / "optimized_sdf"
PDBQT_DIR = OUTPUT_DIR / "pdbqt"

SDF_DIR.mkdir(parents=True, exist_ok=True)
PDBQT_DIR.mkdir(parents=True, exist_ok=True)


# ==================================================
# 2. MEEKO LOCATION
# ==================================================

import sys

MEEKO_SCRIPT = shutil.which("mk_prepare_ligand.py")

if MEEKO_SCRIPT is None:
    MEEKO_SCRIPT = str(
        Path(sys.executable).parent / "mk_prepare_ligand.py"
    )

if not Path(MEEKO_SCRIPT).exists():
    raise FileNotFoundError(
        "Meeko ligand preparation tool not found. "
        "Please install Meeko in your Python environment."
    )

print("\n======================================")
print("YB-1 LIGAND PREPARATION")
print("======================================")


# ==================================================
# 3. LOAD COMPOUND DATA
# ==================================================

def load_compounds():

    if not INPUT_CSV.exists():
        raise FileNotFoundError(INPUT_CSV)

    df = pd.read_csv(INPUT_CSV)

    print("\nCompounds loaded:", len(df))

    return df


# ==================================================
# 4. LOAD ORIGINAL SDF
# ==================================================

def load_molecule(sdf_file):

    sdf_path = Path(str(sdf_file))

    if not sdf_path.is_absolute():
        sdf_path = PROJECT_DIR / sdf_path

    if not sdf_path.exists():
        raise FileNotFoundError(sdf_path)

    supplier = Chem.SDMolSupplier(
        str(sdf_path),
        removeHs=False
    )

    mol = next(
        (m for m in supplier if m is not None),
        None
    )

    if mol is None:
        raise ValueError("Unable to read molecule: " + str(sdf_path))

    # Recover stereochemistry from original 3D coordinates
    if mol.GetNumConformers() > 0:
        Chem.AssignStereochemistryFrom3D(
            mol,
            replaceExistingTags=True
        )

    # Remove explicit hydrogens before rebuilding them
    mol = Chem.RemoveHs(mol)

    Chem.SanitizeMol(mol)

    Chem.AssignStereochemistry(
        mol,
        cleanIt=True,
        force=True
    )

    return mol


# ==================================================
# 5. GENERATE 3D STRUCTURE
# ==================================================

def generate_3d_structure(mol):

    # Add hydrogens
    mol = Chem.AddHs(mol)

    # Generate 3D coordinates if missing
    if mol.GetNumConformers() == 0:

        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = 42

        result = AllChem.EmbedMolecule(
            mol,
            parameters
        )

        if result != 0:
            raise RuntimeError("3D coordinate generation failed")

    return mol


# ==================================================
# 6. OPTIMIZE MOLECULAR GEOMETRY
# ==================================================

def optimize_molecule(mol):

    properties = AllChem.MMFFGetMoleculeProperties(mol)

    if properties is not None:

        result = AllChem.MMFFOptimizeMolecule(
            mol,
            maxIters=1000
        )

        print("MMFF optimization result:", result)

    else:

        print("MMFF unavailable. Trying UFF.")

        result = AllChem.UFFOptimizeMolecule(
            mol,
            maxIters=1000
        )

        print("UFF optimization result:", result)

    return mol


# ==================================================
# 7. SAVE OPTIMIZED SDF
# ==================================================

def save_sdf(mol, cid):

    output_file = SDF_DIR / f"CID_{cid}_optimized.sdf"

    writer = Chem.SDWriter(str(output_file))

    writer.write(mol)

    writer.close()

    print("Optimized SDF saved:", output_file)

    return output_file


# ==================================================
# 8. CONVERT SDF TO PDBQT
# ==================================================

def convert_to_pdbqt(sdf_file, cid):

    if not MEEKO_SCRIPT or not Path(MEEKO_SCRIPT).exists():

        print("\nWARNING: Meeko executable not found.")
        print("SDF saved, but PDBQT conversion skipped.")

        return None

    output_file = PDBQT_DIR / f"CID_{cid}.pdbqt"

    command = [
        str(MEEKO_SCRIPT),
        "-i",
        str(sdf_file),
        "-o",
        str(output_file)
    ]

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    if result.returncode != 0:

        print("Meeko conversion failed:")
        print(result.stderr)

        return None

    if not output_file.exists() or output_file.stat().st_size == 0:
        print("PDBQT output is empty.")
        return None

    print("PDBQT saved:", output_file)

    return output_file


# ==================================================
# 9. MAIN LIGAND PREPARATION
# ==================================================

def prepare_ligands():

    df = load_compounds()

    results = []

    for _, row in df.iterrows():

        cid = int(row["CID"])

        print("\n----------------------------------")
        print("Preparing CID:", cid)
        print("Compound:", row["Original_IUPACName"])
        print("----------------------------------")

        try:

            mol = load_molecule(
                row["Original_SDF_File"]
            )

            # Generate and optimize 3D structure
            mol = generate_3d_structure(mol)

            mol = optimize_molecule(mol)

            # Save optimized SDF
            sdf_file = save_sdf(mol, cid)

            # Convert using Meeko
            pdbqt_file = convert_to_pdbqt(
                sdf_file,
                cid
            )

            results.append({
                "CID": cid,
                "Compound": row["Original_IUPACName"],
                "Status": "SUCCESS",
                "SDF_File": str(sdf_file),
                "PDBQT_File": (
                    str(pdbqt_file) if pdbqt_file else "Not generated"
                )
            })

        except Exception as error:

            print("ERROR:", error)

            results.append({
                "CID": cid,
                "Compound": row["Original_IUPACName"],
                "Status": "FAILED",
                "SDF_File": "",
                "PDBQT_File": "",
                "Error": str(error)
            })

    # Save preparation report
    report = pd.DataFrame(results)

    report_file = OUTPUT_DIR / "ligand_preparation_report.csv"

    report.to_csv(report_file, index=False)

    print("\n======================================")
    print("LIGAND PREPARATION FINISHED")
    print("======================================")

    print(report.to_string(index=False))

    print("\nReport saved:", report_file)


# ==================================================
# 10. EXECUTION
# ==================================================

if __name__ == "__main__":

    prepare_ligands()
