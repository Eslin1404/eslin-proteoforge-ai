# ============================================
# compound_cleaner.py
# Compound cleaning and standardization
# ============================================

import os
import pandas as pd
import requests

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize


# ============================================
# 1. CONFIGURATION
# ============================================

INPUT_CSV = "data/raw_compounds/pubchem_compounds.csv"

OUTPUT_DIR = "data/cleaned_compounds"

OUTPUT_CSV = os.path.join(
    OUTPUT_DIR,
    "cleaned_compounds.csv"
)

OUTPUT_SDF = os.path.join(
    OUTPUT_DIR,
    "cleaned_compounds.sdf"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)


# ============================================
# 2. INITIALIZE STANDARDIZATION TOOLS
# ============================================

uncharger = rdMolStandardize.Uncharger()

tautomer_enumerator = (
    rdMolStandardize.TautomerEnumerator()
)


# ============================================
# 3. STANDARDIZE MOLECULE
# ============================================

def standardize_molecule(molecule):

    try:

        # Basic chemical cleanup
        molecule = rdMolStandardize.Cleanup(molecule)

        # Keep the largest molecular fragment.
        # This removes disconnected counterions.
        molecule = (
            rdMolStandardize.FragmentParent(molecule)
        )

        # Normalize formal charges where possible
        molecule = uncharger.uncharge(molecule)

        # Select a canonical tautomer
        molecule = tautomer_enumerator.Canonicalize(
            molecule
        )

        # Sanitize the final structure
        Chem.SanitizeMol(molecule)

        return molecule

    except Exception as error:

        print("Standardization failed:", error)

        return None


# ============================================
# 4. LOAD COMPOUND DATABASE
# ============================================

def load_compound_data():

    if not os.path.exists(INPUT_CSV):

        raise FileNotFoundError(
            f"Input file not found: {INPUT_CSV}"
        )

    dataframe = pd.read_csv(INPUT_CSV)

    print("\nInput compounds:", len(dataframe))

    return dataframe


# ============================================
# 5. PROCESS COMPOUNDS
# ============================================

def clean_compounds():

    dataframe = load_compound_data()

    cleaned_records = []

    seen_inchikeys = set()

    valid_count = 0
    invalid_count = 0
    duplicate_count = 0

    writer = Chem.SDWriter(OUTPUT_SDF)

    for _, row in dataframe.iterrows():

        cid = row.get("CID")

        sdf_path = row.get("SDF_File")

        print(f"\nProcessing CID: {cid}")

        # Check SDF file
        if pd.isna(sdf_path) or not os.path.exists(sdf_path):

            print("SDF missing. Downloading from PubChem...")

            sdf_dir = os.path.join("data", "raw_compounds", "sdf")
            os.makedirs(sdf_dir, exist_ok=True)
            sdf_path = os.path.join(sdf_dir, f"CID_{int(cid)}.sdf")

            try:
                url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{int(cid)}/SDF"
                response = requests.get(url, timeout=60)
                response.raise_for_status()

                if "$$$$" not in response.text:
                    raise ValueError("PubChem returned an invalid SDF file.")

                with open(sdf_path, "w", encoding="utf-8") as sdf_file:
                    sdf_file.write(response.text)

                print("SDF downloaded successfully:", sdf_path)

            except Exception as error:
                print("SDF download failed:", error)
                invalid_count += 1
                continue

        # Load molecular structure
        supplier = Chem.SDMolSupplier(
            sdf_path,
            removeHs=False
        )

        molecule = supplier[0] if len(supplier) > 0 else None

        if molecule is None:

            print("Invalid molecular structure.")

            invalid_count += 1

            continue

        # Standardize structure
        molecule = standardize_molecule(molecule)

        if molecule is None:

            print("Could not standardize molecule.")

            invalid_count += 1

            continue

        # Generate canonical identifiers
        canonical_smiles = Chem.MolToSmiles(
            molecule,
            canonical=True,
            isomericSmiles=True
        )

        inchikey = Chem.MolToInchiKey(molecule)

        if not inchikey:

            print("Could not generate InChIKey.")

            invalid_count += 1

            continue

        # Detect duplicates
        if inchikey in seen_inchikeys:

            print("Duplicate compound detected.")

            duplicate_count += 1

            continue

        seen_inchikeys.add(inchikey)

        # Calculate standardized properties
        molecular_formula = (
            rdMolDescriptors.CalcMolFormula(molecule)
        )

        molecular_weight = (
            rdMolDescriptors.CalcExactMolWt(molecule)
        )

        # Store compound information
        record = {

            "CID": cid,

            "Search_Term": row.get("Search_Term"),

            "Original_IUPACName": row.get("IUPACName"),

            "Original_InChIKey": row.get("InChIKey"),

            "Standardized_InChIKey": inchikey,

            "Standardized_SMILES": canonical_smiles,

            "MolecularFormula": molecular_formula,

            "MolecularWeight": molecular_weight,

            "Original_SDF_File": sdf_path

        }

        cleaned_records.append(record)

        # Add information to cleaned SDF
        molecule.SetProp("PubChem_CID", str(cid))

        molecule.SetProp(
            "Standardized_SMILES",
            canonical_smiles
        )

        molecule.SetProp(
            "Standardized_InChIKey",
            inchikey
        )

        molecule.SetProp(
            "MolecularFormula",
            molecular_formula
        )

        writer.write(molecule)

        valid_count += 1

        print("Standardization successful.")

    writer.close()

    # ========================================
    # 6. SAVE CLEANED DATABASE
    # ========================================

    if not cleaned_records:

        print("\nNo valid compounds were obtained.")

        return

    cleaned_dataframe = pd.DataFrame(
        cleaned_records
    )

    cleaned_dataframe.to_csv(
        OUTPUT_CSV,
        index=False
    )

    # ========================================
    # 7. DISPLAY SUMMARY
    # ========================================

    print("\n====================================")

    print("COMPOUND CLEANING COMPLETED")

    print("====================================")

    print("Input compounds:", len(dataframe))

    print("Valid compounds:", valid_count)

    print("Invalid compounds:", invalid_count)

    print("Duplicates removed:", duplicate_count)

    print("Final cleaned compounds:", len(cleaned_dataframe))

    print("\nCSV output:", OUTPUT_CSV)

    print("SDF output:", OUTPUT_SDF)


# ============================================
# 8. PROGRAM ENTRY POINT
# ============================================

if __name__ == "__main__":

    clean_compounds()
