from pathlib import Path
import csv
import json
from datetime import datetime

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, rdMolDescriptors, QED


PROJECT_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_DIR / "data"
OUTPUT_DIR = DATA_DIR / "adme_prediction"

SMILES_COLUMNS = [
    "canonical_smiles",
    "Canonical_SMILES",
    "SMILES",
    "smiles",
    "Original_SMILES",
]


def find_smiles_column(headers):
    lookup = {h.strip().lower(): h for h in headers if h}

    for candidate in SMILES_COLUMNS:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]

    return None


def discover_datasets():
    datasets = []

    for file_path in DATA_DIR.rglob("*.csv"):
        if OUTPUT_DIR in file_path.parents:
            continue

        try:
            with file_path.open(
                "r", encoding="utf-8-sig", newline=""
            ) as handle:
                reader = csv.DictReader(handle)

                if not reader.fieldnames:
                    continue

                smiles_column = find_smiles_column(reader.fieldnames)

                if smiles_column:
                    datasets.append((file_path, smiles_column))

        except (OSError, UnicodeDecodeError, csv.Error):
            continue

    return datasets


def select_datasets(datasets):
    print("\nAvailable compound datasets:\n")

    for index, (file_path, smiles_column) in enumerate(datasets, start=1):
        print(f"{index}. {file_path.relative_to(PROJECT_DIR)}")
        print(f"   SMILES column: {smiles_column}")

    print("\nSelection options:")
    print("  1       = Select dataset 1")
    print("  1,2,3   = Select multiple datasets")
    print("  all     = Select all datasets")

    while True:
        choice = input("\nEnter your selection: ").strip().lower()

        if choice == "all":
            return datasets

        try:
            numbers = [int(x.strip()) for x in choice.split(",")]

            if not numbers:
                raise ValueError

            if len(numbers) != len(set(numbers)):
                print("Duplicate dataset numbers entered. Try again.")
                continue

            if any(number < 1 or number > len(datasets)
                   for number in numbers):
                print("One or more numbers are out of range.")
                continue

            return [datasets[number - 1] for number in numbers]

        except ValueError:
            print("Invalid input. Enter numbers such as 1,2,3 or all.")


def calculate_properties(smiles):
    molecule = Chem.MolFromSmiles(smiles)

    if molecule is None:
        return None

    canonical_smiles = Chem.MolToSmiles(molecule)

    molecular_weight = Descriptors.MolWt(molecule)
    logp = Crippen.MolLogP(molecule)
    tpsa = rdMolDescriptors.CalcTPSA(molecule)
    hbd = Lipinski.NumHDonors(molecule)
    hba = Lipinski.NumHAcceptors(molecule)
    rotatable_bonds = Lipinski.NumRotatableBonds(molecule)
    aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(molecule)
    heavy_atoms = molecule.GetNumHeavyAtoms()
    fraction_csp3 = rdMolDescriptors.CalcFractionCSP3(molecule)
    qed_score = QED.qed(molecule)

    lipinski_violations = sum([
        molecular_weight > 500,
        logp > 5,
        hbd > 5,
        hba > 10
    ])

    lipinski_pass = lipinski_violations <= 1

    veber_pass = (
        rotatable_bonds <= 10
        and tpsa <= 140
    )

    oral_property_screen = (
        molecular_weight <= 500
        and logp <= 5
        and hbd <= 5
        and hba <= 10
        and rotatable_bonds <= 10
        and tpsa <= 140
    )

    if tpsa <= 90 and molecular_weight <= 450 and logp >= 0:
        bbb_hint = "Physicochemical properties may be compatible"
    else:
        bbb_hint = "Physicochemical properties may be less compatible"

    return {
        "Canonical_SMILES": canonical_smiles,
        "Molecular_Weight": round(molecular_weight, 3),
        "LogP": round(logp, 3),
        "TPSA": round(tpsa, 3),
        "H_Bond_Donors": hbd,
        "H_Bond_Acceptors": hba,
        "Rotatable_Bonds": rotatable_bonds,
        "Aromatic_Rings": aromatic_rings,
        "Heavy_Atoms": heavy_atoms,
        "Fraction_CSP3": round(fraction_csp3, 3),
        "QED": round(qed_score, 3),
        "Lipinski_Violations": lipinski_violations,
        "Lipinski_Pass": lipinski_pass,
        "Veber_Pass": veber_pass,
        "Oral_Property_Screen": oral_property_screen,
        "BBB_Physicochemical_Hint": bbb_hint,
        "CYP450_Prediction": "Not predicted",
        "Metabolic_Stability": "Not predicted",
        "Clearance_Prediction": "Not predicted",
        "Toxicity_Prediction": "Not predicted"
    }


def get_compound_name(row):
    for column in [
        "Molecule_Name",
        "Compound_Name",
        "Name",
        "name",
        "Title"
    ]:
        if row.get(column):
            return row[column]

    return ""


def get_compound_id(row):
    for column in [
        "CID",
        "PubChem_CID",
        "Molecule_ID",
        "Compound_ID"
    ]:
        if row.get(column):
            return row[column]

    return ""


def main():
    print("\n======================================")
    print("       GENERAL ADME SCREENING")
    print("======================================")

    if not DATA_DIR.exists():
        print("Data directory not found.")
        return

    datasets = discover_datasets()

    if not datasets:
        print("No CSV files with recognized SMILES columns found.")
        return

    selected_datasets = select_datasets(datasets)

    results = []
    seen_smiles = set()

    total_rows = 0
    invalid_rows = 0
    duplicate_rows = 0
    dataset_summary = []

    for file_path, smiles_column in selected_datasets:

        print(f"\nProcessing: {file_path.name}")

        dataset_rows = 0
        dataset_valid = 0

        try:
            with file_path.open(
                "r", encoding="utf-8-sig", newline=""
            ) as handle:

                reader = csv.DictReader(handle)

                for row in reader:
                    total_rows += 1
                    dataset_rows += 1

                    smiles = (row.get(smiles_column) or "").strip()

                    if not smiles:
                        invalid_rows += 1
                        continue

                    properties = calculate_properties(smiles)

                    if properties is None:
                        invalid_rows += 1
                        continue

                    canonical = properties["Canonical_SMILES"]

                    if canonical in seen_smiles:
                        duplicate_rows += 1
                        continue

                    seen_smiles.add(canonical)

                    properties["Compound_Name"] = get_compound_name(row)
                    properties["Compound_ID"] = get_compound_id(row)
                    properties["Source_Dataset"] = str(
                        file_path.relative_to(PROJECT_DIR)
                    )

                    results.append(properties)
                    dataset_valid += 1

            dataset_summary.append({
                "dataset": str(file_path.relative_to(PROJECT_DIR)),
                "input_rows": dataset_rows,
                "new_unique_compounds": dataset_valid
            })

        except (OSError, UnicodeDecodeError, csv.Error) as error:
            print(f"Could not read {file_path.name}: {error}")

    if not results:
        print("\nNo valid unique compounds found.")
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    csv_path = OUTPUT_DIR / "adme_screening_results.csv"
    json_path = OUTPUT_DIR / "adme_screening_report.json"

    fieldnames = list(results[0].keys())

    with csv_path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:

        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    lipinski_count = sum(r["Lipinski_Pass"] for r in results)
    veber_count = sum(r["Veber_Pass"] for r in results)
    oral_count = sum(r["Oral_Property_Screen"] for r in results)

    report = {
        "module": "General ADME physicochemical screening",
        "created": datetime.now().astimezone().isoformat(),
        "selected_dataset_count": len(selected_datasets),
        "datasets": dataset_summary,
        "total_input_rows": total_rows,
        "valid_unique_compounds": len(results),
        "invalid_or_empty_smiles_rows": invalid_rows,
        "duplicate_compounds_removed": duplicate_rows,
        "lipinski_pass_count": lipinski_count,
        "veber_pass_count": veber_count,
        "oral_property_screen_pass_count": oral_count,
        "limitations": [
            "This module calculates molecular descriptors and applies rule-based filters.",
            "These results are not experimental ADME measurements.",
            "CYP450 activity, metabolic stability, clearance and toxicity are not predicted.",
            "The BBB result is only a physicochemical hint, not proof of brain penetration.",
            "QED is a drug-likeness score, not a prediction of binding or biological activity."
        ],
        "output_csv": str(csv_path.relative_to(PROJECT_DIR)),
        "results": results
    }

    with json_path.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=4)

    print("\n========== ADME SCREENING COMPLETE ==========")
    print(f"Datasets processed: {len(selected_datasets)}")
    print(f"Total input rows: {total_rows}")
    print(f"Valid unique compounds: {len(results)}")
    print(f"Invalid SMILES rows: {invalid_rows}")
    print(f"Duplicates removed: {duplicate_rows}")
    print(f"Lipinski pass: {lipinski_count}")
    print(f"Veber pass: {veber_count}")
    print(f"Oral property screen pass: {oral_count}")

    print("\nSaved files:")
    print(csv_path)
    print(json_path)


if __name__ == "__main__":
    main()
