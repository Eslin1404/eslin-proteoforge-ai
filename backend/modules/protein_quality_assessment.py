import os
import json
import csv
import math
import warnings
from datetime import datetime

from Bio.PDB import PDBParser, MMCIFParser, PPBuilder
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial import cKDTree


# ============================================================
# PROTEIN QUALITY ASSESSMENT
# ============================================================

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

RESULTS_DIR = os.path.join(
    PROJECT_ROOT,
    "results"
)

OUTPUT_DIR = os.path.join(
    RESULTS_DIR,
    "protein_quality_assessment"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)


# ============================================================
# 1. FIND AVAILABLE STRUCTURES
# ============================================================

def find_structures():

    structures = []

    for root, dirs, files in os.walk(RESULTS_DIR):

        dirs[:] = [
            d for d in dirs
            if d != "protein_quality_assessment"
        ]

        for filename in files:

            extension = os.path.splitext(filename)[1].lower()

            if extension in [".pdb", ".cif", ".mmcif"]:

                if filename.lower().endswith((".pdbqt",)):

                    continue

                full_path = os.path.join(root, filename)

                if os.path.getsize(full_path) > 0:
                    structures.append(full_path)

    return sorted(set(structures))


def select_structure():

    structures = find_structures()

    if not structures:

        print("\nNo PDB or CIF structures found in results/.")
        return None

    print("\nAVAILABLE PROTEIN STRUCTURES")
    print("=" * 65)

    for index, path in enumerate(structures, start=1):

        relative_path = os.path.relpath(path, PROJECT_ROOT)

        print(f"{index}. {relative_path}")

    print("\n0. Enter a structure path manually")

    while True:

        choice = input("\nSelect structure: ").strip()

        if choice == "0":

            path = input("Enter complete structure path: ").strip()

            path = os.path.expanduser(path)

            if os.path.isfile(path):
                return os.path.abspath(path)

            print("File not found.")
            continue

        try:

            number = int(choice)

            if 1 <= number <= len(structures):
                return structures[number - 1]

        except ValueError:
            pass

        print("Invalid selection. Try again.")


# ============================================================
# 2. LOAD STRUCTURE
# ============================================================

def load_structure(filename):

    extension = os.path.splitext(filename)[1].lower()

    parser = PDBParser(QUIET=True) if extension == ".pdb" else MMCIFParser(
        QUIET=True
    )

    with warnings.catch_warnings():

        warnings.simplefilter("ignore")

        structure = parser.get_structure(
            "protein",
            filename
        )

    return structure


# ============================================================
# 3. SELECT CHAINS
# ============================================================

def select_chains(structure):

    available = []

    for chain in structure[0]:

        protein_residues = [
            residue for residue in chain
            if is_aa(residue, standard=False)
        ]

        if protein_residues:
            available.append(chain.id)

    if not available:

        raise ValueError("No protein chains found.")

    print("\nAVAILABLE PROTEIN CHAINS:")

    for chain_id in available:
        print(chain_id, end="  ")

    print("\n")

    print("Enter chain IDs separated by commas.")
    print("Press Enter to analyze all protein chains.")

    choice = input("Chain selection: ").strip()

    if not choice:
        return available

    selected = [
        item.strip()
        for item in choice.split(",")
        if item.strip()
    ]

    missing = [
        chain for chain in selected
        if chain not in available
    ]

    if missing:

        raise ValueError(
            f"Invalid chain selection: {missing}"
        )

    return selected


# ============================================================
# 4. COLLECT PROTEIN RESIDUES AND ATOMS
# ============================================================

def collect_protein_data(structure, selected_chains):

    residues = []
    atoms = []

    for model in structure:

        for chain in model:

            if chain.id not in selected_chains:
                continue

            for residue in chain:

                if not is_aa(residue, standard=False):
                    continue

                residues.append({
                    "model": model.id,
                    "chain": chain.id,
                    "residue": residue,
                    "residue_name": residue.resname,
                    "residue_number": residue.id[1],
                    "insertion_code": residue.id[2]
                })

                for atom in residue:

                    if atom.element.upper() in ["H", "D"]:
                        continue

                    atoms.append({
                        "model": model.id,
                        "chain": chain.id,
                        "residue_number": residue.id[1],
                        "residue_name": residue.resname,
                        "atom_name": atom.name,
                        "element": atom.element,
                        "coordinate": atom.coord
                    })

    return residues, atoms


# ============================================================
# 5. BASIC STRUCTURE STATISTICS
# ============================================================

def calculate_basic_statistics(residues, atoms):

    residue_count = len(residues)
    heavy_atom_count = len(atoms)

    backbone_names = ["N", "CA", "C", "O"]

    incomplete_backbone = []

    for item in residues:

        residue = item["residue"]

        missing = [
            atom for atom in backbone_names
            if atom not in residue
        ]

        if missing:

            incomplete_backbone.append({
                "chain": item["chain"],
                "residue": item["residue_number"],
                "residue_name": item["residue_name"],
                "missing_atoms": ",".join(missing)
            })

    return {
        "protein_residue_count": residue_count,
        "heavy_atom_count": heavy_atom_count,
        "incomplete_backbone_count": len(incomplete_backbone),
        "incomplete_backbone_residues": incomplete_backbone
    }


# ============================================================
# 6. CA DISTANCE ANALYSIS
# ============================================================

def calculate_ca_distances(residues):

    results = []

    grouped = {}

    for item in residues:

        key = (item["model"], item["chain"])

        grouped.setdefault(key, []).append(item)

    for key, chain_residues in grouped.items():

        for first, second in zip(
            chain_residues,
            chain_residues[1:]
        ):

            first_residue = first["residue"]
            second_residue = second["residue"]

            if "CA" not in first_residue:
                continue

            if "CA" not in second_residue:
                continue

            distance = float(
                first_residue["CA"] - second_residue["CA"]
            )

            first_number = first["residue_number"]
            second_number = second["residue_number"]

            consecutive = (
                second_number - first_number == 1
            )

            results.append({
                "chain": first["chain"],
                "residue_1": first_number,
                "residue_2": second_number,
                "ca_distance_angstrom": round(distance, 3),
                "consecutive_numbering": consecutive,
                "possible_distance_issue": (
                    consecutive and (
                        distance < 3.2 or distance > 4.5
                    )
                )
            })

    return results


# ============================================================
# 7. STERIC CLASH ANALYSIS
# ============================================================

def calculate_clashes(atoms, cutoff=2.0):

    if len(atoms) < 2:
        return []

    coordinates = [
        atom["coordinate"]
        for atom in atoms
    ]

    tree = cKDTree(coordinates)

    pairs = tree.query_pairs(
        r=cutoff,
        output_type="set"
    )

    clashes = []

    for first_index, second_index in pairs:

        first = atoms[first_index]
        second = atoms[second_index]

        # Ignore atoms from the same residue.
        if (
            first["model"] == second["model"]
            and first["chain"] == second["chain"]
            and first["residue_number"] == second["residue_number"]
        ):
            continue

        # Ignore adjacent residues in the same chain.
        if (
            first["model"] == second["model"]
            and first["chain"] == second["chain"]
            and abs(
                first["residue_number"] -
                second["residue_number"]
            ) <= 1
        ):
            continue

        distance = float(
            math.dist(
                first["coordinate"],
                second["coordinate"]
            )
        )

        clashes.append({
            "chain_1": first["chain"],
            "residue_1": first["residue_number"],
            "atom_1": first["atom_name"],
            "chain_2": second["chain"],
            "residue_2": second["residue_number"],
            "atom_2": second["atom_name"],
            "distance_angstrom": round(distance, 3)
        })

    return clashes


# ============================================================
# 8. RAMACHANDRAN ANGLE ANALYSIS
# ============================================================

def calculate_ramachandran(structure, selected_chains):

    results = []

    builder = PPBuilder()

    for model in structure:

        for chain in model:

            if chain.id not in selected_chains:
                continue

            peptides = builder.build_peptides(
                chain,
                aa_only=False
            )

            for peptide in peptides:

                phi_psi_values = peptide.get_phi_psi_list()

                peptide_residues = list(peptide)

                for residue, angles in zip(
                    peptide_residues,
                    phi_psi_values
                ):

                    phi, psi = angles

                    if phi is None or psi is None:
                        continue

                    results.append({
                        "chain": chain.id,
                        "residue": residue.id[1],
                        "residue_name": residue.resname,
                        "phi_degrees": round(
                            math.degrees(phi), 2
                        ),
                        "psi_degrees": round(
                            math.degrees(psi), 2
                        )
                    })

    return results


# ============================================================
# 9. ALPHAFOLD CONFIDENCE ANALYSIS
# ============================================================

def calculate_confidence(residues, source):

    if source != "alphafold":
        return {
            "confidence_analysis": (
                "Not calculated: input was not identified "
                "as an AlphaFold model."
            )
        }

    values = []

    for item in residues:

        residue = item["residue"]

        if "CA" not in residue:
            continue

        values.append(
            float(residue["CA"].bfactor)
        )

    if not values:

        return {
            "confidence_analysis": "No C-alpha confidence values available."
        }

    mean_value = sum(values) / len(values)

    return {
        "mean_ca_bfactor_plddt": round(mean_value, 2),
        "high_confidence_residues": sum(
            value >= 90 for value in values
        ),
        "confident_residues": sum(
            70 <= value < 90 for value in values
        ),
        "low_confidence_residues": sum(
            value < 70 for value in values
        ),
        "interpretation": (
            "AlphaFold confidence estimate based on C-alpha "
            "B-factor values. Confirm that the file contains "
            "AlphaFold pLDDT values before interpreting them."
        )
    }


# ============================================================
# 10. SAVE CSV REPORT
# ============================================================

def save_csv(filename, records):

    if not records:
        return

    with open(
        filename,
        "w",
        newline=""
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(records[0].keys())
        )

        writer.writeheader()
        writer.writerows(records)


# ============================================================
# 11. MAIN PROGRAM
# ============================================================

def main():

    print("\n==============================================")
    print("       PROTEIN QUALITY ASSESSMENT")
    print("==============================================")

    structure_file = select_structure()

    if structure_file is None:
        return

    print("\nSelected structure:")
    print(structure_file)

    structure = load_structure(structure_file)

    selected_chains = select_chains(structure)

    print("\nSelected chains:", selected_chains)

    print("\nSelect structure source:")
    print("1. AlphaFold")
    print("2. Experimental structure")
    print("3. Other / Unknown")

    source_choice = input("Enter choice: ").strip()

    source_mapping = {
        "1": "alphafold",
        "2": "experimental",
        "3": "other"
    }

    if source_choice not in source_mapping:
        raise ValueError("Invalid source selection.")

    source = source_mapping[source_choice]

    print("\nAnalyzing protein structure...")

    residues, atoms = collect_protein_data(
        structure,
        selected_chains
    )

    if not residues:
        raise ValueError("No protein residues selected.")

    basic = calculate_basic_statistics(
        residues,
        atoms
    )

    ca_distances = calculate_ca_distances(
        residues
    )

    clashes = calculate_clashes(
        atoms
    )

    ramachandran = calculate_ramachandran(
        structure,
        selected_chains
    )

    confidence = calculate_confidence(
        residues,
        source
    )

    distance_issues = [
        item for item in ca_distances
        if item["possible_distance_issue"]
    ]

    report = {
        "analysis_date": datetime.now().isoformat(),
        "structure_file": os.path.abspath(structure_file),
        "structure_source": source,
        "selected_chains": selected_chains,
        "basic_statistics": basic,
        "ca_distance_analysis": {
            "number_of_pairs": len(ca_distances),
            "possible_distance_issues": len(distance_issues)
        },
        "steric_clash_analysis": {
            "cutoff_angstrom": 2.0,
            "clash_pair_count": len(clashes),
            "note": (
                "This is a simple geometric screen, not a "
                "validated all-atom clashscore."
            )
        },
        "ramachandran_analysis": {
            "residues_with_angles": len(ramachandran),
            "note": (
                "Phi and psi angles are reported. No validated "
                "favored/outlier classification is performed."
            )
        },
        "confidence_analysis": confidence
    }

    base_name = os.path.splitext(
        os.path.basename(structure_file)
    )[0]

    output_prefix = os.path.join(
        OUTPUT_DIR,
        base_name + "_quality"
    )

    json_file = output_prefix + ".json"

    with open(json_file, "w") as file:

        json.dump(
            report,
            file,
            indent=4
        )

    save_csv(
        output_prefix + "_ca_distances.csv",
        ca_distances
    )

    save_csv(
        output_prefix + "_steric_clashes.csv",
        clashes
    )

    save_csv(
        output_prefix + "_ramachandran.csv",
        ramachandran
    )

    save_csv(
        output_prefix + "_incomplete_backbone.csv",
        basic["incomplete_backbone_residues"]
    )

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print("\n==============================================")
    print("       QUALITY ASSESSMENT SUMMARY")
    print("==============================================")

    print("Protein residues:", basic["protein_residue_count"])
    print("Heavy atoms:", basic["heavy_atom_count"])

    print(
        "Incomplete backbone residues:",
        basic["incomplete_backbone_count"]
    )

    print(
        "Potential C-alpha distance issues:",
        len(distance_issues)
    )

    print("Potential steric clashes:", len(clashes))

    print(
        "Residues with Ramachandran angles:",
        len(ramachandran)
    )

    if source == "alphafold":

        print(
            "Mean C-alpha pLDDT:",
            confidence.get("mean_ca_bfactor_plddt", "Unavailable")
        )

    print("\nReports saved in:")
    print(OUTPUT_DIR)

    print("\nJSON report:")
    print(json_file)

    print("\nAssessment completed.")


if __name__ == "__main__":
    main()
