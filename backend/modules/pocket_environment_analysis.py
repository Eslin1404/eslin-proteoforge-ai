import csv
import re
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial import cKDTree


# ==========================================
# PROJECT DIRECTORY
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent


# ==========================================
# USER INPUT
# ==========================================

print("\n==========================================")
print("       POCKET ENVIRONMENT ANALYSIS")
print("==========================================")

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")

pocket_number = input("Enter pocket number: ").strip()

if not pocket_number.isdigit() or int(pocket_number) < 1:
    raise ValueError("Enter a valid positive pocket number.")

pocket_number = int(pocket_number)

distance_input = input(
    "Enter distance cutoff in Angstroms (default 5.0): "
).strip()

if distance_input:
    cutoff = float(distance_input)
else:
    cutoff = 5.0

if cutoff <= 0:
    raise ValueError("Distance cutoff must be greater than zero.")


# ==========================================
# INPUT FILES
# ==========================================

protein_file = (
    BASE_DIR
    / "output"
    / pdb_id
    / f"{pdb_id}_final.pdb"
)

pocket_file = (
    BASE_DIR
    / "output"
    / pdb_id
    / "pocket_detection"
    / f"{pdb_id}_selected_chains_out"
    / "pockets"
    / f"pocket{pocket_number}_atm.pdb"
)

if not protein_file.is_file():
    raise FileNotFoundError(
        f"Prepared protein not found:\n{protein_file}"
    )

if not pocket_file.is_file():
    raise FileNotFoundError(
        f"Pocket structure not found:\n{pocket_file}"
    )

print("\nPrepared protein:", protein_file)
print("Pocket structure:", pocket_file)


# ==========================================
# OUTPUT DIRECTORY
# ==========================================

output_dir = (
    BASE_DIR
    / "output"
    / pdb_id
    / "pocket_detection"
    / f"{pdb_id}_selected_chains_out"
    / "pocket_analysis"
    / f"pocket{pocket_number}_environment"
)

output_dir.mkdir(parents=True, exist_ok=True)


# ==========================================
# LOAD STRUCTURES
# ==========================================

print("\nReading protein and pocket structures...")

parser = PDBParser(QUIET=True)

protein_structure = parser.get_structure(
    "PROTEIN",
    str(protein_file)
)

pocket_structure = parser.get_structure(
    "POCKET",
    str(pocket_file)
)


# ==========================================
# EXTRACT POCKET HEAVY ATOMS
# ==========================================

pocket_coordinates = []

for model in pocket_structure:

    for chain in model:

        for residue in chain:

            for atom in residue:

                element = atom.element.strip().upper()

                if element in ["H", "D"]:
                    continue

                pocket_coordinates.append(atom.coord)


if not pocket_coordinates:
    raise RuntimeError(
        "No heavy atoms found in pocket structure."
    )

pocket_coordinates = np.array(
    pocket_coordinates,
    dtype=float
)

pocket_tree = cKDTree(pocket_coordinates)

print(
    "\nPocket heavy atoms:",
    len(pocket_coordinates)
)


# ==========================================
# ANALYZE COMPLETE PROTEIN
# ==========================================

print("\nCalculating residue distances...")

residue_results = []

for model in protein_structure:

    for chain in model:

        for residue in chain:

            if not is_aa(residue, standard=False):
                continue

            heavy_atoms = []

            for atom in residue:

                element = atom.element.strip().upper()

                if element in ["H", "D"]:
                    continue

                heavy_atoms.append(atom)

            if not heavy_atoms:
                continue

            coordinates = np.array(
                [atom.coord for atom in heavy_atoms],
                dtype=float
            )

            # Find the nearest pocket atom for each
            # atom in the protein residue.

            distances, nearest_indices = pocket_tree.query(
                coordinates,
                k=1
            )

            minimum_distance = float(np.min(distances))

            contact_atom_count = int(
                np.sum(distances <= cutoff)
            )

            if minimum_distance <= cutoff:

                residue_results.append({

                    "Chain": chain.id,

                    "Residue_Name": residue.resname.strip(),

                    "Residue_Number": residue.id[1],

                    "Insertion_Code": residue.id[2].strip(),

                    "Minimum_Distance_A": round(
                        minimum_distance, 3
                    ),

                    "Contact_Atom_Count": contact_atom_count,

                    "Residue_Atom_Count": len(heavy_atoms)

                })


if not residue_results:
    raise RuntimeError(
        "No protein residues found within the selected cutoff."
    )


# ==========================================
# SORT RESIDUES
# ==========================================

residue_results.sort(
    key=lambda item: (
        item["Minimum_Distance_A"],
        item["Chain"],
        item["Residue_Number"]
    )
)


# ==========================================
# COUNT RESIDUES BY CHAIN
# ==========================================

chain_counts = {}

for item in residue_results:

    chain_id = item["Chain"]

    chain_counts[chain_id] = (
        chain_counts.get(chain_id, 0) + 1
    )


# ==========================================
# INTER-CHAIN ANALYSIS
# ==========================================

chains_found = sorted(chain_counts.keys())

if len(chains_found) > 1:

    interchain_status = (
        "Residues from multiple protein chains "
        "are present within the selected cutoff."
    )

else:

    interchain_status = (
        "Residues from only one protein chain "
        "are present within the selected cutoff."
    )


# ==========================================
# SAVE RESIDUE CSV
# ==========================================

csv_file = (
    output_dir
    / f"{pdb_id}_pocket{pocket_number}_environment.csv"
)

fieldnames = [
    "Chain",
    "Residue_Name",
    "Residue_Number",
    "Insertion_Code",
    "Minimum_Distance_A",
    "Contact_Atom_Count",
    "Residue_Atom_Count"
]

with open(
    csv_file,
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=fieldnames
    )

    writer.writeheader()
    writer.writerows(residue_results)


# ==========================================
# SAVE TEXT REPORT
# ==========================================

report_file = (
    output_dir
    / f"{pdb_id}_pocket{pocket_number}_environment.txt"
)

with open(
    report_file,
    "w",
    encoding="utf-8"
) as file:

    file.write("POCKET ENVIRONMENT ANALYSIS\n")
    file.write("=" * 45 + "\n\n")

    file.write(f"PDB ID: {pdb_id}\n")
    file.write(f"Pocket number: {pocket_number}\n")
    file.write(f"Distance cutoff: {cutoff} Angstroms\n")

    file.write(
        f"Pocket heavy atoms: {len(pocket_coordinates)}\n"
    )

    file.write(
        f"Nearby amino acid residues: {len(residue_results)}\n\n"
    )

    file.write("RESIDUE DETAILS\n")
    file.write("-" * 45 + "\n")

    for item in residue_results:

        file.write(
            f"Chain {item['Chain']} | "
            f"{item['Residue_Name']} "
            f"{item['Residue_Number']}"
            f"{item['Insertion_Code']} | "
            f"Distance: {item['Minimum_Distance_A']} A | "
            f"Contact atoms: {item['Contact_Atom_Count']}\n"
        )

    file.write("\nRESIDUE COUNTS BY CHAIN\n")
    file.write("-" * 45 + "\n")

    for chain_id, count in sorted(chain_counts.items()):

        file.write(
            f"Chain {chain_id}: {count} residues\n"
        )

    file.write("\nINTER-CHAIN OBSERVATION\n")
    file.write("-" * 45 + "\n")

    file.write(interchain_status + "\n")

    file.write(
        "\nNote: These are minimum heavy-atom distances "
        "to the fpocket pocket atoms. This analysis "
        "does not establish chemical interactions or "
        "biological binding affinity.\n"
    )


# ==========================================
# DISPLAY RESULTS
# ==========================================

print("\n==========================================")
print("       POCKET ENVIRONMENT RESULTS")
print("==========================================")

print("\nPDB ID:", pdb_id)
print("Pocket:", pocket_number)
print("Distance cutoff:", cutoff, "Å")

print(
    "\nNearby amino acid residues:",
    len(residue_results)
)

print("\nResidue details:\n")

print(
    f"{'Chain':<8}"
    f"{'Residue':<12}"
    f"{'Number':<10}"
    f"{'Distance (A)':<16}"
    f"{'Contact Atoms':<15}"
)

print("-" * 65)

for item in residue_results:

    print(
        f"{item['Chain']:<8}"
        f"{item['Residue_Name']:<12}"
        f"{item['Residue_Number']:<10}"
        f"{item['Minimum_Distance_A']:<16.3f}"
        f"{item['Contact_Atom_Count']:<15}"
    )


# ==========================================
# DISPLAY CHAIN ANALYSIS
# ==========================================

print("\n==========================================")
print("          CHAIN CONTRIBUTION")
print("==========================================")

for chain_id, count in sorted(chain_counts.items()):

    print(
        f"Chain {chain_id}: {count} nearby residues"
    )

print("\n", interchain_status)


# ==========================================
# COMPLETION
# ==========================================

print("\n==========================================")
print("       ANALYSIS COMPLETED")
print("==========================================")

print("\nCSV report:", csv_file)
print("Text report:", report_file)

print("\nResults saved in:")
print(output_dir)
