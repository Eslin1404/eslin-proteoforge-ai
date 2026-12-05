import csv
import re
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
import numpy as np


# ==========================================
# PROJECT DIRECTORY
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent


# ==========================================
# USER INPUT
# ==========================================

print("\n==========================================")
print("       POCKET RESIDUE ANALYSIS")
print("==========================================")

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")

pocket_number = input("Enter pocket number: ").strip()

if not pocket_number.isdigit() or int(pocket_number) < 1:
    raise ValueError("Enter a valid positive pocket number.")

pocket_number = int(pocket_number)


# ==========================================
# INPUT FILE
# ==========================================

pocket_file = (
    BASE_DIR
    / "output"
    / pdb_id
    / "pocket_detection"
    / f"{pdb_id}_selected_chains_out"
    / "pockets"
    / f"pocket{pocket_number}_atm.pdb"
)

if not pocket_file.is_file():
    raise FileNotFoundError(
        f"Pocket structure not found:\n{pocket_file}"
    )

print("\nPocket file:", pocket_file)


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
    / f"pocket{pocket_number}_residue_analysis"
)

output_dir.mkdir(parents=True, exist_ok=True)


# ==========================================
# READ POCKET STRUCTURE
# ==========================================

print("\nReading pocket structure...")

parser = PDBParser(QUIET=True)

structure = parser.get_structure(
    "POCKET",
    str(pocket_file)
)


# ==========================================
# EXTRACT RESIDUES
# ==========================================

residues = {}

coordinates = []

for model in structure:

    for chain in model:

        for residue in chain:

            if not is_aa(residue, standard=False):
                continue

            residue_id = residue.id

            chain_id = chain.id
            residue_name = residue.resname.strip()

            residue_number = residue_id[1]
            insertion_code = residue_id[2].strip()

            residue_key = (
                chain_id,
                residue_number,
                insertion_code
            )

            residues[residue_key] = {
                "Chain": chain_id,
                "Residue_Name": residue_name,
                "Residue_Number": residue_number,
                "Insertion_Code": insertion_code
            }

            for atom in residue:

                if atom.element.upper() in ["H", "D"]:
                    continue

                coordinates.append(atom.coord)


if not residues:
    raise RuntimeError(
        "No amino acid residues were found in this pocket."
    )

if not coordinates:
    raise RuntimeError(
        "No heavy-atom coordinates were found."
    )


# ==========================================
# CALCULATE GEOMETRIC CENTER
# ==========================================

coordinates = np.array(coordinates, dtype=float)

center = np.mean(coordinates, axis=0)

minimum = np.min(coordinates, axis=0)
maximum = np.max(coordinates, axis=0)

dimensions = maximum - minimum

# Add a 10 Å margin in total to each dimension.
# This is an initial geometric estimate, not a
# validated docking box.

box_dimensions = dimensions + 10.0


# ==========================================
# SORT RESIDUES
# ==========================================

residue_list = sorted(
    residues.values(),
    key=lambda item: (
        item["Chain"],
        item["Residue_Number"],
        item["Insertion_Code"]
    )
)


# ==========================================
# SAVE RESIDUE CSV
# ==========================================

csv_file = output_dir / (
    f"{pdb_id}_pocket{pocket_number}_residues.csv"
)

with open(
    csv_file,
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=[
            "Chain",
            "Residue_Name",
            "Residue_Number",
            "Insertion_Code"
        ]
    )

    writer.writeheader()
    writer.writerows(residue_list)


# ==========================================
# SAVE POCKET COORDINATES
# ==========================================

coordinate_file = output_dir / (
    f"{pdb_id}_pocket{pocket_number}_coordinates.txt"
)

with open(
    coordinate_file,
    "w",
    encoding="utf-8"
) as file:

    file.write("POCKET GEOMETRY\n")
    file.write("==============================\n\n")

    file.write(f"PDB ID: {pdb_id}\n")
    file.write(f"Pocket number: {pocket_number}\n\n")

    file.write("Geometric center (Angstroms)\n")

    file.write(f"Center X: {center[0]:.3f}\n")
    file.write(f"Center Y: {center[1]:.3f}\n")
    file.write(f"Center Z: {center[2]:.3f}\n\n")

    file.write("Pocket coordinate dimensions (Angstroms)\n")

    file.write(f"X dimension: {dimensions[0]:.3f}\n")
    file.write(f"Y dimension: {dimensions[1]:.3f}\n")
    file.write(f"Z dimension: {dimensions[2]:.3f}\n\n")

    file.write("Initial suggested docking box (Angstroms)\n")

    file.write(f"Size X: {box_dimensions[0]:.3f}\n")
    file.write(f"Size Y: {box_dimensions[1]:.3f}\n")
    file.write(f"Size Z: {box_dimensions[2]:.3f}\n")

    file.write(
        "\nNote: These are geometric estimates from "
        "the pocket atom coordinates. Validate the "
        "docking box before using it for docking.\n"
    )


# ==========================================
# DISPLAY RESULTS
# ==========================================

print("\n==========================================")
print("       POCKET RESIDUE RESULTS")
print("==========================================")

print("\nPDB ID:", pdb_id)
print("Pocket number:", pocket_number)

print("\nTotal amino acid residues:", len(residue_list))

print("\nResidues forming the pocket:\n")

for residue in residue_list:

    print(
        f"Chain {residue['Chain']} | "
        f"{residue['Residue_Name']} | "
        f"Residue {residue['Residue_Number']}"
        f"{residue['Insertion_Code']}"
    )


# ==========================================
# DISPLAY GEOMETRY
# ==========================================

print("\n==========================================")
print("          POCKET GEOMETRY")
print("==========================================")

print("\nGeometric center:")

print(f"X: {center[0]:.3f} Å")
print(f"Y: {center[1]:.3f} Å")
print(f"Z: {center[2]:.3f} Å")

print("\nPocket dimensions:")

print(f"X: {dimensions[0]:.3f} Å")
print(f"Y: {dimensions[1]:.3f} Å")
print(f"Z: {dimensions[2]:.3f} Å")

print("\nInitial docking box dimensions:")

print(f"X: {box_dimensions[0]:.3f} Å")
print(f"Y: {box_dimensions[1]:.3f} Å")
print(f"Z: {box_dimensions[2]:.3f} Å")


# ==========================================
# COMPLETION
# ==========================================

print("\n==========================================")
print("       ANALYSIS COMPLETED")
print("==========================================")

print("\nCSV report:", csv_file)
print("Coordinate report:", coordinate_file)

print("\nAll results saved in:")
print(output_dir)
