import re
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser


# ==========================================
# PROJECT DIRECTORY
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent


# ==========================================
# USER INPUT
# ==========================================

print("\n==========================================")
print("          DOCKING BOX GENERATOR")
print("==========================================")

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")

pocket_input = input("Enter pocket number: ").strip()

if not pocket_input.isdigit() or int(pocket_input) < 1:
    raise ValueError("Enter a valid positive pocket number.")

pocket_number = int(pocket_input)

margin_input = input(
    "Enter margin in Angstroms (default 5.0): "
).strip()

margin = float(margin_input) if margin_input else 5.0

if margin < 0:
    raise ValueError("Margin cannot be negative.")


# ==========================================
# INPUT FILES
# ==========================================

protein_file = (
    BASE_DIR
    / "output"
    / pdb_id
    / f"{pdb_id}_receptor.pdbqt"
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
        f"Prepared receptor PDBQT not found:\n{protein_file}"
    )

if not pocket_file.is_file():
    raise FileNotFoundError(
        f"Pocket structure not found:\n{pocket_file}"
    )


# ==========================================
# READ POCKET STRUCTURE
# ==========================================

print("\nReading pocket structure...")

parser = PDBParser(QUIET=True)

structure = parser.get_structure(
    "POCKET",
    str(pocket_file)
)

coordinates = []

for model in structure:

    for chain in model:

        for residue in chain:

            for atom in residue:

                element = atom.element.strip().upper()

                if element in ["H", "D"]:
                    continue

                coordinates.append(atom.coord)


if not coordinates:
    raise RuntimeError("No pocket heavy atoms found.")

coordinates = np.asarray(coordinates, dtype=float)


# ==========================================
# CALCULATE POCKET CENTER
# ==========================================

center = np.mean(coordinates, axis=0)


# ==========================================
# CALCULATE POCKET DIMENSIONS
# ==========================================

minimum = np.min(coordinates, axis=0)

maximum = np.max(coordinates, axis=0)

dimensions = maximum - minimum


# ==========================================
# CALCULATE DOCKING BOX
# ==========================================

box_size = dimensions + (2.0 * margin)

if np.any(box_size <= 0):
    raise ValueError("Invalid docking box dimensions.")


# ==========================================
# VALIDATE AGAINST RECEPTOR
# ==========================================

print("\nValidating docking box against receptor...")

receptor_coordinates = []

with open(
    protein_file,
    "r",
    encoding="utf-8"
) as file:

    for line in file:

        if not line.startswith(("ATOM", "HETATM")):
            continue

        if len(line) < 54:
            continue

        try:

            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])

            receptor_coordinates.append([x, y, z])

        except ValueError:
            continue


if not receptor_coordinates:
    raise RuntimeError(
        "No receptor coordinates found in PDBQT."
    )

receptor_coordinates = np.asarray(
    receptor_coordinates,
    dtype=float
)

# Check whether the entire docking box lies within
# the coordinate limits of the receptor.

box_minimum = center - box_size / 2.0
box_maximum = center + box_size / 2.0

receptor_minimum = np.min(
    receptor_coordinates,
    axis=0
)

receptor_maximum = np.max(
    receptor_coordinates,
    axis=0
)

center_inside_receptor_bounds = (
    np.all(center >= receptor_minimum)
    and np.all(center <= receptor_maximum)
)

box_size_valid = (
    np.all(np.isfinite(box_size))
    and np.all(box_size > 0)
    and np.all(box_size <= 126)
)

box_overlaps_receptor_bounds = (
    np.all(box_maximum >= receptor_minimum)
    and np.all(box_minimum <= receptor_maximum)
)

if not box_size_valid:
    raise ValueError("Invalid docking box dimensions.")

if not box_overlaps_receptor_bounds:
    raise ValueError("Docking box does not overlap receptor bounds.")

print("Docking center inside receptor bounds:",
      center_inside_receptor_bounds)

print("Docking box dimensions valid:", box_size_valid)
print("Docking box overlaps receptor bounds:",
      box_overlaps_receptor_bounds)

# ==========================================
# OUTPUT DIRECTORY
# ==========================================

output_dir = (
    BASE_DIR
    / "output"
    / pdb_id
    / "docking"
    / f"pocket{pocket_number}"
)

output_dir.mkdir(
    parents=True,
    exist_ok=True
)


# ==========================================
# SAVE VINA CONFIGURATION
# ==========================================

config_file = output_dir / "vina_config.txt"

with open(
    config_file,
    "w",
    encoding="utf-8"
) as file:

    file.write("# AutoDock Vina configuration\n\n")

    file.write(f"center_x = {center[0]:.3f}\n")
    file.write(f"center_y = {center[1]:.3f}\n")
    file.write(f"center_z = {center[2]:.3f}\n\n")

    file.write(f"size_x = {box_size[0]:.3f}\n")
    file.write(f"size_y = {box_size[1]:.3f}\n")
    file.write(f"size_z = {box_size[2]:.3f}\n\n")

    file.write("# Configure receptor and ligand paths separately.\n")


# ==========================================
# SAVE GEOMETRY REPORT
# ==========================================

report_file = output_dir / "docking_box_report.txt"

with open(report_file, "w", encoding="utf-8") as file:

    file.write("DOCKING BOX ANALYSIS\n")
    file.write("=" * 40 + "\n\n")

    file.write(f"PDB ID: {pdb_id}\n")
    file.write(f"Pocket: {pocket_number}\n")
    file.write(f"Margin: {margin:.3f} Angstroms\n\n")

    file.write("Geometric center:\n")
    file.write(f"X: {center[0]:.3f}\n")
    file.write(f"Y: {center[1]:.3f}\n")
    file.write(f"Z: {center[2]:.3f}\n\n")

    file.write("Docking box dimensions:\n")
    file.write(f"X: {box_size[0]:.3f}\n")
    file.write(f"Y: {box_size[1]:.3f}\n")
    file.write(f"Z: {box_size[2]:.3f}\n\n")

    file.write(
        f"Docking center inside receptor bounds: "
        f"{center_inside_receptor_bounds}\n"
    )

    file.write(
        f"Docking box dimensions valid: {box_size_valid}\n"
    )
    file.write(
        f"Docking box overlaps receptor bounds: "
        f"{box_overlaps_receptor_bounds}\n"
    )

# ==========================================
# ==========================================
# DISPLAY RESULTS
# ==========================================

print("\n==========================================")
print("          DOCKING BOX RESULTS")
print("==========================================")

print("\nPDB ID:", pdb_id)
print("Pocket:", pocket_number)

print("\nDocking center:")

print(f"X: {center[0]:.3f} Å")
print(f"Y: {center[1]:.3f} Å")
print(f"Z: {center[2]:.3f} Å")

print("\nDocking box size:")

print(f"X: {box_size[0]:.3f} Å")
print(f"Y: {box_size[1]:.3f} Å")
print(f"Z: {box_size[2]:.3f} Å")

print("\nEntire box inside receptor bounds:",
      center_inside_receptor_bounds)

print("\nConfiguration file:", config_file)
print("Report file:", report_file)

print("\n==========================================")
print("       MODULE COMPLETED")
print("==========================================")
