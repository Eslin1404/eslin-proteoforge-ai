import os
import csv
import urllib.request
import numpy as np

from Bio.PDB import PDBParser, NeighborSearch

# ==========================================
# PROJECT CONFIGURATION
# ==========================================

BASE_DIR = os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))
)

CONTACT_DISTANCE = 5.0

NUCLEIC_ACID_NAMES = {
    "A", "C", "G", "U",
    "DA", "DC", "DG", "DT", "DU",
    "ADE", "CYT", "GUA", "URA", "THY"
}

# ==========================================
# USER INPUT
# ==========================================

print("\n========== BINDING SITE ANALYSIS ==========")

pdb_id = input("Enter PDB ID: ").strip().upper()

if len(pdb_id) != 4 or not pdb_id.isalnum():
    raise ValueError("Enter a valid four-character PDB ID.")

protein_chains_input = input(
    "Enter protein chain IDs separated by commas: "
).strip()

protein_chain_ids = [
    chain.strip()
    for chain in protein_chains_input.split(",")
    if chain.strip()
]

if not protein_chain_ids:
    raise ValueError("At least one protein chain is required.")

# ==========================================
# DIRECTORY CREATION
# ==========================================

input_dir = os.path.join(
    BASE_DIR, "output", pdb_id
)

report_dir = os.path.join(
    BASE_DIR, "reports", "binding_site_analysis", pdb_id
)

os.makedirs(input_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

pdb_file = os.path.join(
    input_dir, f"{pdb_id}.pdb"
)

# ==========================================
# DOWNLOAD PDB
# ==========================================

if not os.path.exists(pdb_file):

    print("\nDownloading PDB structure...")

    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

    try:
        urllib.request.urlretrieve(url, pdb_file)
        print("Download successful.")

    except Exception as error:
        raise RuntimeError(
            f"Unable to download PDB: {error}"
        )

else:
    print("\nUsing existing PDB file:", pdb_file)

# ==========================================
# READ STRUCTURE
# ==========================================

parser = PDBParser(QUIET=True)
structure = parser.get_structure(pdb_id, pdb_file)

model = structure[0]

print("\n========== AVAILABLE CHAINS ==========")

available_chains = {}

for chain in model:

    residue_names = sorted({
        residue.resname
        for residue in chain
    })

    available_chains[chain.id] = residue_names

    print(
        f"Chain {chain.id}: "
        f"{', '.join(residue_names)}"
    )

# Validate user-selected chains

for chain_id in protein_chain_ids:

    if chain_id not in available_chains:
        raise ValueError(
            f"Chain {chain_id} does not exist in this PDB."
        )

# ==========================================
# IDENTIFY PROTEIN AND NUCLEIC ACID ATOMS
# ==========================================

protein_atoms = []
nucleic_atoms = []

print("\n========== CHAIN IDENTIFICATION ==========")

for chain in model:

    if chain.id in protein_chain_ids:

        print("Selected protein chain:", chain.id)

        for residue in chain:

            if residue.id[0] == " ":

                for atom in residue:

                    if atom.element not in ["H", "D"]:
                        protein_atoms.append(atom)

    else:

        nucleic_residues = [
            residue for residue in chain
            if residue.resname in NUCLEIC_ACID_NAMES
        ]

        if nucleic_residues:

            print("Nucleic-acid chain detected:", chain.id)

            for residue in nucleic_residues:

                for atom in residue:

                    if atom.element not in ["H", "D"]:
                        nucleic_atoms.append(atom)

print("\nProtein heavy atoms:", len(protein_atoms))
print("Nucleic-acid heavy atoms:", len(nucleic_atoms))

if not protein_atoms:
    raise ValueError("No protein atoms found in selected chains.")

if not nucleic_atoms:

    print("\nNo nucleic-acid partner was detected.")
    print("Protein–nucleic-acid contact analysis cannot be performed.")

    raise SystemExit(
        "Analysis stopped. A different binding-site analysis "
        "method will be needed for this structure."
    )

# ==========================================
# CALCULATE NUCLEIC ACID CENTER
# ==========================================

nucleic_coordinates = np.array([
    atom.coord for atom in nucleic_atoms
])

center = np.mean(nucleic_coordinates, axis=0)

print("\n========== NUCLEIC ACID CENTER ==========")

print(f"X: {center[0]:.3f}")
print(f"Y: {center[1]:.3f}")
print(f"Z: {center[2]:.3f}")

# ==========================================
# FIND PROTEIN-NUCLEIC ACID CONTACTS
# ==========================================

search = NeighborSearch(protein_atoms)

contacts = {}

for nucleic_atom in nucleic_atoms:

    nearby_residues = search.search(
        nucleic_atom.coord,
        CONTACT_DISTANCE,
        level="R"
    )

    for residue in nearby_residues:

        key = (
            residue.get_parent().id,
            residue.resname,
            residue.id[1]
        )

        contacts[key] = contacts.get(key, 0) + 1

# ==========================================
# SAVE CONTACT REPORT
# ==========================================

contact_file = os.path.join(
    report_dir,
    "protein_nucleic_acid_contacts.csv"
)

with open(contact_file, "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "Protein_Chain",
        "Residue_Name",
        "Residue_Number",
        "Nearby_Nucleic_Acid_Atom_Count"
    ])

    for key, count in sorted(contacts.items()):

        writer.writerow([
            key[0],
            key[1],
            key[2],
            count
        ])

# ==========================================
# SAVE CENTER COORDINATES
# ==========================================

center_file = os.path.join(
    report_dir,
    "nucleic_acid_center.txt"
)

with open(center_file, "w") as file:

    file.write(f"center_x = {center[0]:.3f}\n")
    file.write(f"center_y = {center[1]:.3f}\n")
    file.write(f"center_z = {center[2]:.3f}\n")

# ==========================================
# DISPLAY RESULTS
# ==========================================

print("\n========== CONTACTING PROTEIN RESIDUES ==========")

for key, count in sorted(contacts.items()):

    print(
        f"Chain {key[0]} | "
        f"{key[1]} {key[2]} | "
        f"Nearby nucleic-acid atoms: {count}"
    )

print("\nTotal contacting residues:", len(contacts))

print("\n========== OUTPUT FILES ==========")

print("Contact report:", contact_file)
print("Center coordinates:", center_file)

print("\nBINDING SITE ANALYSIS COMPLETED!")
