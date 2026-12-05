import csv
import re
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist


# ==========================================
# PROJECT CONFIGURATION
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent

print("\n==========================================")
print("    PROTEIN-LIGAND INTERACTION ANALYSIS")
print("==========================================")


# ==========================================
# USER INPUT
# ==========================================

pdb_id = input("\nEnter target PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")

pocket_number = input("Enter pocket number: ").strip()

if not pocket_number.isdigit() or int(pocket_number) < 1:
    raise ValueError("Enter a valid pocket number.")

pocket_number = int(pocket_number)


# ==========================================
# INPUT FILES
# ==========================================

receptor_file = (
    BASE_DIR
    / "output"
    / pdb_id
    / f"{pdb_id}_receptor.pdbqt"
)

docking_dir = (
    BASE_DIR
    / "output"
    / pdb_id
    / "docking"
    / f"pocket{pocket_number}"
)

if not receptor_file.is_file():
    raise FileNotFoundError(
        f"Receptor not found: {receptor_file}"
    )

if not docking_dir.is_dir():
    raise FileNotFoundError(
        f"Docking directory not found: {docking_dir}"
    )

results_dir = docking_dir / "results"

docked_files = sorted(
    results_dir.glob("*_docked.pdbqt")
)

if not docked_files:
    raise RuntimeError(
        "No docked ligand PDBQT files were found."
    )


# ==========================================
# OUTPUT DIRECTORY
# ==========================================

analysis_dir = docking_dir / "interaction_analysis"

analysis_dir.mkdir(
    parents=True,
    exist_ok=True
)


# ==========================================
# AUTODOCK ATOM TYPE TO ELEMENT
# ==========================================

def get_element(atom_type):

    atom_type = atom_type.strip()

    mapping = {
        "A": "C",
        "C": "C",
        "N": "N",
        "NA": "N",
        "O": "O",
        "OA": "O",
        "S": "S",
        "SA": "S",
        "P": "P",
        "F": "F",
        "CL": "CL",
        "BR": "BR",
        "I": "I",
        "MG": "MG",
        "ZN": "ZN",
        "CA": "CA",
        "FE": "FE",
        "HD": "H",
        "HS": "H",
        "H": "H"
    }

    return mapping.get(atom_type.upper(), atom_type.upper())


# ==========================================
# READ PDBQT ATOMS
# ==========================================

def parse_atom_line(line):

    if not line.startswith(("ATOM  ", "HETATM")):
        return None

    try:

        atom_name = line[12:16].strip()
        residue_name = line[17:20].strip()
        chain_id = line[21:22].strip() or "_"

        residue_number = int(line[22:26].strip())

        insertion_code = line[26:27].strip()

        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])

        fields = line.split()

        atom_type = fields[-1]

        element = get_element(atom_type)

        return {
            "Atom_Name": atom_name,
            "Residue_Name": residue_name,
            "Chain": chain_id,
            "Residue_Number": residue_number,
            "Insertion_Code": insertion_code,
            "Element": element,
            "Coordinate": [x, y, z]
        }

    except (ValueError, IndexError):
        return None


# ==========================================
# READ RECEPTOR
# ==========================================

def read_receptor(filename):

    atoms = []

    with open(filename, "r", encoding="utf-8") as file:

        for line in file:

            atom = parse_atom_line(line)

            if atom is None:
                continue

            if atom["Element"] == "H":
                continue

            atoms.append(atom)

    if not atoms:
        raise RuntimeError(
            "No receptor heavy atoms could be read."
        )

    return atoms


# ==========================================
# READ ALL LIGAND POSES
# ==========================================

def read_ligand_poses(filename):

    poses = []

    current_pose = []
    current_score = None
    inside_model = False

    def save_pose():

        if current_pose:
            poses.append({
                "Atoms": list(current_pose),
                "Score": current_score
            })

    with open(filename, "r", encoding="utf-8") as file:

        for line in file:

            if line.startswith("MODEL"):

                if inside_model:
                    save_pose()

                current_pose = []
                current_score = None
                inside_model = True

            elif line.startswith("REMARK VINA RESULT:"):

                match = re.search(
                    r"RESULT:\s*([-+]?\d+(?:\.\d+)?)",
                    line
                )

                if match:
                    current_score = float(match.group(1))

            elif line.startswith(("ATOM  ", "HETATM")):

                atom = parse_atom_line(line)

                if atom is not None:
                    if atom["Element"] != "H":
                        current_pose.append(atom)

            elif line.startswith("ENDMDL"):

                save_pose()

                current_pose = []
                current_score = None
                inside_model = False

    if current_pose:
        save_pose()

    if not poses:
        raise RuntimeError(
            f"No ligand poses found in {filename}"
        )

    return poses


# ==========================================
# LOAD RECEPTOR ATOMS
# ==========================================

print("\nReading protein receptor...")

receptor_atoms = read_receptor(receptor_file)

receptor_coordinates = np.array(
    [atom["Coordinate"] for atom in receptor_atoms],
    dtype=float
)

print("Protein heavy atoms:", len(receptor_atoms))


# ==========================================
# CONTACT ANALYSIS
# ==========================================

def analyze_pose(ligand_atoms):

    ligand_coordinates = np.array(
        [atom["Coordinate"] for atom in ligand_atoms],
        dtype=float
    )

    distances = cdist(
        ligand_coordinates,
        receptor_coordinates
    )

    residue_contacts = {}

    thresholds = [3.5, 4.0, 5.0]

    for receptor_index, receptor_atom in enumerate(receptor_atoms):

        residue_key = (
            receptor_atom["Chain"],
            receptor_atom["Residue_Number"],
            receptor_atom["Insertion_Code"],
            receptor_atom["Residue_Name"]
        )

        if residue_key not in residue_contacts:

            residue_contacts[residue_key] = {
                "Chain": receptor_atom["Chain"],
                "Residue_Number": receptor_atom["Residue_Number"],
                "Insertion_Code": receptor_atom["Insertion_Code"],
                "Residue_Name": receptor_atom["Residue_Name"],
                "Minimum_Distance_A": float("inf"),
                "Contacts_3_5A": 0,
                "Contacts_4A": 0,
                "Contacts_5A": 0
            }

        atom_distances = distances[:, receptor_index]

        minimum_distance = float(np.min(atom_distances))

        residue_contacts[residue_key]["Minimum_Distance_A"] = min(
            residue_contacts[residue_key]["Minimum_Distance_A"],
            minimum_distance
        )

        residue_contacts[residue_key]["Contacts_3_5A"] += int(
            np.sum(atom_distances <= 3.5)
        )

        residue_contacts[residue_key]["Contacts_4A"] += int(
            np.sum(atom_distances <= 4.0)
        )

        residue_contacts[residue_key]["Contacts_5A"] += int(
            np.sum(atom_distances <= 5.0)
        )

    active_contacts = [
        residue
        for residue in residue_contacts.values()
        if residue["Minimum_Distance_A"] <= 5.0
    ]

    active_contacts.sort(
        key=lambda item: item["Minimum_Distance_A"]
    )

    return active_contacts


# ==========================================
# PROCESS EACH DOCKED LIGAND
# ==========================================

summary_results = []
all_contact_rows = []

print("\n==========================================")
print("       ANALYZING DOCKED LIGANDS")
print("==========================================")

for ligand_file in docked_files:

    ligand_name = ligand_file.stem.replace(
        "_docked", ""
    )

    print("\n------------------------------------------")
    print("Ligand:", ligand_name)

    poses = read_ligand_poses(ligand_file)

    ligand_dir = analysis_dir / ligand_name

    ligand_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    for pose_index, pose in enumerate(poses, start=1):

        ligand_atoms = pose["Atoms"]

        if not ligand_atoms:
            print(f"Pose {pose_index}: No heavy atoms found.")
            continue

        contacts = analyze_pose(ligand_atoms)

        for contact in contacts:
            all_contact_rows.append({
                "Ligand": ligand_name,
                "Pose": pose_index,
                "Vina_Affinity_kcal_mol": (
                    pose["Score"]
                    if pose["Score"] is not None
                    else ""
                ),
                **contact
            })

        pose_csv = (
            ligand_dir
            / f"{ligand_name}_pose{pose_index}_contacts.csv"
        )

        columns = [
            "Chain",
            "Residue_Number",
            "Insertion_Code",
            "Residue_Name",
            "Minimum_Distance_A",
            "Contacts_3_5A",
            "Contacts_4A",
            "Contacts_5A"
        ]

        with open(
            pose_csv,
            "w",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=columns
            )

            writer.writeheader()

            for contact in contacts:

                output_contact = contact.copy()

                output_contact["Minimum_Distance_A"] = round(
                    output_contact["Minimum_Distance_A"],
                    3
                )

                writer.writerow(output_contact)

        total_3_5 = sum(
            item["Contacts_3_5A"]
            for item in contacts
        )

        total_4 = sum(
            item["Contacts_4A"]
            for item in contacts
        )

        total_5 = sum(
            item["Contacts_5A"]
            for item in contacts
        )

        summary_results.append({
            "Ligand": ligand_name,
            "Pose": pose_index,
            "Vina_Affinity_kcal_mol": (
                pose["Score"]
                if pose["Score"] is not None
                else ""
            ),
            "Protein_Residues_Within_5A": len(contacts),
            "Atom_Contacts_3_5A": total_3_5,
            "Atom_Contacts_4A": total_4,
            "Atom_Contacts_5A": total_5,
            "Contact_Report": str(pose_csv)
        })

        print(
            f"Pose {pose_index} | "
            f"Residues within 5 Å: {len(contacts)} | "
            f"Contacts within 4 Å: {total_4}"
        )


# ==========================================
# EXPORT SUMMARY
# ==========================================

summary_csv = (
    analysis_dir
    / f"{pdb_id}_pocket{pocket_number}_interaction_summary.csv"
)

summary_columns = [
    "Ligand",
    "Pose",
    "Vina_Affinity_kcal_mol",
    "Protein_Residues_Within_5A",
    "Atom_Contacts_3_5A",
    "Atom_Contacts_4A",
    "Atom_Contacts_5A",
    "Contact_Report"
]

with open(
    summary_csv,
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=summary_columns
    )

    writer.writeheader()
    writer.writerows(summary_results)


# ==========================================
# EXPORT CONSOLIDATED CONTACT DATA
# ==========================================

contact_columns = [
    "Ligand",
    "Pose",
    "Vina_Affinity_kcal_mol",
    "Chain",
    "Residue_Number",
    "Insertion_Code",
    "Residue_Name",
    "Minimum_Distance_A",
    "Contacts_3_5A",
    "Contacts_4A",
    "Contacts_5A"
]

with open(
    analysis_dir / "all_interactions.csv",
    "w",
    newline="",
    encoding="utf-8"
) as file:
    writer = csv.DictWriter(file, fieldnames=contact_columns)
    writer.writeheader()
    writer.writerows(all_contact_rows)


with open(
    analysis_dir / "ligand_interaction_summary.csv",
    "w",
    newline="",
    encoding="utf-8"
) as file:
    writer = csv.DictWriter(file, fieldnames=summary_columns)
    writer.writeheader()
    writer.writerows(summary_results)


# ==========================================
# FINAL SUMMARY
# ==========================================

print("\n==========================================")
print("     INTERACTION ANALYSIS COMPLETED")
print("==========================================")

print("Docked ligands analyzed:", len(docked_files))
print("Total poses analyzed:", len(summary_results))

print("\nSummary report:", summary_csv)

print("\nDetailed contact reports:", analysis_dir)

print("\nNote: These are geometric heavy-atom contacts.")
print("They are not experimentally confirmed interactions.")
