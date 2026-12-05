import csv
import re
import shutil
import subprocess
from pathlib import Path


# ==========================================
# PROJECT DIRECTORY
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent
PROJECT_DIR = Path(__file__).resolve().parents[2]


# ==========================================
# HELPER FUNCTIONS
# ==========================================

def get_path(prompt, default):
    value = input(f"{prompt} [{default}]: ").strip()

    path = Path(value) if value else default

    if not path.is_absolute():
        path = PROJECT_DIR / path

    return path.resolve()


def read_vina_config(config_file):

    settings = {}

    with open(config_file, "r", encoding="utf-8") as file:

        for line in file:

            line = line.split("#", 1)[0].strip()

            if not line or "=" not in line:
                continue

            key, value = line.split("=", 1)

            settings[key.strip()] = float(value.strip())

    required = [
        "center_x", "center_y", "center_z",
        "size_x", "size_y", "size_z"
    ]

    for key in required:

        if key not in settings:
            raise ValueError(
                f"Missing '{key}' in Vina configuration."
            )

    for key in ["size_x", "size_y", "size_z"]:

        if not 0 < settings[key] <= 126:
            raise ValueError(
                f"Invalid docking box dimension: {key}"
            )

    return settings


def extract_best_affinity(output):

    # Find the Vina affinity table.
    # Example row:
    # 1  -7.5  0.000  0.000

    pattern = (
        r"^\s*\d+\s+"
        r"(-?\d+(?:\.\d+)?)\s+"
        r"-?\d+(?:\.\d+)?\s+"
        r"-?\d+(?:\.\d+)?\s*$"
    )

    scores = []

    for line in output.splitlines():

        match = re.match(pattern, line)

        if match:
            scores.append(float(match.group(1)))

    if scores:
        return min(scores)

    return None


# ==========================================
# MAIN PROGRAM
# ==========================================

print("\n==========================================")
print("       GENERAL MOLECULAR DOCKING")
print("==========================================")

# ------------------------------------------
# 1. Protein selection
# ------------------------------------------

pdb_id = input("\nEnter protein PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")


# ------------------------------------------
# 2. Pocket selection
# ------------------------------------------

pocket_input = input("Enter pocket number: ").strip()

if not pocket_input.isdigit() or int(pocket_input) < 1:
    raise ValueError("Enter a valid pocket number.")

pocket_number = int(pocket_input)


# ------------------------------------------
# 3. Select receptor
# ------------------------------------------

default_receptor = (
    BASE_DIR / "output" / pdb_id / f"{pdb_id}_receptor.pdbqt"
)

receptor_file = get_path(
    "Prepared receptor PDBQT",
    default_receptor
)

if not receptor_file.is_file():
    raise FileNotFoundError(
        f"Receptor file not found: {receptor_file}"
    )


# ------------------------------------------
# 4. Select ligand directory
# ------------------------------------------

default_ligand_dir = (
    PROJECT_DIR / "data" / "prepared_ligands" / "pdbqt"
)

ligand_dir = get_path(
    "Ligand PDBQT directory",
    default_ligand_dir
)

if not ligand_dir.is_dir():
    raise FileNotFoundError(
        f"Ligand directory not found: {ligand_dir}"
    )

ligand_files = sorted(ligand_dir.glob("*.pdbqt"))

if not ligand_files:
    raise RuntimeError(
        "No ligand PDBQT files found in the selected directory."
    )


# ------------------------------------------
# 5. Select docking configuration
# ------------------------------------------

default_config = (
    BASE_DIR
    / "output"
    / pdb_id
    / "docking"
    / f"pocket{pocket_number}"
    / "vina_config.txt"
)

config_file = get_path(
    "Docking configuration file",
    default_config
)

if not config_file.is_file():
    raise FileNotFoundError(
        f"Docking configuration not found: {config_file}"
    )

box = read_vina_config(config_file)


# ------------------------------------------
# 6. Docking settings
# ------------------------------------------

print("\nDOCKING SETTINGS")

exhaustiveness_input = input(
    "Exhaustiveness (default 8): "
).strip()

exhaustiveness = (
    int(exhaustiveness_input)
    if exhaustiveness_input
    else 8
)

num_modes_input = input(
    "Number of poses (default 9): "
).strip()

num_modes = (
    int(num_modes_input)
    if num_modes_input
    else 9
)

cpu_input = input(
    "CPU threads (default 4): "
).strip()

cpu = int(cpu_input) if cpu_input else 4

if exhaustiveness < 1:
    raise ValueError("Exhaustiveness must be at least 1.")

if not 1 <= num_modes <= 20:
    raise ValueError("Number of poses must be between 1 and 20.")

if cpu < 1:
    raise ValueError("CPU threads must be at least 1.")


# ------------------------------------------
# 7. Find AutoDock Vina
# ------------------------------------------

vina_executable = shutil.which("vina")

if vina_executable is None:

    raise RuntimeError(
        "AutoDock Vina executable was not found.\n"
        "Check whether 'vina' is available in your terminal."
    )

print("\nAutoDock Vina:", vina_executable)


# ------------------------------------------
# 8. Create output directory
# ------------------------------------------

output_dir = (
    BASE_DIR
    / "output"
    / pdb_id
    / "docking"
    / f"pocket{pocket_number}"
    / "results"
)

output_dir.mkdir(
    parents=True,
    exist_ok=True
)


# ==========================================
# DOCK EACH LIGAND
# ==========================================

results = []

print("\n==========================================")
print("           DOCKING STARTED")
print("==========================================")

print("Protein:", pdb_id)
print("Pocket:", pocket_number)
print("Ligands found:", len(ligand_files))

print("\nDocking box:")
print("Center:", box["center_x"],
      box["center_y"], box["center_z"])

print("Size:", box["size_x"],
      box["size_y"], box["size_z"])


for index, ligand_file in enumerate(ligand_files, start=1):

    ligand_name = ligand_file.stem

    pose_file = output_dir / f"{ligand_name}_docked.pdbqt"

    log_file = output_dir / f"{ligand_name}_vina.log"

    print(
        f"\n[{index}/{len(ligand_files)}] "
        f"Docking: {ligand_name}"
    )

    command = [

        vina_executable,

        "--receptor", str(receptor_file),

        "--ligand", str(ligand_file),

        "--center_x", str(box["center_x"]),
        "--center_y", str(box["center_y"]),
        "--center_z", str(box["center_z"]),

        "--size_x", str(box["size_x"]),
        "--size_y", str(box["size_y"]),
        "--size_z", str(box["size_z"]),

        "--out", str(pose_file),

        "--cpu", str(cpu),

        "--exhaustiveness", str(exhaustiveness),

        "--num_modes", str(num_modes),

    ]

    try:

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=3600
        )

        combined_output = (
            process.stdout + "\n" + process.stderr
        )

        with open(
            log_file,
            "w",
            encoding="utf-8"
        ) as log:

            log.write("COMMAND:\n")
            log.write(" ".join(command))
            log.write("\n\nOUTPUT:\n")
            log.write(combined_output)

        if process.returncode != 0:

            raise RuntimeError(
                f"Vina returned error code {process.returncode}"
            )

        if not pose_file.is_file() or pose_file.stat().st_size == 0:

            raise RuntimeError(
                "Docking output file was not generated."
            )

        affinity = extract_best_affinity(combined_output)

        if affinity is None:

            raise RuntimeError(
                "Could not extract binding affinity from Vina output."
            )

        print("Best predicted affinity:", affinity, "kcal/mol")

        results.append({

            "ligand": ligand_name,

            "best_affinity_kcal_mol": affinity,

            "status": "SUCCESS",

            "pose_file": str(pose_file),

            "log_file": str(log_file),

            "message": ""

        })

    except Exception as error:

        print("Docking failed:", error)

        results.append({

            "ligand": ligand_name,

            "best_affinity_kcal_mol": "",

            "status": "FAILED",

            "pose_file": "",

            "log_file": str(log_file),

            "message": str(error)

        })


# ==========================================
# RANK LIGANDS
# ==========================================

successful_results = [

    result for result in results

    if result["status"] == "SUCCESS"

]

successful_results.sort(
    key=lambda result: result["best_affinity_kcal_mol"]
)

for rank, result in enumerate(successful_results, start=1):

    result["rank"] = rank

for result in results:

    if result["status"] == "FAILED":
        result["rank"] = ""


# ==========================================
# SAVE CSV RESULTS
# ==========================================

csv_file = output_dir / "docking_results.csv"

fieldnames = [

    "rank",

    "ligand",

    "best_affinity_kcal_mol",

    "status",

    "pose_file",

    "log_file",

    "message"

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

    for result in successful_results:
        writer.writerow(result)

    for result in results:

        if result["status"] == "FAILED":
            writer.writerow(result)


# ==========================================
# FINAL SUMMARY
# ==========================================

print("\n==========================================")
print("             DOCKING SUMMARY")
print("==========================================")

print("Total ligands:", len(ligand_files))

print("Successful:", len(successful_results))

print(
    "Failed:",
    len(ligand_files) - len(successful_results)
)

print("\nRANKING")

for result in successful_results:

    print(
        result["rank"],
        result["ligand"],
        result["best_affinity_kcal_mol"],
        "kcal/mol"
    )

print("\nResults saved:", csv_file)

print("Docked poses and logs:", output_dir)

print("\n==========================================")
print("          MODULE COMPLETED")
print("==========================================")
