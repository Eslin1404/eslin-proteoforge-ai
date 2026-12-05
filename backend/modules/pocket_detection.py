import os
import shutil
import subprocess
from Bio.PDB import PDBParser, PDBIO, Select

# ==========================================
# GENERAL PROTEIN POCKET DETECTION
# ==========================================

BASE_DIR = os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))
)

print("\n==========================================")
print("       PROTEIN POCKET DETECTION")
print("==========================================")

# ==========================================
# 1. USER INPUT
# ==========================================

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if len(pdb_id) != 4 or not pdb_id.isalnum():
    raise ValueError("Invalid PDB ID. Enter four characters.")

chain_input = input(
    "Enter protein chain IDs separated by commas: "
).strip()

chain_ids = [
    chain.strip() for chain in chain_input.split(",")
    if chain.strip()
]

if not chain_ids:
    raise ValueError("At least one protein chain is required.")

# ==========================================
# 2. CHECK FPOCKET INSTALLATION
# ==========================================

fpocket_path = shutil.which("fpocket")

if not fpocket_path:
    raise RuntimeError(
        "fpocket is not installed or is not in PATH."
    )

print("\nfpocket executable:", fpocket_path)

# ==========================================
# 3. FIND PREPARED PROTEIN
# ==========================================

protein_file = os.path.join(
    BASE_DIR,
    "output",
    pdb_id,
    f"{pdb_id}_final.pdb"
)

if not os.path.isfile(protein_file):
    raise FileNotFoundError(
        f"\nPrepared protein file not found:\n{protein_file}"
    )

print("\nInput protein:", protein_file)

# ==========================================
# 4. CREATE OUTPUT DIRECTORY
# ==========================================

work_dir = os.path.join(
    BASE_DIR,
    "output",
    pdb_id,
    "pocket_detection"
)

os.makedirs(work_dir, exist_ok=True)

selected_file = os.path.join(
    work_dir,
    f"{pdb_id}_selected_chains.pdb"
)

# ==========================================
# 5. READ PROTEIN STRUCTURE
# ==========================================

print("\nReading protein structure...")

parser = PDBParser(QUIET=True)
structure = parser.get_structure("PROTEIN", protein_file)

available_chains = [
    chain.id for chain in structure[0]
]

print("\nAvailable chains:")

for chain in structure[0]:
    print("Chain:", chain.id)

# Validate selected chains
missing_chains = [
    chain_id for chain_id in chain_ids
    if chain_id not in available_chains
]

if missing_chains:
    raise ValueError(
        f"Selected chains not found: {missing_chains}"
    )

# ==========================================
# 6. SELECT PROTEIN CHAINS
# ==========================================

class ChainSelector(Select):

    def accept_chain(self, chain):
        return chain.id in chain_ids

    def accept_residue(self, residue):
        return residue.id[0] == " "

    def accept_atom(self, atom):
        return atom.element.upper() not in ["H", "D"]


io = PDBIO()
io.set_structure(structure)
io.save(selected_file, ChainSelector())

print("\nSelected protein chains:", chain_ids)
print("Selected structure:", selected_file)

# ==========================================
# 7. CHECK SELECTED STRUCTURE
# ==========================================

if not os.path.isfile(selected_file):
    raise RuntimeError("Selected protein file was not created.")

if os.path.getsize(selected_file) == 0:
    raise RuntimeError("Selected protein file is empty.")

# ==========================================
# 8. RUN FPOCKET
# ==========================================

print("\nRunning fpocket...")
print("Please wait...\n")

command = [
    fpocket_path,
    "-f",
    selected_file
]

result = subprocess.run(
    command,
    cwd=work_dir,
    capture_output=True,
    text=True
)

print(result.stdout)

if result.returncode != 0:
    print("\nFPOCKET ERROR:")
    print(result.stderr)

    raise RuntimeError("Pocket detection failed.")

# ==========================================
# 9. LOCATE FPOCKET RESULTS
# ==========================================

result_dir = os.path.splitext(selected_file)[0] + "_out"

if not os.path.isdir(result_dir):
    raise RuntimeError(
        "fpocket output directory was not generated."
    )

# ==========================================
# 10. DISPLAY DETECTED POCKET FILES
# ==========================================

print("\n==========================================")
print("       POCKET DETECTION COMPLETED")
print("==========================================")

pocket_count = 0

for root, directories, files in os.walk(result_dir):

    for filename in files:

        if filename.endswith("_info.txt"):
            pocket_count += 1
            print(
                "\nPocket information:",
                os.path.join(root, filename)
            )

        elif filename.endswith("_atm.pdb"):
            print(
                "Pocket structure:",
                os.path.join(root, filename)
            )

print("\nPocket information files found:", pocket_count)

print("\nAll results saved in:")
print(result_dir)

print("\nNext step: Pocket property extraction and ranking.")
