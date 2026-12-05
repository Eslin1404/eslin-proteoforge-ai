import os
import urllib.request
import subprocess
import shutil

from Bio.PDB import (
    PDBParser,
    PDBIO,
    Select,
    is_aa
)

from pdbfixer import PDBFixer

from openmm import (
    unit,
    VerletIntegrator
)

from openmm.app import (
    PDBFile,
    ForceField,
    Simulation,
    NoCutoff,
    HBonds
)


# =====================================================
# GENERAL-PURPOSE PROTEIN PREPARATION MODULE
# =====================================================

BASE_DIR = os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))
)

print("\n==============================================")
print("       GENERAL PROTEIN PREPARATION")
print("==============================================")


# =====================================================
# HELPER FUNCTIONS
# =====================================================

def get_protein_chains(pdb_file):

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("PROTEIN", pdb_file)

    protein_chains = []

    for chain in structure[0]:

        residues = [
            residue for residue in chain
            if is_aa(residue, standard=False)
        ]

        if residues:
            protein_chains.append(chain.id)

    return protein_chains


def validate_chains(pdb_file, expected_chains, stage):

    if not os.path.isfile(pdb_file):
        raise RuntimeError(
            f"{stage}: output file does not exist."
        )

    observed_chains = get_protein_chains(pdb_file)

    missing = [
        chain for chain in expected_chains
        if chain not in observed_chains
    ]

    if missing:

        raise RuntimeError(
            f"\nCHAIN VALIDATION FAILED at {stage}!\n"
            f"Expected chains: {expected_chains}\n"
            f"Observed chains: {observed_chains}\n"
            f"Missing chains: {missing}"
        )

    print(f"\n{stage}: CHAIN VALIDATION PASSED")
    print("Expected chains:", expected_chains)
    print("Observed chains:", observed_chains)


def save_openmm_structure(topology, positions, filename):

    with open(filename, "w") as output:

        PDBFile.writeFile(
            topology,
            positions,
            output,
            keepIds=True
        )


# =====================================================
# 1. GET PDB ID
# =====================================================

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if len(pdb_id) != 4 or not pdb_id.isalnum():

    raise ValueError(
        "Enter a valid four-character PDB ID."
    )


# =====================================================
# 2. CREATE TARGET OUTPUT DIRECTORY
# =====================================================

output_dir = os.path.join(
    BASE_DIR,
    "output",
    pdb_id
)

os.makedirs(output_dir, exist_ok=True)

pdb_file = os.path.join(
    output_dir,
    f"{pdb_id}.pdb"
)


# =====================================================
# 3. DOWNLOAD OR REUSE PDB FILE
# =====================================================

if os.path.isfile(pdb_file) and os.path.getsize(pdb_file) > 0:

    answer = input(
        "\nExisting PDB found. Reuse it? (y/n): "
    ).strip().lower()

    if answer != "y":

        pdb_url = (
            f"https://files.rcsb.org/download/{pdb_id}.pdb"
        )

        print("\nDownloading PDB structure...")

        urllib.request.urlretrieve(
            pdb_url,
            pdb_file
        )

else:

    pdb_url = (
        f"https://files.rcsb.org/download/{pdb_id}.pdb"
    )

    print("\nDownloading PDB structure...")

    try:

        urllib.request.urlretrieve(
            pdb_url,
            pdb_file
        )

    except Exception as error:

        raise RuntimeError(
            f"PDB download failed: {error}"
        )

if not os.path.isfile(pdb_file) or os.path.getsize(pdb_file) == 0:

    raise RuntimeError("Downloaded PDB file is missing or empty.")

print("PDB structure:", pdb_file)


# =====================================================
# 4. DETECT PROTEIN CHAINS
# =====================================================

print("\nDetecting protein chains...")

protein_chains = get_protein_chains(pdb_file)

if not protein_chains:

    raise RuntimeError(
        "No protein chains were detected in this structure."
    )

print("\nAvailable protein chains:")

for chain in protein_chains:
    print("Chain:", chain)


# =====================================================
# 5. USER CHAIN SELECTION
# =====================================================

selected_input = input(
    "\nEnter protein chain IDs separated by commas: "
).strip()

selected_chains = list(dict.fromkeys(
    chain.strip()
    for chain in selected_input.split(",")
    if chain.strip()
))

if not selected_chains:

    raise ValueError("Select at least one protein chain.")

invalid_chains = [
    chain for chain in selected_chains
    if chain not in protein_chains
]

if invalid_chains:

    raise ValueError(
        f"Invalid protein chains: {invalid_chains}"
    )

print("\nSelected protein chains:", selected_chains)


# =====================================================
# 6. EXTRACT SELECTED PROTEIN CHAINS
# =====================================================

print("\nExtracting selected protein chains...")

parser = PDBParser(QUIET=True)

structure = parser.get_structure(
    pdb_id,
    pdb_file
)


class ProteinChainSelector(Select):

    def accept_chain(self, chain):

        return chain.id in selected_chains

    def accept_residue(self, residue):

        return is_aa(residue, standard=False)


selected_file = os.path.join(
    output_dir,
    f"{pdb_id}_selected_protein.pdb"
)

io = PDBIO()

io.set_structure(structure)

io.save(
    selected_file,
    ProteinChainSelector()
)

validate_chains(
    selected_file,
    selected_chains,
    "Selected protein extraction"
)


# =====================================================
# 7. COUNT PROTEIN RESIDUES AND ATOMS
# =====================================================

selected_structure = parser.get_structure(
    "SELECTED",
    selected_file
)

residue_count = 0
atom_count = 0

for chain in selected_structure[0]:

    for residue in chain:

        if is_aa(residue, standard=False):

            residue_count += 1
            atom_count += len(residue)

print("\nSelected protein information:")
print("Chains:", selected_chains)
print("Residues:", residue_count)
print("Atoms:", atom_count)


# =====================================================
# 8. START PDBFIXER
# =====================================================

print("\nStarting PDBFixer...")

fixer = PDBFixer(
    filename=selected_file
)


# =====================================================
# 9. DETECT MISSING RESIDUES
# =====================================================

print("\nDetecting missing residues...")

fixer.findMissingResidues()

missing_residues = fixer.missingResidues

if missing_residues:

    print("\nMissing residues detected:")

    for key, residue_names in missing_residues.items():

        chain_index, residue_index = key

        print(
            "Chain index:",
            chain_index,
            "Position:",
            residue_index,
            "Residues:",
            residue_names
        )

    answer = input(
        "\nReconstruct missing residues? (y/n): "
    ).strip().lower()

    if answer != "y":

        fixer.missingResidues = {}

        print("Missing-residue reconstruction skipped.")

    else:

        print("Missing-residue reconstruction enabled.")

else:

    print("No missing residues detected.")


# =====================================================
# 10. DETECT AND REPAIR MISSING ATOMS
# =====================================================

print("\nDetecting missing atoms...")

fixer.findMissingAtoms()

missing_atom_count = sum(
    len(atoms)
    for atoms in fixer.missingAtoms.values()
)

print(
    "Missing atom groups detected:",
    missing_atom_count
)

print("\nRepairing protein structure...")

fixer.addMissingAtoms()


# =====================================================
# 11. SAVE REPAIRED PROTEIN
# =====================================================

repaired_file = os.path.join(
    output_dir,
    f"{pdb_id}_repaired.pdb"
)

save_openmm_structure(
    fixer.topology,
    fixer.positions,
    repaired_file
)

validate_chains(
    repaired_file,
    selected_chains,
    "Protein repair"
)


# =====================================================
# 12. ADD HYDROGEN ATOMS
# =====================================================

print("\nAdding hydrogen atoms...")

pH = 7.4

fixer.addMissingHydrogens(
    pH=pH
)

hydrogen_file = os.path.join(
    output_dir,
    f"{pdb_id}_hydrogenated.pdb"
)

save_openmm_structure(
    fixer.topology,
    fixer.positions,
    hydrogen_file
)

validate_chains(
    hydrogen_file,
    selected_chains,
    "Hydrogen addition"
)


# =====================================================
# 13. CREATE AMBER14 FORCE FIELD
# =====================================================

print("\nLoading AMBER14 force field...")

forcefield = ForceField(
    "amber14-all.xml"
)

system = forcefield.createSystem(
    fixer.topology,
    nonbondedMethod=NoCutoff,
    constraints=HBonds
)


# =====================================================
# 14. CREATE SIMULATION
# =====================================================

integrator = VerletIntegrator(
    0.001 * unit.picoseconds
)

simulation = Simulation(
    fixer.topology,
    system,
    integrator
)

simulation.context.setPositions(
    fixer.positions
)


# =====================================================
# 15. INITIAL ENERGY
# =====================================================

initial_state = simulation.context.getState(
    getEnergy=True
)

initial_energy = initial_state.getPotentialEnergy()

print("\nInitial potential energy:")
print(initial_energy)


# =====================================================
# 16. ENERGY MINIMIZATION
# =====================================================

print("\nStarting energy minimization...")

simulation.minimizeEnergy(
    maxIterations=1000
)

final_state = simulation.context.getState(
    getEnergy=True,
    getPositions=True
)

final_energy = final_state.getPotentialEnergy()

print("\nFinal potential energy:")
print(final_energy)


# =====================================================
# 17. SAVE FINAL MINIMIZED PROTEIN
# =====================================================

final_pdb_file = os.path.join(
    output_dir,
    f"{pdb_id}_final.pdb"
)

save_openmm_structure(
    simulation.topology,
    final_state.getPositions(),
    final_pdb_file
)

validate_chains(
    final_pdb_file,
    selected_chains,
    "Energy minimization"
)


# =====================================================
# 18. GENERATE RECEPTOR PDBQT
# =====================================================

print("\nStarting Meeko receptor preparation...")

meeko_path = shutil.which(
    "mk_prepare_receptor.py"
)

if not meeko_path:

    raise RuntimeError(
        "mk_prepare_receptor.py was not found in PATH."
    )

receptor_file = os.path.join(
    output_dir,
    f"{pdb_id}_receptor.pdbqt"
)

command = [
    meeko_path,
    "--read_pdb",
    final_pdb_file,
    "--write_pdbqt",
    receptor_file
]

result = subprocess.run(
    command,
    capture_output=True,
    text=True
)

print(result.stdout)

if result.returncode != 0:

    print(result.stderr)

    raise RuntimeError(
        "Meeko receptor preparation failed."
    )


# =====================================================
# 19. VALIDATE FINAL FILES
# =====================================================

print("\nValidating final structures...")

validate_chains(
    final_pdb_file,
    selected_chains,
    "Final PDB validation"
)

if not os.path.isfile(receptor_file):

    raise RuntimeError(
        "Receptor PDBQT was not generated."
    )

if os.path.getsize(receptor_file) == 0:

    raise RuntimeError(
        "Receptor PDBQT file is empty."
    )

with open(receptor_file) as file:

    atom_lines = [
        line for line in file
        if line.startswith(("ATOM  ", "HETATM"))
    ]

if not atom_lines:

    raise RuntimeError(
        "No receptor atoms found in PDBQT."
    )

print("Final PDB: PASS")
print("Receptor PDBQT: PASS")
print("PDBQT atom records:", len(atom_lines))


# =====================================================
# 20. FINAL REPORT
# =====================================================

print("\n==============================================")
print("       PROTEIN PREPARATION COMPLETED")
print("==============================================")

print("\nPDB ID:", pdb_id)
print("Selected chains:", selected_chains)
print("Protein residues:", residue_count)
print("Initial energy:", initial_energy)
print("Final energy:", final_energy)

print("\nFinal PDB:")
print(final_pdb_file)

print("\nFinal receptor PDBQT:")
print(receptor_file)

print("\nIntermediate files retained in:")
print(output_dir)

print("\nAll preparation checks passed.")
