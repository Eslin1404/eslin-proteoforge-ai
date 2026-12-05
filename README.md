# Eslin ProteoForge AI

**From Protein Structure to Drug Discovery**

Developed by **Eslin**

Eslin ProteoForge AI is an integrated computational drug-discovery
platform for protein-based molecular research.

## Main Workflow

1. Target Identification
2. Protein Structure Retrieval
3. Protein Quality Assessment
4. Protein Preparation
5. Binding Pocket Detection and Analysis
6. Compound Retrieval
7. Compound Cleaning
8. Ligand Preparation
9. Molecular Docking
10. Protein-Ligand Interaction Analysis
11. ADME Prediction
12. Final Report Generation

The application also provides an option to run the complete workflow.

## Technologies

- Python
- RDKit
- Meeko
- AutoDock Vina
- Open Babel
- SciPy
- PDBFixer
- PubChem

## Installation

Ubuntu Linux is the initial development platform.

Create a virtual environment:

    python3 -m venv protein_env
    source protein_env/bin/activate

Install dependencies:

    pip install -r requirements.txt

Run the application:

    python backend/main.py

## Scientific Limitations

Docking scores are computational predictions, not experimental proof
of binding or biological activity.

Geometric protein-ligand contacts do not automatically establish
specific chemical interactions.

Descriptor-based ADME screening is preliminary and does not replace
experimental studies.

The software does not claim an experimentally validated
machine-learning model.

## Developer

**Eslin**

Project: Eslin ProteoForge AI

Tagline: From Protein Structure to Drug Discovery.
