# Eslin ProteoForge AI

<<<<<<< HEAD
**From Protein Structure to Drug Discovery.**
=======
![Eslin ProteoForge AI - CADD Workflow](assets/images/proteoforge-banner.png)


**From Protein Structure to Drug Discovery**
>>>>>>> b04d116 (Remove payment and Razorpay integration)

An Ubuntu-based, Python command-line toolkit for computational drug discovery (CADD), protein structure preparation, binding-pocket analysis, ligand preparation, molecular docking, protein–ligand interaction analysis, and preliminary ADME screening.

Developed by **Eslin**.

> **Research tool:** ProteoForge AI supports computational research and educational workflows. Its outputs are predictions and require expert interpretation and experimental validation.

---

## Overview

Eslin ProteoForge AI brings key stages of a structure-based drug-discovery workflow into one modular application. It is designed for students, researchers, and bioinformatics users working with protein structures and small-molecule ligands.

The project connects protein preparation and binding-site analysis with compound retrieval, ligand processing, docking, interaction analysis, and report generation.

## Main CADD Workflow

| Stage | Module / task | Purpose |
|---|---|---|
| 1 | Target identification | Define the protein target for a study |
| 2 | Protein structure retrieval | Obtain a protein structure for analysis |
| 3 | Protein quality assessment | Inspect structural quality before downstream work |
| 4 | Protein preparation | Prepare the protein structure for computational analysis |
| 5 | Binding-pocket detection and analysis | Identify and examine potential ligand-binding pockets |
| 6 | Compound retrieval | Retrieve small molecules, including compounds from PubChem |
| 7 | Compound cleaning | Check and process retrieved compound records |
| 8 | Ligand preparation | Prepare ligand structures for docking |
| 9 | Molecular docking | Estimate protein–ligand binding poses and docking scores |
| 10 | Protein–ligand interaction analysis | Examine contacts between the protein and docked ligands |
| 11 | ADME prediction | Perform preliminary physicochemical and ADME screening |
| 12 | Final report generation | Organize computational results into reports |

The command-line menu also provides an option to run the complete workflow.

## Key Research Areas

- Computer-aided drug design (CADD)
- Structure-based drug design (SBDD)
- Computational drug discovery
- Protein structure preparation and protein preparation
- Protein binding-site and binding-pocket detection
- Ligand and small-molecule preparation
- PubChem compound retrieval
- Molecular docking and virtual screening
- Protein–ligand interaction analysis
- Preliminary ADME and drug-likeness screening
- Bioinformatics and cheminformatics

## Technologies

- **Python** — workflow and application logic
- **RDKit** — cheminformatics and molecular processing
- **Meeko** — ligand preparation for docking workflows
- **AutoDock Vina** — molecular docking
- **Open Babel** — molecular file conversion and preparation
- **PDBFixer** — protein structure preparation
- **Biopython** — biological structure and sequence handling
- **Gemmi** — macromolecular structure handling
- **SciPy / NumPy / pandas** — scientific computing and data handling
- **PubChem** — small-molecule compound data source

## Installation

The initial development environment is Ubuntu Linux.

### 1. Clone the repository

```bash
git clone https://github.com/Eslin1404/eslin-proteoforge-ai.git
cd eslin-proteoforge-ai
```

### 2. Create and activate a Python environment

```bash
python3 -m venv protein_env
source protein_env/bin/activate
```

### 3. Install dependencies

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

Some scientific tools or libraries may require additional system-level installation or configuration depending on your Ubuntu version.

### 4. Launch ProteoForge AI

```bash
python backend/main.py
```

## Repository Structure

- `backend/` — workflow modules and command-line application
- `data/` — local input-data location (research datasets are not included)
- `reports/` — local generated-report location
- `docs/` — project documentation
- `tests/` — test location

Your actual local directory contents may evolve as the project develops.

## Intended Users

- Bioinformatics and cheminformatics students
- Computational biology researchers
- Drug-discovery and CADD learners
- Researchers exploring protein–ligand docking workflows
- Users learning protein preparation, ligand preparation, PubChem retrieval, and virtual screening

## Scientific Scope and Limitations

- Molecular docking scores are computational estimates; they are not experimental proof of binding, affinity, efficacy, or biological activity.
- A predicted docking pose or geometric contact does not by itself establish a specific chemical interaction.
- Preliminary ADME or drug-likeness descriptors do not establish safety, bioavailability, or clinical suitability.
- Results depend on input structure quality, protonation, preparation choices, ligand state, search settings, and interpretation.
- The project does not claim an experimentally validated machine-learning model.
- Experimental validation and expert review are required before drawing biological or therapeutic conclusions.

## Contributing and Feedback

Suggestions, bug reports, and scientific workflow feedback are welcome through GitHub Issues. When reporting a problem, include the operating system, Python version, the command or workflow stage, and a reproducible error message. Do not upload private research data, credentials, or sensitive files.

## License

This project is licensed under the **MIT License**. Anyone may use, copy, modify, distribute, and use the software commercially, subject to the conditions in the [LICENSE](LICENSE) file. The copyright and licence notice must be retained in copies or substantial portions of the software.

## Developer

**Eslin**  
**Eslin ProteoForge AI**  
*From Protein Structure to Drug Discovery.*

---

## Search Keywords

CADD, computer-aided drug design, computational drug discovery, drug discovery software, bioinformatics, cheminformatics, structure-based drug design, SBDD, protein preparation, protein structure preparation, protein structure analysis, binding pocket detection, binding site analysis, ligand preparation, ligand optimization workflow, small molecule, PubChem, PubChem compound retrieval, molecular docking, AutoDock Vina, virtual screening, protein-ligand interaction, ADME prediction, drug-likeness, RDKit, Meeko, Open Babel, PDBFixer, Python drug discovery pipeline.
