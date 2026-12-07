# Eslin ProteoForge AI
## Python-Based CADD and Computational Drug Discovery Toolkit

![Eslin ProteoForge AI computational drug discovery workflow](Eslin%20ProteoForge%20AI%20CADD%20Workflow.png)

**Eslin ProteoForge AI** is a Python-based computational drug discovery and computer-aided drug design (CADD) toolkit. It brings together protein target identification, protein structure retrieval and preparation, binding-pocket analysis, small-molecule retrieval from PubChem, ligand preparation, molecular docking, protein–ligand interaction analysis, preliminary ADME screening, and research report generation.

**Project:** Eslin ProteoForge AI  
**Developer:** Eslin  
**Platform:** Ubuntu Linux  
**Language:** Python  
**Repository:** [Eslin1404/eslin-proteoforge-ai](https://github.com/Eslin1404/eslin-proteoforge-ai)

> **Research and education software:** ProteoForge AI provides computational workflows and predictions. Docking scores, predicted poses, interaction analyses, and physicochemical or ADME estimates are not experimental proof of binding, efficacy, safety, or clinical suitability. Expert interpretation and experimental validation are required.

---

## What is Eslin ProteoForge AI?

Eslin ProteoForge AI is an open-source-style research software project focused on **computer-aided drug design (CADD)**, **structure-based drug design (SBDD)**, **bioinformatics**, and **cheminformatics**. It is intended to help students and researchers organize common computational stages involved in exploring protein–small-molecule interactions.

The application uses a modular Python command-line workflow. Users can run individual stages or start the complete workflow through the main controller.

## Main computational drug discovery workflow

| Stage | Workflow module | Purpose |
|---|---|---|
| 1 | Target identification | Identify a protein target for a study |
| 2 | Protein structure retrieval | Retrieve a protein structure for analysis |
| 3 | Protein quality assessment | Inspect structural quality before downstream processing |
| 4 | Protein preparation | Prepare a protein structure for computational analysis |
| 5 | Binding-pocket detection and analysis | Detect and characterize potential binding pockets |
| 6 | Compound retrieval | Retrieve small molecules, including PubChem compounds |
| 7 | Compound cleaning | Standardize and validate compound structures |
| 8 | Ligand preparation | Prepare ligand structures for docking |
| 9 | Molecular docking | Estimate possible protein–ligand poses and docking scores |
| 10 | Protein–ligand interaction analysis | Examine contacts in predicted complexes |
| 11 | ADME prediction | Perform preliminary drug-likeness and ADME screening |
| 12 | Final report generation | Organize computational results into reports |

The workflow can be started with:

```bash
python backend/main.py
```

## Main features

- Protein target identification
- Protein structure retrieval and quality assessment
- Protein structure preparation
- Binding-site and binding-pocket detection
- Pocket environment and residue analysis
- PubChem small-molecule retrieval
- Compound cleaning and molecular standardization
- Ligand preparation for molecular docking
- AutoDock Vina docking workflow
- Protein–ligand interaction analysis
- Comparative interaction analysis
- Preliminary ADME and drug-likeness screening
- Computational result and report generation

## Technologies and scientific resources

- **Python** — application and workflow logic
- **RDKit** — cheminformatics and molecular structure processing
- **AutoDock Vina** — molecular docking
- **Meeko** — ligand preparation for docking
- **Open Babel** — molecular file conversion and preparation
- **PDBFixer** — protein structure preparation
- **Biopython** — biological sequence and structure handling
- **Gemmi** — macromolecular structure handling
- **NumPy, SciPy, and pandas** — scientific computing and data handling
- **PubChem** — small-molecule compound information

## Installation on Ubuntu

### 1. Clone the repository

```bash
git clone https://github.com/Eslin1404/eslin-proteoforge-ai.git
cd eslin-proteoforge-ai
```

### 2. Create and activate a virtual environment

```bash
python3 -m venv protein_env
source protein_env/bin/activate
```

### 3. Install Python dependencies

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

Some scientific tools may require separate system-level installation and configuration depending on the Ubuntu version and hardware.

### 4. Run ProteoForge AI

```bash
python backend/main.py
```

## Repository structure

```text
eslin-proteoforge-ai/
├── backend/
│   ├── main.py
│   └── modules/
├── data/          # Local input and working-data location
├── docs/          # Documentation
├── frontend/      # Frontend project area
├── reports/       # Local generated reports
├── tests/         # Test project area
├── requirements.txt
├── LICENSE
└── README.md
```

Research datasets, private protein structures, ligand libraries, and generated research results should remain local and should not be committed to the public repository.

## Intended users and applications

Eslin ProteoForge AI is intended for:

- Bioinformatics and cheminformatics students
- Computational biology and drug-discovery researchers
- CADD and structure-based drug-design learners
- Researchers exploring protein preparation and binding pockets
- Users learning molecular docking and virtual screening
- Users studying predicted protein–ligand interactions and preliminary ADME properties

## Scientific scope and limitations

- Molecular docking scores are computational estimates and should not be interpreted as measured binding affinities.
- A predicted docking pose or geometric contact does not independently establish a specific chemical interaction.
- Descriptor-based drug-likeness and preliminary ADME estimates do not establish safety, bioavailability, or clinical suitability.
- Results depend on the quality of the input protein structure, ligand state, protonation, preparation choices, and computational settings.
- The project does not claim a clinically validated prediction system or an experimentally validated machine-learning model.
- Computational findings require expert review and appropriate experimental validation.

## Contributing and feedback

Bug reports, suggestions, and scientific workflow feedback are welcome through [GitHub Issues](https://github.com/Eslin1404/eslin-proteoforge-ai/issues). Include the operating system, Python version, workflow stage, and a reproducible error message when reporting a software issue.

Do not post credentials, private research datasets, personal information, or sensitive files in public issues.

## License

This project is distributed under the MIT License. See [LICENSE](LICENSE) for the terms.

## Project and developer

**Eslin ProteoForge AI**  
Developed by **Eslin**  
*From Protein Structure to Drug Discovery.*

Project repository: https://github.com/Eslin1404/eslin-proteoforge-ai

## Search terms

Eslin ProteoForge AI, ProteoForge AI GitHub, Eslin AI drug discovery, Python drug discovery software, computational drug discovery toolkit, computer-aided drug design, CADD software, structure-based drug design, SBDD, bioinformatics drug discovery, cheminformatics, protein preparation, protein structure analysis, protein binding pocket detection, PubChem compound retrieval, ligand preparation, AutoDock Vina, molecular docking, virtual screening, protein–ligand interaction analysis, RDKit, Meeko, Open Babel, PDBFixer, preliminary ADME screening.
