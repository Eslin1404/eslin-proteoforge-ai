# Eslin ProteoForge AI

<p align="center">
  <strong>Computational Drug Discovery • Computer-Aided Drug Design • Bioinformatics</strong>
</p>

<p align="center">
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai/stargazers"><img alt="GitHub stars" src="https://img.shields.io/github/stars/Eslin1404/eslin-proteoforge-ai?style=for-the-badge&logo=github"></a>
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai/network/members"><img alt="GitHub forks" src="https://img.shields.io/github/forks/Eslin1404/eslin-proteoforge-ai?style=for-the-badge&logo=github"></a>
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai/blob/main/LICENSE"><img alt="MIT License" src="https://img.shields.io/github/license/Eslin1404/eslin-proteoforge-ai?style=for-the-badge"></a>
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai/issues"><img alt="GitHub issues" src="https://img.shields.io/github/issues/Eslin1404/eslin-proteoforge-ai?style=for-the-badge"></a>
</p>

<p align="center">
  <img src="assets/images/proteoforge-banner.png" alt="Eslin ProteoForge AI computational drug discovery workflow" width="100%">
</p>

<p align="center">
  <em>From Protein Structure to Drug Discovery.</em>
</p>

**Eslin ProteoForge AI** is a Python-based research toolkit for computational drug discovery and computer-aided drug design (CADD). Its workflow brings together protein target identification, structure retrieval and preparation, binding-pocket analysis, compound retrieval, ligand preparation, molecular docking, protein–ligand interaction analysis, preliminary ADME screening, and report generation.

**Developer:** Eslin · **Primary platform:** Ubuntu Linux · **Language:** Python

> **Research-use notice:** This software provides computational analyses and estimates. Docking scores, predicted poses, interaction patterns, and ADME or drug-likeness estimates are not experimental evidence of binding, efficacy, safety, or clinical suitability. Results require scientific review and appropriate experimental validation.

---

## Navigation

- [Overview](#overview)
- [Workflow](#workflow)
- [Features](#features)
- [Technology](#technology)
- [Installation](#installation)
- [Run the application](#run-the-application)
- [Repository layout](#repository-layout)
- [Scientific limitations](#scientific-limitations)
- [Contributing](#contributing)
- [Citation](#citation)
- [License](#license)

## Overview

ProteoForge AI is designed to organize common stages of structure-based drug discovery in a modular Python command-line application. Users can run an individual workflow stage or launch the complete sequence through the main controller.

The project is intended for bioinformatics learners, cheminformatics students, and computational drug-discovery researchers. It is a research software project, not a clinically validated drug-selection system.

## Workflow

| Stage | Analysis | Purpose |
|---:|---|---|
| 1 | Target identification | Identify a protein target for investigation |
| 2 | Protein structure retrieval | Retrieve a structure for downstream analysis |
| 3 | Protein quality assessment | Inspect structural quality and potential issues |
| 4 | Protein preparation | Prepare the selected protein structure |
| 5 | Binding-pocket analysis | Detect and characterize potential binding pockets |
| 6 | Compound retrieval | Retrieve small molecules, including PubChem records |
| 7 | Compound cleaning | Validate and standardize molecular structures |
| 8 | Ligand preparation | Prepare ligand structures for docking |
| 9 | Molecular docking | Generate candidate poses and computational scores |
| 10 | Interaction analysis | Examine contacts in predicted protein–ligand complexes |
| 11 | ADME screening | Perform preliminary drug-likeness and ADME assessment |
| 12 | Report generation | Organize computational findings into reports |

## Features

- Protein target identification and structure retrieval
- Protein structure quality assessment and preparation
- Binding-site, pocket-environment, and residue analysis
- PubChem small-molecule retrieval
- Compound validation and standardization
- Ligand preparation for molecular docking
- AutoDock Vina docking workflow
- Protein–ligand and comparative interaction analysis
- Preliminary ADME and drug-likeness screening
- Computational report generation

## Technology

| Tool or resource | Role |
|---|---|
| Python | Workflow and application logic |
| RDKit | Molecular structure processing and cheminformatics |
| AutoDock Vina | Molecular docking |
| Meeko | Ligand preparation for docking |
| Open Babel | Molecular format conversion |
| PDBFixer | Protein structure preparation |
| Biopython | Sequence and structural bioinformatics |
| Gemmi | Macromolecular structure handling |
| NumPy, SciPy, pandas | Scientific and tabular data processing |
| PubChem | Small-molecule information and compound records |

Some tools, including AutoDock Vina and Open Babel, may need to be installed separately at the operating-system level.

## Installation

These instructions describe a basic Ubuntu setup. Exact system dependencies can vary by Ubuntu and Python version.

### 1. Clone the repository

```bash
git clone https://github.com/Eslin1404/eslin-proteoforge-ai.git
cd eslin-proteoforge-ai
```

### 2. Create a virtual environment

```bash
python3 -m venv protein_env
source protein_env/bin/activate
```

### 3. Install Python dependencies

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

### 4. Install external command-line tools

Install and configure the required external scientific tools for your operating system. Confirm that the executables required by the workflow are available on your `PATH` before running the corresponding stages.

## Run the application

Start the workflow menu from the repository root:

```bash
python backend/main.py
```

Select an individual workflow stage from the menu, or choose the complete workflow when you are ready to run all stages.

## Repository layout

```text
eslin-proteoforge-ai/
├── assets/
│   └── images/
│       └── proteoforge-banner.png
├── backend/
│   ├── main.py
│   └── modules/
├── data/              # Local working data; do not commit research datasets
├── docs/              # Project documentation
├── frontend/          # Frontend project area
├── reports/           # Local generated reports
├── tests/             # Test project area
├── .env.example
├── .gitignore
├── CITATION.cff
├── CONTRIBUTING.md
├── LICENSE
├── README.md
├── requirements.txt
└── SECURITY.md
```

The data, reports, and frontend directories are project areas; their presence does not imply that every planned component is already implemented.

## Scientific limitations

- Docking scores are computational scoring-function outputs, not measured binding affinities.
- A predicted pose or geometric contact does not independently prove a chemical interaction.
- Drug-likeness and ADME estimates do not establish safety, bioavailability, or clinical suitability.
- Results depend on input structure quality, ligand representation, protonation, preparation choices, and computational settings.
- No clinically validated prediction capability or experimentally validated machine-learning model is claimed by this README.
- Computational findings should be reviewed by qualified researchers and validated experimentally where appropriate.

## Contributing

Suggestions, bug reports, and workflow feedback are welcome. Please read [CONTRIBUTING.md](CONTRIBUTING.md) before opening an issue. Use the repository's [Issues](https://github.com/Eslin1404/eslin-proteoforge-ai/issues) page for project discussions.

Do not upload private research datasets, credentials, personal information, or sensitive files to public issues or pull requests.

## Citation

If you use this software in academic work, please cite it using the metadata in [CITATION.cff](CITATION.cff). GitHub can display this citation information on the repository page.

## License

Distributed under the [MIT License](LICENSE).

---

<p align="center">
  <strong>Eslin ProteoForge AI</strong><br>
  Developed by Eslin<br>
  <a href="https://github.com/Eslin1404">GitHub profile</a> ·
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai">Project repository</a> ·
  <a href="https://github.com/Eslin1404/eslin-proteoforge-ai/issues">Report an issue</a>
</p>
