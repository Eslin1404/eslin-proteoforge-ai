#!/usr/bin/env python3

"""
AI DRUG DISCOVERY PLATFORM
Main Workflow Controller
"""

import sys
import subprocess
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
MODULE_DIR = BASE_DIR / "backend" / "modules"

WORKFLOW = {
    1: {
        "name": "Target Identification",
        "modules": ["target_identification.py"]
    },
    2: {
        "name": "Protein Structure Retrieval",
        "modules": ["protein_structure_retrieval.py"]
    },
    3: {
        "name": "Protein Quality Assessment",
        "modules": ["protein_quality_assessment.py"]
    },
    4: {
        "name": "Protein Preparation",
        "modules": ["protein-preparation.py"]
    },
    5: {
        "name": "Binding Pocket Detection and Analysis",
        "modules": [
            "pocket_detection.py",
            "pocket_analysis.py",
            "pocket_environment_analysis.py",
            "pocket_residue_analysis.py"
        ]
    },
    6: {
        "name": "Compound Retrieval",
        "modules": ["pubchem_compound_retriever.py"]
    },
    7: {
        "name": "Compound Cleaning",
        "modules": ["compound_cleaner.py"]
    },
    8: {
        "name": "Ligand Preparation",
        "modules": ["ligand_prepare.py"]
    },
    9: {
        "name": "Molecular Docking",
        "modules": [
            "docking_box_generator.py",
            "molecular_docking.py"
        ]
    },
    10: {
        "name": "Protein-Ligand Interaction Analysis",
        "modules": [
            "protein_ligand_interactions.py",
            "ligand_interaction_analysis.py",
            "comparative_interaction_analysis.py"
        ]
    },
    11: {
        "name": "ADME Prediction",
        "modules": ["adme_prediction.py"]
    },
    12: {
        "name": "Final Report Generation",
        "modules": ["final_report_generator.py"]
    }
}


def display_menu():
    print("\n")
    print("=" * 65)
    print("              AI DRUG DISCOVERY PLATFORM")
    print("=" * 65)
    print("                  MAIN WORKFLOW")
    print("-" * 65)

    for number, stage in WORKFLOW.items():
        print(f"{number:2}. {stage['name']}")

    print("-" * 65)
    print("13. Run Complete Workflow")
    print(" 0. Exit")
    print("=" * 65)


def run_module(module_name):

    module_path = MODULE_DIR / module_name

    if not module_path.is_file():
        print(f"\nERROR: Module not found: {module_name}")
        return False

    print("\n" + "=" * 65)
    print(f"RUNNING MODULE: {module_name}")
    print("=" * 65)

    try:
        result = subprocess.run(
            [sys.executable, str(module_path)],
            cwd=BASE_DIR
        )

        if result.returncode != 0:
            print(f"\nFAILED: {module_name}")
            return False

        print(f"\nCOMPLETED: {module_name}")
        return True

    except KeyboardInterrupt:
        print("\nExecution interrupted.")
        return False

    except Exception as error:
        print(f"\nERROR: {error}")
        return False


def run_stage(stage_number):

    stage = WORKFLOW[stage_number]

    print("\n" + "=" * 65)
    print(f"WORKFLOW STAGE {stage_number}")
    print(stage["name"])
    print("=" * 65)

    for module in stage["modules"]:

        success = run_module(module)

        if not success:
            print("\nSTAGE STOPPED DUE TO MODULE ERROR.")
            return False

    print("\n" + "=" * 65)
    print(f"STAGE {stage_number} COMPLETED")
    print("=" * 65)

    return True


def run_complete_workflow():

    print("\nStarting Complete AI Drug Discovery Workflow")

    for stage_number in WORKFLOW:

        success = run_stage(stage_number)

        if not success:
            print(f"\nWORKFLOW STOPPED AT STAGE {stage_number}")
            return

    print("\n" + "=" * 65)
    print("COMPLETE AI DRUG DISCOVERY WORKFLOW FINISHED")
    print("=" * 65)


def main():

    print("\nWelcome to AI Drug Discovery Platform!")

    while True:

        display_menu()

        choice = input("\nSelect workflow stage (0-13): ").strip()

        if choice == "0":

            print("\nThank you for using AI Drug Discovery Platform.")
            break

        elif choice == "13":

            confirm = input(
                "\nRun all 12 workflow stages? (yes/no): "
            ).strip().lower()

            if confirm == "yes":
                run_complete_workflow()
            else:
                print("\nWorkflow cancelled.")

        elif choice.isdigit() and int(choice) in WORKFLOW:

            run_stage(int(choice))

        else:

            print("\nInvalid selection. Choose 0-13.")


if __name__ == "__main__":

    try:
        main()

    except KeyboardInterrupt:
        print("\nProgram stopped by user.")
