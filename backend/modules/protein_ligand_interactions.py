#!/usr/bin/env python3

"""
Module 15: General-Purpose Protein-Ligand Interaction Analysis

Workflow:
1. Read a prepared protein PDB structure.
2. Read docked ligand PDBQT files.
3. Convert each first docking pose to PDB using Open Babel.
4. Combine protein and ligand into a complex.
5. Run PLIP on each complex.
6. Parse PLIP XML reports.
7. Generate individual and combined CSV/text reports.

Requirements:
- Open Babel
- PLIP
- Python standard library
"""

from pathlib import Path
import csv
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET


# ---------------------------------------------------------
# 1. CHECK REQUIRED PROGRAMS
# ---------------------------------------------------------

def check_program(program):
    """Check whether an external program is available."""

    path = shutil.which(program)

    if path is None:
        raise RuntimeError(
            f"{program} was not found. "
            f"Please install or activate the required environment."
        )

    return path


# ---------------------------------------------------------
# 2. READ PROTEIN STRUCTURE
# ---------------------------------------------------------

def read_protein_records(protein_file):
    """
    Read protein ATOM/HETATM and TER records.

    END and existing CONECT records are excluded because
    the ligand will be added as a new component.
    """

    records = []

    with open(protein_file, "r") as handle:
        for line in handle:

            if line.startswith(("ATOM  ", "HETATM", "TER   ")):
                records.append(line.rstrip("\n"))

    if not records:
        raise ValueError("No protein atom records found.")

    return records


# ---------------------------------------------------------
# 3. FIND NEXT AVAILABLE ATOM SERIAL NUMBER
# ---------------------------------------------------------

def get_next_serial(records):
    """Find a serial number that does not conflict with protein atoms."""

    serials = []

    for line in records:

        if line.startswith(("ATOM  ", "HETATM", "TER   ")):
            try:
                serials.append(int(line[6:11]))
            except ValueError:
                continue

    if not serials:
        return 1

    return max(serials) + 1


# ---------------------------------------------------------
# 4. CONVERT DOCKED LIGAND TO PDB
# ---------------------------------------------------------

def convert_ligand(ligand_file, converted_file, obabel):
    """
    Convert the first docking pose from PDBQT to PDB.

    Only the first pose is analysed in this module.
    """

    command = [
        obabel,
        str(ligand_file),
        "-O",
        str(converted_file),
        "-f", "1",
        "-l", "1"
    ]

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"Open Babel conversion failed:\n{result.stderr}"
        )

    if not converted_file.exists() or converted_file.stat().st_size == 0:
        raise RuntimeError("Open Babel did not produce a valid PDB file.")

    ligand_atoms = []

    with open(converted_file, "r") as handle:
        for line in handle:

            if line.startswith(("ATOM  ", "HETATM")):
                ligand_atoms.append(line.rstrip("\n"))

    if not ligand_atoms:
        raise ValueError("No ligand atoms were found after conversion.")

    return ligand_atoms


# ---------------------------------------------------------
# 5. CREATE PROTEIN-LIGAND COMPLEX
# ---------------------------------------------------------

def create_complex(
    protein_records,
    ligand_atoms,
    converted_file,
    complex_file
):
    """
    Create a PDB complex.

    Protein chains remain unchanged.
    Ligand is assigned:
        Residue name: LIG
        Chain ID: Z
        Residue number: 1
    """

    next_serial = get_next_serial(protein_records)

    serial_map = {}
    ligand_records = []

    # Create ligand HETATM records.
    for line in ligand_atoms:

        try:
            old_serial = int(line[6:11])
        except ValueError:
            continue

        new_serial = next_serial
        next_serial += 1

        serial_map[old_serial] = new_serial

        atom_name = line[12:16]

        # Preserve the coordinates, occupancy, temperature
        # factor and element from the converted PDB.
        coordinates = line[30:54]
        occupancy = line[54:60] if len(line) >= 60 else "  1.00"
        temperature = line[60:66] if len(line) >= 66 else "  0.00"
        element = line[76:78] if len(line) >= 78 else ""

        if not element.strip():
            element = atom_name.strip()[0]

        new_line = (
            f"HETATM{new_serial:5d} "
            f"{atom_name} LIG Z{1:4d}    "
            f"{coordinates}"
            f"{occupancy}"
            f"{temperature}"
            f"          "
            f"{element:>2s}"
        )

        ligand_records.append(new_line)

    if not ligand_records:
        raise ValueError("Could not construct ligand atom records.")

    # Read ligand connectivity from Open Babel PDB.
    connectivity = []

    with open(converted_file, "r") as handle:

        for line in handle:

            if line.startswith("CONECT"):
                connectivity.append(line.rstrip("\n"))

    new_connectivity = []

    for line in connectivity:

        values = []

        for position in range(6, len(line.rstrip()), 5):

            field = line[position:position + 5].strip()

            if field:
                try:
                    values.append(int(field))
                except ValueError:
                    pass

        if not values:
            continue

        if not all(value in serial_map for value in values):
            continue

        mapped = [serial_map[value] for value in values]

        source = mapped[0]
        partners = mapped[1:]

        for start in range(0, len(partners), 4):

            group = partners[start:start + 4]

            record = (
                "CONECT"
                + f"{source:5d}"
                + "".join(f"{value:5d}" for value in group)
            )

            new_connectivity.append(record)

    # Write the complete complex.
    with open(complex_file, "w") as handle:

        for line in protein_records:
            handle.write(line + "\n")

        for line in ligand_records:
            handle.write(line + "\n")

        for line in new_connectivity:
            handle.write(line + "\n")

        handle.write("END\n")

    return len(ligand_records), len(new_connectivity)


# ---------------------------------------------------------
# 6. RUN PLIP
# ---------------------------------------------------------

def run_plip(complex_file, output_directory, plip):
    """Run PLIP and request XML and text reports."""

    output_directory.mkdir(parents=True, exist_ok=True)

    command = [
        plip,
        "-f", str(complex_file),
        "-o", str(output_directory),
        "-x",
        "-t",
        "-q"
    ]

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    if result.returncode != 0:
        raise RuntimeError(
            "PLIP analysis failed.\n"
            + result.stdout
            + "\n"
            + result.stderr
        )

    xml_files = list(output_directory.glob("*_report.xml"))

    if not xml_files:
        raise RuntimeError(
            "PLIP finished but no XML report was generated."
        )

    return xml_files[0]


# ---------------------------------------------------------
# 7. PARSE PLIP XML
# ---------------------------------------------------------

INTERACTION_NAMES = {
    "hydrophobic_interactions": "Hydrophobic",
    "hydrogen_bonds": "Hydrogen bond",
    "water_bridges": "Water bridge",
    "salt_bridges": "Salt bridge",
    "pi_stacks": "Pi stacking",
    "pi_cation_interactions": "Pi-cation",
    "halogen_bonds": "Halogen bond",
    "metal_complexes": "Metal complex"
}


def get_xml_value(element, field):
    """Read an XML field safely."""

    node = element.find(field)

    if node is None:
        return ""

    return "".join(node.itertext()).strip()


def parse_plip_xml(xml_file, ligand_name):
    """
    Extract all detected interactions from a PLIP XML report.

    Returns:
        interaction_rows
        ligand_summary
    """

    tree = ET.parse(xml_file)
    root = tree.getroot()

    interaction_rows = []

    ligand_summary = {
        "Ligand": ligand_name,
        "PLIP_ligand_name": "",
        "Binding_site": "",
        "Total_interactions": 0
    }

    for category in INTERACTION_NAMES:
        ligand_summary[category] = 0

    binding_sites = root.findall(".//bindingsite")

    for site in binding_sites:

        identifiers = site.find("identifiers")

        if identifiers is not None:

            ligand_summary["PLIP_ligand_name"] = (
                get_xml_value(identifiers, "longname")
            )

            ligand_summary["Binding_site"] = (
                get_xml_value(identifiers, "position")
            )

        interactions = site.find("interactions")

        if interactions is None:
            continue

        for category in interactions:

            category_name = category.tag

            if category_name not in INTERACTION_NAMES:
                continue

            interaction_type = INTERACTION_NAMES[category_name]

            entries = list(category)

            ligand_summary[category_name] += len(entries)
            ligand_summary["Total_interactions"] += len(entries)

            for entry in entries:

                row = {
                    "Ligand": ligand_name,
                    "Interaction_type": interaction_type,
                    "Protein_chain": get_xml_value(entry, "reschain"),
                    "Residue_name": get_xml_value(entry, "restype"),
                    "Residue_number": get_xml_value(entry, "resnr"),
                    "Ligand_chain": get_xml_value(entry, "reschain_lig"),
                    "Ligand_residue": get_xml_value(entry, "restype_lig"),
                    "Ligand_residue_number": get_xml_value(entry, "resnr_lig"),
                    "Distance_Angstrom": get_xml_value(entry, "dist"),
                    "Protein_atom_index": "",
                    "Ligand_atom_index": ""
                }

                # Different PLIP interaction types use
                # different atom-index field names.
                for field in (
                    "protcarbonidx",
                    "protatomidx",
                    "prot_idx"
                ):
                    value = get_xml_value(entry, field)
                    if value:
                        row["Protein_atom_index"] = value
                        break

                for field in (
                    "ligcarbonidx",
                    "ligatomidx",
                    "lig_idx"
                ):
                    value = get_xml_value(entry, field)
                    if value:
                        row["Ligand_atom_index"] = value
                        break

                interaction_rows.append(row)

    return interaction_rows, ligand_summary


# ---------------------------------------------------------
# 8. SAVE CSV REPORTS
# ---------------------------------------------------------

def save_csv(rows, output_file, fieldnames):
    """Save a list of dictionaries as CSV."""

    with open(output_file, "w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )

        writer.writeheader()

        for row in rows:
            writer.writerow(row)


# ---------------------------------------------------------
# 9. SAVE TEXT SUMMARY
# ---------------------------------------------------------

def save_text_summary(summaries, output_file, pdb_id, pocket):
    """Write a readable summary of all ligand interactions."""

    with open(output_file, "w") as handle:

        handle.write("PROTEIN-LIGAND INTERACTION ANALYSIS\n")
        handle.write("=" * 60 + "\n\n")

        handle.write(f"Protein PDB ID: {pdb_id}\n")
        handle.write(f"Pocket number: {pocket}\n")
        handle.write(f"Number of ligands: {len(summaries)}\n\n")

        for summary in summaries:

            handle.write("-" * 60 + "\n")
            handle.write(f"Ligand: {summary['Ligand']}\n")
            handle.write(
                f"PLIP ligand name: "
                f"{summary['PLIP_ligand_name']}\n"
            )

            handle.write(
                f"Total interactions: "
                f"{summary['Total_interactions']}\n\n"
            )

            for category, label in INTERACTION_NAMES.items():

                handle.write(
                    f"{label}: {summary[category]}\n"
                )

            handle.write("\n")

        handle.write("=" * 60 + "\n")
        handle.write("END OF REPORT\n")


# ---------------------------------------------------------
# 10. MAIN WORKFLOW
# ---------------------------------------------------------

def main():

    print("\n" + "=" * 60)
    print("PROTEIN-LIGAND INTERACTION ANALYSIS")
    print("MODULE 15")
    print("=" * 60)

    # Check required software.
    try:
        obabel = check_program("obabel")
        plip = check_program("plip")

    except RuntimeError as error:
        print("\nERROR:", error)
        return

    # Runtime input.
    pdb_id = input("\nEnter protein PDB ID: ").strip()

    if not pdb_id:
        print("PDB ID cannot be empty.")
        return

    pocket = input("Enter pocket number: ").strip()

    if not pocket.isdigit():
        print("Pocket number must be a positive integer.")
        return

    # Default paths.
    protein_file = Path(
        f"output/{pdb_id}/{pdb_id}_final.pdb"
    )

    default_ligand_directory = Path(
        f"output/{pdb_id}/docking/pocket{pocket}/results"
    )

    print("\nDefault protein file:")
    print(protein_file)

    custom_protein = input(
        "\nPress Enter to use this protein file, "
        "or enter another protein PDB path: "
    ).strip()

    if custom_protein:
        protein_file = Path(custom_protein)

    print("\nDefault ligand directory:")
    print(default_ligand_directory)

    custom_ligands = input(
        "\nPress Enter to use this directory, "
        "or enter another ligand directory: "
    ).strip()

    ligand_directory = (
        Path(custom_ligands)
        if custom_ligands
        else default_ligand_directory
    )

    # Validate input files.
    if not protein_file.is_file():
        print("\nERROR: Protein file not found:", protein_file)
        return

    if not ligand_directory.is_dir():
        print("\nERROR: Ligand directory not found:", ligand_directory)
        return

    ligand_files = sorted(
        ligand_directory.glob("*_docked.pdbqt")
    )

    if not ligand_files:
        print(
            "\nERROR: No files ending in '_docked.pdbqt' "
            "were found."
        )
        return

    # Output directories.
    base_output = Path(
        f"output/{pdb_id}/interaction_analysis/pocket{pocket}"
    )

    complex_directory = base_output / "complexes"
    converted_directory = base_output / "converted_ligands"
    report_directory = base_output / "plip_reports"

    for directory in (
        complex_directory,
        converted_directory,
        report_directory
    ):
        directory.mkdir(parents=True, exist_ok=True)

    # Read protein once.
    try:
        protein_records = read_protein_records(protein_file)

    except Exception as error:
        print("\nERROR reading protein:", error)
        return

    print("\nProtein loaded successfully.")
    print("Protein records:", len(protein_records))
    print("Docked ligands found:", len(ligand_files))

    all_interactions = []
    all_summaries = []
    failures = []

    # Process each ligand.
    for number, ligand_file in enumerate(ligand_files, start=1):

        ligand_name = ligand_file.stem.replace("_docked", "")

        print("\n" + "-" * 60)
        print(f"Processing ligand {number}/{len(ligand_files)}")
        print("Ligand:", ligand_name)

        try:

            converted_file = (
                converted_directory / f"{ligand_name}.pdb"
            )

            complex_file = (
                complex_directory / f"{ligand_name}_complex.pdb"
            )

            ligand_report_directory = (
                report_directory / ligand_name
            )

            # Convert first docking pose.
            ligand_atoms = convert_ligand(
                ligand_file,
                converted_file,
                obabel
            )

            # Create protein-ligand complex.
            atom_count, bond_count = create_complex(
                protein_records,
                ligand_atoms,
                converted_file,
                complex_file
            )

            print("Ligand atoms:", atom_count)
            print("Connectivity records:", bond_count)

            # Run PLIP.
            xml_file = run_plip(
                complex_file,
                ligand_report_directory,
                plip
            )

            # Parse XML.
            interactions, summary = parse_plip_xml(
                xml_file,
                ligand_name
            )

            all_interactions.extend(interactions)
            all_summaries.append(summary)

            print("PLIP analysis completed.")
            print(
                "Total detected interactions:",
                summary["Total_interactions"]
            )

        except Exception as error:

            print("FAILED:", error)

            failures.append({
                "Ligand": ligand_name,
                "Error": str(error)
            })

    # Save combined reports.
    interaction_fields = [
        "Ligand",
        "Interaction_type",
        "Protein_chain",
        "Residue_name",
        "Residue_number",
        "Ligand_chain",
        "Ligand_residue",
        "Ligand_residue_number",
        "Distance_Angstrom",
        "Protein_atom_index",
        "Ligand_atom_index"
    ]

    summary_fields = [
        "Ligand",
        "PLIP_ligand_name",
        "Binding_site",
        "Total_interactions",
        *INTERACTION_NAMES.keys()
    ]

    interaction_csv = base_output / "all_interactions.csv"
    summary_csv = base_output / "ligand_interaction_summary.csv"
    summary_txt = base_output / "interaction_summary.txt"
    failure_csv = base_output / "failed_ligands.csv"

    save_csv(
        all_interactions,
        interaction_csv,
        interaction_fields
    )

    save_csv(
        all_summaries,
        summary_csv,
        summary_fields
    )

    save_text_summary(
        all_summaries,
        summary_txt,
        pdb_id,
        pocket
    )

    if failures:

        save_csv(
            failures,
            failure_csv,
            ["Ligand", "Error"]
        )

    # Final results.
    print("\n" + "=" * 60)
    print("INTERACTION ANALYSIS COMPLETED")
    print("=" * 60)

    print("Successfully analysed:", len(all_summaries))
    print("Failed ligands:", len(failures))
    print("Total interaction records:", len(all_interactions))

    print("\nOutput directory:")
    print(base_output)

    print("\nGenerated reports:")
    print(interaction_csv)
    print(summary_csv)
    print(summary_txt)

    if failures:
        print(failure_csv)

    print("\nIndividual PLIP XML and text reports:")
    print(report_directory)


# ---------------------------------------------------------
# 11. START PROGRAM
# ---------------------------------------------------------

if __name__ == "__main__":
    main()
