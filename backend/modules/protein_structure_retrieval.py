import os
import json
import requests
from datetime import datetime


BASE_DIR = "results/protein_structure_retrieval"

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb"

ALPHAFOLD_URL = "https://alphafold.ebi.ac.uk/api/prediction"


def create_output_directory(accession):
    output_dir = os.path.join(BASE_DIR, accession)
    os.makedirs(output_dir, exist_ok=True)
    return output_dir


def get_uniprot_information(accession):
    print("\nConnecting to UniProt...")

    url = f"{UNIPROT_URL}/{accession}.json"

    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()

        return response.json()

    except requests.RequestException as error:
        print("UniProt retrieval failed:", error)
        return None


def extract_pdb_entries(uniprot_data):
    pdb_entries = []

    cross_references = uniprot_data.get(
        "uniProtKBCrossReferences", []
    )

    for reference in cross_references:

        if reference.get("database") != "PDB":
            continue

        properties = {
            item.get("key"): item.get("value")
            for item in reference.get("properties", [])
        }

        pdb_entries.append({
            "pdb_id": reference.get("id"),
            "method": properties.get("Method", "Not available"),
            "resolution": properties.get(
                "Resolution", "Not available"
            ),
            "chains": properties.get(
                "Chains", "Not available"
            )
        })

    return pdb_entries


def get_alphafold_entries(accession):
    print("\nConnecting to AlphaFold Database...")

    url = f"{ALPHAFOLD_URL}/{accession}"

    try:
        response = requests.get(url, timeout=30)

        if response.status_code == 404:
            print("No AlphaFold structure found for this accession.")
            return []

        response.raise_for_status()

        data = response.json()

        if isinstance(data, dict):
            data = [data]

        return data

    except requests.RequestException as error:
        print("AlphaFold retrieval failed:", error)
        return []


def display_pdb_entries(entries):
    print("\n==============================================")
    print("       EXPERIMENTAL PDB STRUCTURES")
    print("==============================================")

    if not entries:
        print("No PDB cross-references found in UniProt.")
        return

    for index, entry in enumerate(entries, start=1):
        print(f"\nStructure {index}")
        print("PDB ID:", entry["pdb_id"])
        print("Method:", entry["method"])
        print("Resolution:", entry["resolution"])
        print("Chains:", entry["chains"])


def display_alphafold_entries(entries):
    print("\n==============================================")
    print("       ALPHAFOLD PREDICTED STRUCTURES")
    print("==============================================")

    if not entries:
        print("No AlphaFold structures available.")
        return

    for index, entry in enumerate(entries, start=1):
        print(f"\nModel {index}")
        print("Entry ID:", entry.get("entryId", "Not available"))
        print(
            "Model version:",
            entry.get("latestVersion", "Not available")
        )
        print(
            "Model confidence:",
            entry.get("globalMetricValue", "Not available")
        )


def download_pdb_structure(pdb_id, output_dir):
    pdb_id = pdb_id.upper().strip()

    if not pdb_id:
        print("Invalid PDB ID.")
        return None

    url = f"https://files.rcsb.org/download/{pdb_id}.cif"

    output_file = os.path.join(
        output_dir, f"{pdb_id}.cif"
    )

    print(f"\nDownloading PDB structure: {pdb_id}")

    try:
        response = requests.get(url, timeout=60)
        response.raise_for_status()

        if not response.text.strip():
            print("Downloaded file is empty.")
            return None

        with open(output_file, "w") as file:
            file.write(response.text)

        print("Structure downloaded:", output_file)
        return output_file

    except requests.RequestException as error:
        print("PDB download failed:", error)
        return None


def download_alphafold_structure(entries, output_dir):
    if not entries:
        print("No AlphaFold structure available to download.")
        return None

    if len(entries) == 1:
        selected = 0
    else:
        print("\nAvailable AlphaFold models:")

        for index, entry in enumerate(entries, start=1):
            print(
                index,
                entry.get("entryId", "Unknown model")
            )

        try:
            selected = int(
                input("\nSelect model number: ")
            ) - 1

        except ValueError:
            print("Invalid selection.")
            return None

    if selected < 0 or selected >= len(entries):
        print("Invalid model number.")
        return None

    entry = entries[selected]

    download_url = entry.get("cifUrl")

    if not download_url:
        print("CIF download URL is unavailable.")
        return None

    filename = entry.get(
        "entryId", "alphafold_model"
    ) + ".cif"

    output_file = os.path.join(output_dir, filename)

    print("\nDownloading AlphaFold structure...")

    try:
        response = requests.get(download_url, timeout=60)
        response.raise_for_status()

        with open(output_file, "w") as file:
            file.write(response.text)

        print("AlphaFold structure downloaded:", output_file)
        return output_file

    except requests.RequestException as error:
        print("AlphaFold download failed:", error)
        return None


def save_metadata(accession, uniprot_data, pdb_entries,
                  alphafold_entries, output_dir):

    metadata = {
        "accession": accession,
        "protein_name": uniprot_data.get(
            "proteinDescription", {}
        ),
        "organism": uniprot_data.get("organism", {}),
        "retrieval_date": datetime.now().isoformat(),
        "pdb_structures": pdb_entries,
        "alphafold_models": alphafold_entries
    }

    output_file = os.path.join(
        output_dir, "structure_metadata.json"
    )

    with open(output_file, "w") as file:
        json.dump(metadata, file, indent=4)

    print("\nMetadata saved:", output_file)


def main():
    print("\n==============================================")
    print("    GENERAL AI/ML DRUG DISCOVERY PLATFORM")
    print("             STAGE 20")
    print("       PROTEIN STRUCTURE RETRIEVAL")
    print("==============================================")

    accession = input(
        "\nEnter UniProt accession: "
    ).strip()

    if not accession:
        print("Accession cannot be empty.")
        return

    output_dir = create_output_directory(accession)

    uniprot_data = get_uniprot_information(accession)

    if uniprot_data is None:
        print("Could not retrieve UniProt information.")
        return

    pdb_entries = extract_pdb_entries(uniprot_data)

    alphafold_entries = get_alphafold_entries(accession)

    display_pdb_entries(pdb_entries)
    display_alphafold_entries(alphafold_entries)

    save_metadata(
        accession,
        uniprot_data,
        pdb_entries,
        alphafold_entries,
        output_dir
    )

    print("\n==============================================")
    print("       STRUCTURE DOWNLOAD OPTIONS")
    print("==============================================")

    print("1. Download an experimental PDB structure")
    print("2. Download an AlphaFold predicted structure")
    print("3. Only save structure information")

    choice = input("\nSelect option: ").strip()

    if choice == "1":
        if not pdb_entries:
            print("No PDB structures are available.")
            return

        pdb_id = input(
            "\nEnter the PDB ID you want to download: "
        ).strip()

        download_pdb_structure(pdb_id, output_dir)

    elif choice == "2":
        download_alphafold_structure(
            alphafold_entries, output_dir
        )

    elif choice == "3":
        print("Structure information saved.")

    else:
        print("Invalid option.")

    print("\nStage 20 processing completed.")
    print("Output directory:", output_dir)


if __name__ == "__main__":
    main()
