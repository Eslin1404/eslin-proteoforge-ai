import csv
import io
import json
import time
from pathlib import Path
from datetime import datetime

import requests


# ============================================================
# GENERAL TARGET IDENTIFICATION MODULE
# Database: UniProt
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]

OUTPUT_DIR = PROJECT_ROOT / "results" / "target_identification"

API_URL = "https://rest.uniprot.org/uniprotkb/search"

FIELDS = [
    "accession",
    "id",
    "protein_name",
    "gene_names",
    "organism_name",
    "length",
    "reviewed",
    "protein_existence",
    "cc_function",
    "cc_subcellular_location",
    "go_f",
    "go_p",
    "go_c",
    "cc_disease",
    "xref_pdb",
    "xref_alphafolddb"
]


def create_output_directory():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def get_user_input():

    print("\n==============================================")
    print("       TARGET IDENTIFICATION")
    print("==============================================")

    keyword = input(
        "\nEnter protein name, gene name, accession or keyword: "
    ).strip()

    if not keyword:
        print("ERROR: Search term cannot be empty.")
        return None

    organism = input(
        "Enter organism (press Enter to skip): "
    ).strip()

    print("\nProtein evidence selection:")
    print("1. Reviewed proteins only")
    print("2. All proteins")

    choice = input("Select option: ").strip()

    if choice not in ["1", "2"]:
        print("Invalid selection.")
        return None

    try:
        max_records = int(
            input("\nMaximum number of records (1-5000): ")
        )

        if not 1 <= max_records <= 5000:
            print("Enter a number between 1 and 5000.")
            return None

    except ValueError:
        print("Invalid number.")
        return None

    return {
        "keyword": keyword,
        "organism": organism,
        "reviewed_only": choice == "1",
        "max_records": max_records
    }


def build_search_query(settings):

    keyword = settings["keyword"]

    query = f"({keyword})"

    if settings["organism"]:
        organism = settings["organism"].replace('"', '\\"')
        query += f' AND (organism_name:"{organism}")'

    if settings["reviewed_only"]:
        query += " AND (reviewed:true)"

    return query


def fetch_uniprot_data(settings):

    query = build_search_query(settings)

    params = {
        "query": query,
        "format": "tsv",
        "fields": ",".join(FIELDS),
        "size": 500
    }

    headers = {
        "User-Agent": "General-AI-Drug-Discovery-Platform/1.0"
    }

    session = requests.Session()

    all_records = []
    next_url = API_URL
    first_request = True

    print("\nConnecting to UniProt...")
    print("Search query:", query)

    while next_url and len(all_records) < settings["max_records"]:

        success = False

        for attempt in range(3):

            try:

                if first_request:
                    response = session.get(
                        next_url,
                        params=params,
                        headers=headers,
                        timeout=60
                    )
                else:
                    response = session.get(
                        next_url,
                        headers=headers,
                        timeout=60
                    )

                response.raise_for_status()

                success = True
                break

            except requests.RequestException as error:

                print(
                    f"Connection attempt {attempt + 1} failed: {error}"
                )

                time.sleep(2 * (attempt + 1))

        if not success:
            print("Unable to retrieve UniProt data.")
            break

        reader = csv.DictReader(
            io.StringIO(response.text),
            delimiter="\t"
        )

        page_records = list(reader)

        all_records.extend(page_records)

        print(
            "Records retrieved:",
            len(all_records)
        )

        next_url = response.links.get("next", {}).get("url")

        first_request = False

        if not page_records:
            break

    session.close()

    return all_records[:settings["max_records"]], query


def save_results(records, settings, query):

    create_output_directory()

    if not records:
        print("\nNo protein records found.")
        return

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    prefix = f"target_search_{timestamp}"

    csv_file = OUTPUT_DIR / f"{prefix}.csv"
    json_file = OUTPUT_DIR / f"{prefix}.json"
    tsv_file = OUTPUT_DIR / f"{prefix}.tsv"

    fieldnames = list(records[0].keys())

    # Save CSV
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
        writer.writerows(records)

    # Save TSV
    with open(
        tsv_file,
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=fieldnames,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(records)

    # Save JSON with search metadata
    output_data = {
        "database": "UniProt",
        "source": API_URL,
        "search_date": datetime.now().isoformat(),
        "search_keyword": settings["keyword"],
        "organism": settings["organism"],
        "reviewed_only": settings["reviewed_only"],
        "search_query": query,
        "total_records": len(records),
        "results": records
    }

    with open(
        json_file,
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(
            output_data,
            file,
            indent=4,
            ensure_ascii=False
        )

    print("\n==============================================")
    print("          RESULTS SAVED")
    print("==============================================")

    print("Total proteins:", len(records))
    print("CSV:", csv_file)
    print("JSON:", json_file)
    print("TSV:", tsv_file)


def display_results(records):

    if not records:
        return

    print("\n==============================================")
    print("        IDENTIFIED PROTEIN TARGETS")
    print("==============================================")

    for index, record in enumerate(records[:10], start=1):

        print(f"\nTarget {index}")

        print(
            "Accession:",
            record.get("Entry", "N/A")
        )

        print(
            "Protein:",
            record.get("Protein names", "N/A")[:150]
        )

        print(
            "Gene:",
            record.get("Gene Names", "N/A")
        )

        print(
            "Organism:",
            record.get("Organism", "N/A")
        )

        print(
            "Length:",
            record.get("Length", "N/A")
        )

        print(
            "Reviewed:",
            record.get("Reviewed", "N/A")
        )

        print(
            "PDB references:",
            record.get("PDB", "N/A")
        )

        print("----------------------------------------------")


def main():

    print("\n==============================================")
    print("     GENERAL AI/ML DRUG DISCOVERY PLATFORM")
    print("             STAGE 18")
    print("          TARGET IDENTIFICATION")
    print("==============================================")

    settings = get_user_input()

    if settings is None:
        return

    records, query = fetch_uniprot_data(settings)

    if not records:
        print("\nNo results available.")
        return

    display_results(records)

    save_results(
        records,
        settings,
        query
    )

    print("\nTarget identification completed.")


if __name__ == "__main__":
    main()
