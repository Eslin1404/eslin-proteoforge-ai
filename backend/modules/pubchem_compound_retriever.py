import requests
import csv
import json
import shutil
import time
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import quote, urljoin


# ======================================================
# GENERAL PUBCHEM COMPOUND COLLECTOR
# ======================================================

BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

ESEARCH_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
)

FTP_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/"
    "CURRENT-Full/SDF/"
)

ROOT = Path(__file__).resolve().parent.parent

OUTPUT_DIR = ROOT / "data" / "pubchem_compounds"
RAW_DIR = ROOT / "data" / "raw_compounds"
BULK_DIR = ROOT / "data" / "pubchem_bulk"

COMBINED_CSV = RAW_DIR / "pubchem_compounds.csv"

RAW_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
BULK_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()

SESSION.headers.update({
    "User-Agent": "General-PubChem-Collector/2.0"
})

PROPERTIES = (
    "Title,IUPACName,MolecularFormula,MolecularWeight,"
    "CanonicalSMILES,IsomericSMILES"
)


# ======================================================
# SAVE COMPOUND INFORMATION
# ======================================================

def save_compound(properties):

    cid = str(properties["CID"])

    folder = OUTPUT_DIR / f"CID_{cid}"
    folder.mkdir(parents=True, exist_ok=True)

    smiles = (
        properties.get("IsomericSMILES")
        or properties.get("CanonicalSMILES")
        or ""
    )

    # CSV
    with open(
        folder / f"CID_{cid}_properties.csv",
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(properties.keys())
        )

        writer.writeheader()
        writer.writerow(properties)

    # SMILES
    if smiles:

        with open(
            folder / f"CID_{cid}.smi",
            "w",
            encoding="utf-8"
        ) as file:

            file.write(
                f"{smiles}\t{properties.get('Title', cid)}\n"
            )

    # JSON
    with open(
        folder / f"CID_{cid}.json",
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(properties, file, indent=4)

# ======================================================
# GENERATE COMBINED COMPOUND CSV
# ======================================================

def generate_combined_csv(compounds):

    if not compounds:
        print("No compounds available for CSV generation.")
        return

    fieldnames = list(compounds[0].keys())

    with open(
        COMBINED_CSV,
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )

        writer.writeheader()
        writer.writerows(compounds)

    print("\\nCombined compound CSV generated:")
    print(COMBINED_CSV)
# ======================================================
# RETRIEVE COMPOUNDS USING CIDS
# ======================================================

def retrieve_batch(cids):

    cid_string = ",".join(cids)

    url = (
        f"{BASE_URL}/compound/cid/{cid_string}/property/"
        f"{PROPERTIES}/JSON"
    )

    response = SESSION.get(url, timeout=120)
    response.raise_for_status()

    return response.json()["PropertyTable"]["Properties"]


def download_by_cids(cids):

    cids = list(dict.fromkeys(cids))

    successful = []
    failed = []
    all_compounds = []

    print(f"\nTotal unique CIDs: {len(cids)}")

    for start in range(0, len(cids), 50):

        batch = cids[start:start + 50]

        print(
            f"\nProcessing {start + 1} "
            f"to {start + len(batch)}"
        )

        try:

            results = retrieve_batch(batch)

            returned = set()

            for properties in results:

                save_compound(properties)

                all_compounds.append(properties)

                cid = str(properties["CID"])

                successful.append(cid)
                returned.add(cid)

                print(
                    f"Downloaded {cid}: "
                    f"{properties.get('Title', 'Unknown')}"
                )

            for cid in batch:

                if cid not in returned:
                    failed.append(cid)

        except requests.RequestException as error:

            print("Batch request failed:", error)

            for cid in batch:

                try:

                    results = retrieve_batch([cid])

                    for properties in results:

                        save_compound(properties)
                        all_compounds.append(properties)
                        successful.append(str(properties["CID"]))

                except Exception as individual_error:

                    failed.append(cid)

                    print(
                        f"Failed CID {cid}: "
                        f"{individual_error}"
                    )

    generate_combined_csv(all_compounds)

    summary = {
        "successful": successful,
        "failed": failed,
        "successful_count": len(successful),
        "failed_count": len(failed)
    }

    with open(
        OUTPUT_DIR / "collection_summary.json",
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(summary, file, indent=4)

    print("\n========== COLLECTION SUMMARY ==========")
    print("Successful:", len(successful))
    print("Failed:", len(failed))

    if failed:
        print("Failed CIDs:", failed)


# ======================================================
# SEARCH PUBCHEM USING BROAD KEYWORDS
# ======================================================

def search_pubchem():

    query = input(
        "\nEnter a compound name or keyword: "
    ).strip()

    if not query:
        print("Search term cannot be empty.")
        return

    limit = input(
        "Maximum number of compounds to retrieve (example 100): "
    ).strip()

    try:
        limit = int(limit)

        if limit < 1:
            raise ValueError

    except ValueError:
        print("Enter a positive whole number.")
        return

    print("\nSearching PubChem compound database...")

    params = {
        "db": "pccompound",
        "term": query,
        "retmode": "json",
        "retmax": limit
    }

    try:

        response = SESSION.get(
            ESEARCH_URL,
            params=params,
            timeout=120
        )

        response.raise_for_status()

        data = response.json()

        cids = data.get("esearchresult", {}).get("idlist", [])

        if not cids:

            print("No matching compounds were found.")
            return

        print(f"\nFound {len(cids)} matching compound records.")

        print("\nFirst matching CIDs:")

        for cid in cids[:10]:
            print(cid)

        confirmation = input(
            "\nDownload these compounds? (YES/NO): "
        ).strip().upper()

        if confirmation == "YES":

            download_by_cids(cids)

        else:

            print("Download cancelled.")

    except requests.RequestException as error:

        print("PubChem search connection error:", error)

    except Exception as error:

        print("Search error:", error)


# ======================================================
# PUBCHEM BULK FILE LIST
# ======================================================

class LinkParser(HTMLParser):

    def __init__(self):

        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):

        if tag.lower() == "a":

            for key, value in attrs:

                if key.lower() == "href" and value:

                    self.links.append(value)


def get_bulk_files():

    response = SESSION.get(
        FTP_URL,
        timeout=120
    )

    response.raise_for_status()

    parser = LinkParser()
    parser.feed(response.text)

    files = []

    for link in parser.links:

        filename = link.split("/")[-1]

        if filename.endswith(".sdf.gz"):
            files.append(filename)

    return sorted(set(files))


# ======================================================
# RESUMABLE BULK DOWNLOAD
# ======================================================

def download_bulk_file(filename):

    url = urljoin(FTP_URL, filename)

    destination = BULK_DIR / filename
    temporary = BULK_DIR / (filename + ".part")

    print(f"\nDownloading: {filename}")

    for attempt in range(1, 6):

        try:

            existing_size = (
                temporary.stat().st_size
                if temporary.exists()
                else 0
            )

            headers = {}

            if existing_size > 0:

                headers["Range"] = f"bytes={existing_size}-"

                print(
                    f"Resuming from "
                    f"{existing_size / (1024 * 1024):.2f} MB"
                )

            with SESSION.get(
                url,
                headers=headers,
                stream=True,
                timeout=(30, 300)
            ) as response:

                response.raise_for_status()

                # Append only if the server confirms partial content
                if response.status_code == 206:

                    mode = "ab"

                else:

                    mode = "wb"
                    existing_size = 0

                total_size = response.headers.get("Content-Length")

                if total_size:
                    total_size = int(total_size) + existing_size

                free_space = shutil.disk_usage(BULK_DIR).free

                if total_size and total_size > free_space:

                    print("Insufficient disk space.")
                    return

                downloaded = existing_size

                with open(temporary, mode) as file:

                    for chunk in response.iter_content(
                        chunk_size=1024 * 1024
                    ):

                        if chunk:

                            file.write(chunk)
                            downloaded += len(chunk)

                            if total_size:

                                percent = (
                                    downloaded / total_size
                                ) * 100

                                print(
                                    f"\rProgress: {percent:.1f}%",
                                    end=""
                                )

                print()

                # Verify expected size when supplied
                if total_size and downloaded != total_size:

                    raise IOError(
                        "Download incomplete. "
                        "Downloaded size does not match expected size."
                    )

                temporary.replace(destination)

                print("Download completed successfully.")

                return

        except Exception as error:

            print(
                f"\nAttempt {attempt}/5 failed: {error}"
            )

            if attempt < 5:

                print("Retrying in 5 seconds...")
                time.sleep(5)

    print("\nDownload could not be completed.")
    print("Partial data is preserved for a future retry.")
    print("Run the same download again to resume.")


# ======================================================
# BULK DOWNLOAD MENU
# ======================================================

def bulk_download():

    print("\nConnecting to PubChem bulk archive...")

    try:

        files = get_bulk_files()

        if not files:

            print("No SDF files found.")
            return

        print("\nAVAILABLE SDF FILES")
        print("--------------------------------------")

        for index, filename in enumerate(files, start=1):

            print(f"{index}. {filename}")

        print("\nSelect files:")
        print("Example: 1,2,3")
        print("Enter ALL to select every listed file.")

        choice = input("\nYour selection: ").strip().upper()

        if choice == "ALL":

            print(
                "\nWARNING: Downloading all PubChem SDF "
                "files requires enormous storage."
            )

            confirmation = input(
                "Continue? (YES/NO): "
            ).strip().upper()

            if confirmation != "YES":
                print("Cancelled.")
                return

            selected = files

        else:

            try:

                indexes = [
                    int(item.strip())
                    for item in choice.split(",")
                ]

                if any(
                    index < 1 or index > len(files)
                    for index in indexes
                ):

                    print("Invalid selection.")
                    return

                selected = [
                    files[index - 1]
                    for index in dict.fromkeys(indexes)
                ]

            except ValueError:

                print("Invalid selection.")
                return

        for filename in selected:

            download_bulk_file(filename)

        print("\nBulk download process finished.")
        print("Location:", BULK_DIR)

    except requests.RequestException as error:

        print("Bulk archive connection error:", error)


# ======================================================
# MAIN MENU
# ======================================================

def main():

    while True:

        print("\n==========================================")
        print("       GENERAL PUBCHEM COMPOUND COLLECTOR")
        print("==========================================")

        print("1. Download one compound using CID")
        print("2. Download multiple compounds using CIDs")
        print("3. Search and collect compounds from PubChem")
        print("4. Bulk download PubChem SDF files")
        print("5. Exit")

        choice = input("\nSelect an option: ").strip()

        if choice == "1":

            cid = input("\nEnter PubChem CID: ").strip()

            if cid.isdigit():
                download_by_cids([cid])
            else:
                print("Invalid CID.")

        elif choice == "2":

            raw = input(
                "\nEnter CIDs separated by commas: "
            )

            cids = [
                item.strip()
                for item in raw.split(",")
                if item.strip().isdigit()
            ]

            if cids:
                download_by_cids(cids)
            else:
                print("No valid CIDs entered.")

        elif choice == "3":

            search_pubchem()

        elif choice == "4":

            bulk_download()

        elif choice == "5":

            print("\nExiting collector.")
            break

        else:

            print("Invalid option.")


if __name__ == "__main__":
    main()
