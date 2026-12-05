import re
import csv
from pathlib import Path


# ==========================================
# PROJECT CONFIGURATION
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent

print("\n==========================================")
print("       POCKET ANALYSIS AND RANKING")
print("==========================================")

pdb_id = input("\nEnter PDB ID: ").strip().upper()

if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
    raise ValueError("Enter a valid four-character PDB ID.")


# ==========================================
# FIND FPOCKET RESULTS
# ==========================================

result_dir = (
    BASE_DIR / "output" / pdb_id
    / "pocket_detection"
    / f"{pdb_id}_selected_chains_out"
)

info_file = result_dir / f"{pdb_id}_selected_chains_info.txt"
pocket_dir = result_dir / "pockets"

if not info_file.is_file():
    raise FileNotFoundError(f"Report not found: {info_file}")

if not pocket_dir.is_dir():
    raise FileNotFoundError(f"Pocket directory not found: {pocket_dir}")


# ==========================================
# DESCRIPTOR MAPPING
# ==========================================

descriptor_names = {
    "score": "Fpocket_Score",
    "druggability score": "Druggability_Score",
    "number of alpha spheres": "Alpha_Sphere_Count",
    "total sasa": "Total_SASA",
    "polar sasa": "Polar_SASA",
    "apolar sasa": "Apolar_SASA",
    "volume": "Volume",
    "mean local hydrophobic density": "Mean_Local_Hydrophobic_Density",
    "mean alpha sphere radius": "Mean_Alpha_Sphere_Radius",
    "mean alp. sph. solvent access": "Mean_Alpha_Sphere_Solvent_Access",
    "apolar alpha sphere proportion": "Apolar_Alpha_Sphere_Proportion",
    "hydrophobicity score": "Hydrophobicity_Score",
    "volume score": "Volume_Score",
    "polarity score": "Polarity_Score",
    "charge score": "Charge_Score",
    "proportion of polar atoms": "Proportion_Polar_Atoms",
    "alpha sphere density": "Alpha_Sphere_Density",
    "cent. of mass - alpha sphere max dist": "Center_Mass_Alpha_Sphere_Max_Distance",
    "flexibility": "Flexibility"
}


# ==========================================
# READ FPOCKET REPORT
# ==========================================

print("\nReading fpocket report...")

report = info_file.read_text(encoding="utf-8")

blocks = re.split(r"(?=Pocket\s+\d+\s*:)", report)

pockets = []

for block in blocks:

    match = re.search(r"Pocket\s+(\d+)\s*:", block)

    if not match:
        continue

    pocket_id = int(match.group(1))

    data = {"Pocket_ID": pocket_id}

    for line in block.splitlines():

        if ":" not in line:
            continue

        label, value = line.split(":", 1)

        column = descriptor_names.get(label.strip().lower())

        if not column:
            continue

        number = re.search(
            r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?",
            value
        )

        if number:
            data[column] = float(number.group())

    structure_file = pocket_dir / f"pocket{pocket_id}_atm.pdb"

    data["Structure_File"] = (
        str(structure_file)
        if structure_file.is_file()
        else "Not found"
    )

    pockets.append(data)


if not pockets:
    raise RuntimeError("No pockets were extracted from the report.")


# ==========================================
# VALIDATE IMPORTANT DESCRIPTORS
# ==========================================

for pocket in pockets:

    required = ["Druggability_Score", "Fpocket_Score"]

    for field in required:
        if field not in pocket:
            raise ValueError(
                f"{field} missing for Pocket {pocket['Pocket_ID']}."
            )


# ==========================================
# RANK POCKETS
# ==========================================

# Primary ranking: Druggability score
# Secondary ranking: Fpocket score

pockets.sort(
    key=lambda p: (
        p["Druggability_Score"],
        p["Fpocket_Score"]
    ),
    reverse=True
)

for rank, pocket in enumerate(pockets, start=1):
    pocket["Rank"] = rank


# ==========================================
# OUTPUT DIRECTORY
# ==========================================

analysis_dir = result_dir / "pocket_analysis"
analysis_dir.mkdir(parents=True, exist_ok=True)


# ==========================================
# EXPORT CSV
# ==========================================

columns = [
    "Rank",
    "Pocket_ID",
    "Druggability_Score",
    "Fpocket_Score",
    "Volume",
    "Hydrophobicity_Score",
    "Mean_Local_Hydrophobic_Density",
    "Total_SASA",
    "Polar_SASA",
    "Apolar_SASA",
    "Alpha_Sphere_Count",
    "Mean_Alpha_Sphere_Radius",
    "Mean_Alpha_Sphere_Solvent_Access",
    "Apolar_Alpha_Sphere_Proportion",
    "Volume_Score",
    "Polarity_Score",
    "Charge_Score",
    "Proportion_Polar_Atoms",
    "Alpha_Sphere_Density",
    "Center_Mass_Alpha_Sphere_Max_Distance",
    "Flexibility",
    "Structure_File"
]

csv_file = analysis_dir / f"{pdb_id}_pocket_ranking.csv"

with open(csv_file, "w", newline="", encoding="utf-8") as file:

    writer = csv.DictWriter(
        file,
        fieldnames=columns,
        extrasaction="ignore"
    )

    writer.writeheader()
    writer.writerows(pockets)


# ==========================================
# CREATE TEXT SUMMARY
# ==========================================

summary_file = analysis_dir / f"{pdb_id}_pocket_summary.txt"

with open(summary_file, "w", encoding="utf-8") as file:

    file.write(f"POCKET ANALYSIS REPORT: {pdb_id}\n")
    file.write("=" * 55 + "\n\n")

    file.write(f"Total pockets analyzed: {len(pockets)}\n\n")

    file.write(
        "Ranking is based primarily on fpocket "
        "druggability score.\n\n"
    )

    for pocket in pockets:

        file.write(f"Rank: {pocket['Rank']}\n")
        file.write(f"Pocket ID: {pocket['Pocket_ID']}\n")
        file.write(
            f"Druggability score: "
            f"{pocket['Druggability_Score']}\n"
        )
        file.write(
            f"Fpocket score: {pocket['Fpocket_Score']}\n"
        )
        file.write(
            f"Volume: {pocket.get('Volume', 'N/A')}\n"
        )
        file.write(
            f"Hydrophobicity: "
            f"{pocket.get('Hydrophobicity_Score', 'N/A')}\n"
        )
        file.write(
            f"Structure: {pocket['Structure_File']}\n"
        )
        file.write("-" * 40 + "\n")


# ==========================================
# DISPLAY RESULTS
# ==========================================

print("\n==========================================")
print("          POCKET RANKING")
print("==========================================")

print(
    f"{'Rank':<8}"
    f"{'Pocket':<10}"
    f"{'Druggability':<17}"
    f"{'Fpocket Score':<16}"
    f"{'Volume':<12}"
)

print("-" * 63)

for pocket in pockets:

    print(
        f"{pocket['Rank']:<8}"
        f"{pocket['Pocket_ID']:<10}"
        f"{pocket['Druggability_Score']:<17.3f}"
        f"{pocket['Fpocket_Score']:<16.3f}"
        f"{pocket.get('Volume', 0):<12.3f}"
    )


# ==========================================
# TOP POCKET
# ==========================================

top = pockets[0]

print("\n==========================================")
print("          TOP POCKET CANDIDATE")
print("==========================================")

print("Pocket:", top["Pocket_ID"])
print("Druggability:", top["Druggability_Score"])
print("Fpocket score:", top["Fpocket_Score"])
print("Volume:", top.get("Volume", "N/A"))
print("Structure:", top["Structure_File"])


# ==========================================
# COMPLETION
# ==========================================

print("\n==========================================")
print("       ANALYSIS COMPLETED")
print("==========================================")

print("\nCSV report:", csv_file)
print("Text report:", summary_file)
print("\nResults saved in:", analysis_dir)
