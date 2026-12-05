import csv
from pathlib import Path
from collections import defaultdict
from html import escape


BACKEND_DIR = Path(__file__).resolve().parents[1]


def read_csv(path):
    if not path.exists():
        raise FileNotFoundError(f"Required file not found: {path}")

    with path.open("r", newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def write_csv(path, rows, columns):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return 0.0


def create_bar_chart(title, labels, values, output_file, value_label):
    if not labels:
        return

    width = 1000
    left = 250
    top = 100
    row_height = 65
    height = top + len(labels) * row_height + 70
    chart_width = width - left - 80

    maximum = max((abs(v) for v in values), default=1) or 1

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="500" y="45" text-anchor="middle" '
        f'font-size="24" font-family="Arial">{escape(title)}</text>',
    ]

    for i, (label, value) in enumerate(zip(labels, values)):
        y = top + i * row_height
        bar_width = abs(value) / maximum * chart_width

        parts.append(
            f'<text x="{left - 15}" y="{y + 25}" '
            f'text-anchor="end" font-size="16" '
            f'font-family="Arial">{escape(label)}</text>'
        )

        parts.append(
            f'<rect x="{left}" y="{y}" width="{bar_width:.2f}" '
            f'height="32" fill="#3977b8" rx="4"/>'
        )

        parts.append(
            f'<text x="{left + bar_width + 10:.2f}" y="{y + 23}" '
            f'font-size="15" font-family="Arial">'
            f'{value:.3f} {escape(value_label)}</text>'
        )

    parts.append("</svg>")
    output_file.write_text("\n".join(parts), encoding="utf-8")


def main():
    print("\n==========================================")
    print("     COMPARATIVE INTERACTION ANALYSIS")
    print("==========================================")

    pdb_id = input("Enter PDB ID: ").strip().upper()
    pocket_number = input("Enter pocket number: ").strip()

    if not pdb_id or not pocket_number.isdigit():
        raise ValueError("Enter a valid PDB ID and pocket number.")

    interaction_dir = (
        BACKEND_DIR / "output" / pdb_id
        / "docking" / f"pocket{pocket_number}"
        / "interaction_analysis"
    )

    all_contacts_file = interaction_dir / "all_interactions.csv"
    summary_file = interaction_dir / "ligand_interaction_summary.csv"

    contacts = read_csv(all_contacts_file)
    summaries = read_csv(summary_file)

    if not contacts or not summaries:
        raise ValueError("Interaction CSV files contain no data.")

    # Select the best-scoring pose for each ligand.
    best_poses = {}

    for row in summaries:
        ligand = row["Ligand"]
        affinity = number(row["Vina_Affinity_kcal_mol"])

        if (
            ligand not in best_poses
            or affinity < number(
                best_poses[ligand]["Vina_Affinity_kcal_mol"]
            )
        ):
            best_poses[ligand] = row

    best_contact_rows = []

    for ligand, pose in best_poses.items():
        pose_number = pose["Pose"]

        for contact in contacts:
            if (
                contact["Ligand"] == ligand
                and contact["Pose"] == pose_number
            ):
                best_contact_rows.append(contact)

    comparison_rows = []

    for ligand, pose in best_poses.items():
        comparison_rows.append({
            "Ligand": ligand,
            "Best_Pose": pose["Pose"],
            "Best_Affinity_kcal_mol": pose[
                "Vina_Affinity_kcal_mol"
            ],
            "Protein_Residues_Within_5A": pose[
                "Protein_Residues_Within_5A"
            ],
            "Atom_Contacts_3_5A": pose["Atom_Contacts_3_5A"],
            "Atom_Contacts_4A": pose["Atom_Contacts_4A"],
            "Atom_Contacts_5A": pose["Atom_Contacts_5A"],
        })

    comparison_rows.sort(
        key=lambda row: number(row["Best_Affinity_kcal_mol"])
    )

    # Count residue contacts across the selected best poses.
    residue_data = defaultdict(
        lambda: {
            "ligands": set(),
            "contacts": 0,
            "minimum_distance": None,
        }
    )

    for row in best_contact_rows:
        key = (
            row["Chain"],
            row["Residue_Number"],
            row["Insertion_Code"],
            row["Residue_Name"],
        )

        item = residue_data[key]
        item["ligands"].add(row["Ligand"])
        item["contacts"] += int(number(row["Contacts_5A"]))

        distance = number(row["Minimum_Distance_A"])

        if (
            item["minimum_distance"] is None
            or distance < item["minimum_distance"]
        ):
            item["minimum_distance"] = distance

    residue_rows = []

    for key, item in residue_data.items():
        chain, residue_number, insertion_code, residue_name = key

        residue_rows.append({
            "Chain": chain,
            "Residue_Number": residue_number,
            "Insertion_Code": insertion_code,
            "Residue_Name": residue_name,
            "Ligands_Contacting": len(item["ligands"]),
            "Total_Atom_Contacts_5A": item["contacts"],
            "Minimum_Distance_A": round(
                item["minimum_distance"], 3
            ),
        })

    residue_rows.sort(
        key=lambda row: (
            -row["Ligands_Contacting"],
            -row["Total_Atom_Contacts_5A"],
        )
    )

    # Create output directory.
    output_dir = interaction_dir / "comparative_analysis"
    output_dir.mkdir(parents=True, exist_ok=True)

    write_csv(
        output_dir / "best_pose_comparison.csv",
        comparison_rows,
        [
            "Ligand",
            "Best_Pose",
            "Best_Affinity_kcal_mol",
            "Protein_Residues_Within_5A",
            "Atom_Contacts_3_5A",
            "Atom_Contacts_4A",
            "Atom_Contacts_5A",
        ],
    )

    write_csv(
        output_dir / "frequently_contacted_residues.csv",
        residue_rows,
        [
            "Chain",
            "Residue_Number",
            "Insertion_Code",
            "Residue_Name",
            "Ligands_Contacting",
            "Total_Atom_Contacts_5A",
            "Minimum_Distance_A",
        ],
    )

    # Generate comparative charts.
    labels = [row["Ligand"] for row in comparison_rows]

    affinities = [
        number(row["Best_Affinity_kcal_mol"])
        for row in comparison_rows
    ]

    contacts_5a = [
        number(row["Atom_Contacts_5A"])
        for row in comparison_rows
    ]

    create_bar_chart(
        "Best Docking Affinity",
        labels,
        affinities,
        output_dir / "docking_affinity_comparison.svg",
        "kcal/mol",
    )

    create_bar_chart(
        "Atom Contacts Within 5 Angstroms",
        labels,
        contacts_5a,
        output_dir / "atom_contact_comparison.svg",
        "contacts",
    )

    # Generate text report.
    report_file = output_dir / "comparative_analysis_report.txt"

    with report_file.open("w", encoding="utf-8") as report:
        report.write("COMPARATIVE INTERACTION ANALYSIS\n")
        report.write("=" * 50 + "\n\n")
        report.write(f"PDB ID: {pdb_id}\n")
        report.write(f"Pocket: {pocket_number}\n")
        report.write(f"Ligands compared: {len(comparison_rows)}\n")
        report.write("Pose selection: Lowest Vina affinity per ligand\n\n")

        report.write("BEST POSE COMPARISON\n")
        report.write("-" * 50 + "\n")

        for row in comparison_rows:
            report.write(
                f"{row['Ligand']}: "
                f"{row['Best_Affinity_kcal_mol']} kcal/mol; "
                f"Pose {row['Best_Pose']}; "
                f"5A contacts: {row['Atom_Contacts_5A']}\n"
            )

        report.write("\nFREQUENTLY CONTACTED RESIDUES\n")
        report.write("-" * 50 + "\n")

        for row in residue_rows[:20]:
            report.write(
                f"{row['Residue_Name']} "
                f"{row['Residue_Number']} "
                f"(Chain {row['Chain']}): "
                f"contacted by {row['Ligands_Contacting']} ligand(s)\n"
            )

        report.write("\nSCIENTIFIC LIMITATIONS\n")
        report.write("-" * 50 + "\n")
        report.write(
            "Docking affinities are computational predictions, "
            "not experimental binding measurements.\n"
        )
        report.write(
            "Distance-based atom contacts describe geometric "
            "proximity. They do not independently identify "
            "hydrogen bonds, salt bridges, or other specific "
            "interaction types.\n"
        )
        report.write(
            "The best-scoring pose is selected using Vina affinity; "
            "this does not establish biological activity.\n"
        )

    print("\nCOMPARATIVE ANALYSIS COMPLETED")
    print("Ligands compared:", len(comparison_rows))
    print("Output directory:", output_dir)
    print("Best-pose comparison: best_pose_comparison.csv")
    print("Residue comparison: frequently_contacted_residues.csv")
    print("Report: comparative_analysis_report.txt")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print("\nERROR:", error)
        raise
