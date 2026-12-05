from pathlib import Path
import csv
import json
from datetime import datetime
import re
from docx import Document
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment

PROJECT_DIR = Path(__file__).resolve().parents[2]
BACKEND_DIR = PROJECT_DIR / "backend"
MODULE_DIR = BACKEND_DIR / "modules"
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = BACKEND_DIR / "output"
OUTPUT_DIR = PROJECT_DIR / "reports"


def find_files(directory, extensions):
    if not directory.exists():
        return []

    return sorted(
        p for p in directory.rglob("*")
        if p.is_file() and p.suffix.lower() in extensions
    )


def relative_path(path):
    try:
        return str(path.relative_to(PROJECT_DIR))
    except ValueError:
        return path.name


def load_json(path):
    try:
        with path.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, json.JSONDecodeError):
        return None


def count_csv_rows(path):
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            return max(sum(1 for _ in csv.reader(handle)) - 1, 0)
    except (OSError, csv.Error, UnicodeDecodeError):
        return 0


def get_inventory():
    data_csv = find_files(DATA_DIR, {".csv"})
    data_json = find_files(DATA_DIR, {".json"})
    result_files = find_files(
        RESULTS_DIR,
        {".csv", ".json", ".pdb", ".cif", ".pdbqt", ".gro", ".sdf", ".svg", ".txt"}
    )

    return {
        "data_csv": data_csv,
        "data_json": data_json,
        "result_files": result_files,
        "total_csv_records": sum(count_csv_rows(p) for p in data_csv)
    }


def summarize_adme():
    path = DATA_DIR / "adme_prediction" / "adme_screening_report.json"
    report = load_json(path)

    if report is None:
        return {
            "status": "Not available",
            "report": None
        }

    return {
        "status": "Report found",
        "report": report
    }


def get_quality_reports():
    return find_files(RESULTS_DIR, {".json"}) if RESULTS_DIR.exists() else []


def build_report(inventory, modules, adme, quality_reports):
    generated_at = datetime.now().astimezone().isoformat()

    lines = [
        "# Computational Drug Discovery Platform – Final Report",
        "",
        f"**Generated:** {generated_at}",
        "",
        "## 1. Project overview",
        "",
        "This project provides a modular computational workflow for protein-target "
        "analysis and preliminary small-molecule screening. It is designed to work "
        "with different protein targets and compound datasets. YB-1 is one possible "
        "research application and is not hardcoded as the only target.",
        "",
        "## 2. Main workflow",
        "",
        "1. Target Identification",
        "2. Protein Structure Retrieval",
        "3. Protein Quality Assessment",
        "4. Protein Preparation",
        "5. Binding Pocket Detection and Analysis",
        "6. Compound Retrieval",
        "7. Compound Cleaning",
        "8. Ligand Preparation",
        "9. Molecular Docking",
        "10. Protein–Ligand Interaction Analysis",
        "11. ADME Prediction",
        "12. Final Report Generation",
        "",
        "The availability of files is recorded below. File presence alone does not "
        "prove that every stage has been fully validated.",
        "",
        "## 3. Available Python modules",
        ""
    ]

    if modules:
        lines.extend(f"- `{p.name}`" for p in modules)
    else:
        lines.append("- No Python modules found.")

    lines.extend([
        "",
        "## 4. Data inventory",
        "",
        f"- CSV files under data/: {len(inventory['data_csv'])}",
        f"- JSON files under data/: {len(inventory['data_json'])}",
        f"- Total CSV data rows under data/: {inventory['total_csv_records']}",
        "",
        "### Data files",
        ""
    ])

    for p in inventory["data_csv"] + inventory["data_json"]:
        lines.append(f"- `{relative_path(p)}`")

    lines.extend([
        "",
        "## 5. Analysis output inventory",
        "",
        f"- Files under backend/output/: {len(inventory['result_files'])}",
        ""
    ])

    if inventory["result_files"]:
        for p in inventory["result_files"]:
            lines.append(f"- `{relative_path(p)}`")
    else:
        lines.append("- No analysis output files found.")

    lines.extend([
        "",
        "## 6. Protein quality assessment",
        ""
    ])

    if quality_reports:
        for p in quality_reports:
            lines.append(f"- JSON report: `{relative_path(p)}`")
    else:
        lines.append("- No JSON result files were found under backend/output/.")

    lines.extend([
        "",
        "## 7. Docking and interaction analysis",
        "",
        "Docking and interaction output files, when available, are listed in the "
        "analysis output inventory. Geometric atom-contact counts describe spatial "
        "proximity; they do not independently establish hydrogen bonds, hydrophobic "
        "interactions, or other chemically classified interactions.",
        "",
        "Docking scores are computational estimates and do not establish experimental "
        "binding affinity or biological activity.",
        "",
        "## 8. ADME and drug-likeness screening",
        "",
        f"**Status:** {adme['status']}",
        ""
    ])

    if adme["report"] is not None:
        report = adme["report"]
        for key in (
            "selected_dataset_count",
            "total_input_rows",
            "valid_unique_compounds",
            "invalid_or_empty_smiles_rows",
            "duplicate_compounds_removed",
            "lipinski_pass_count",
            "veber_pass_count",
            "oral_property_screen_pass_count"
        ):
            if key in report:
                lines.append(f"- {key.replace('_', ' ').capitalize()}: {report[key]}")

        limitations = report.get("limitations", [])
        if limitations:
            lines.extend(["", "ADME module limitations:"])
            for item in limitations:
                lines.append(f"- {item}")
    else:
        lines.append("No ADME screening report was found.")

    lines.extend([
        "",
        "## 9. AI and machine-learning status",
        "",
        "This report does not claim that an AI or machine-learning model has been "
        "trained. Molecular descriptors, drug-likeness filters, docking scores, "
        "and rule-based screening are not equivalent to a validated machine-learning "
        "model. Such a model requires suitable curated data, training, validation, "
        "and independent testing.",
        "",
        "## 10. Limitations",
        "",
        "- Computational predictions require experimental validation.",
        "- Drug-likeness filters are not measured pharmacokinetic or safety results.",
        "- Docking scores alone cannot confirm binding.",
        "- Geometric contacts are not equivalent to chemically classified interactions.",
        "- Protein preparation and pocket detection depend on the input structure.",
        "- Missing output files mean that results were not available to this report.",
        "",
        "## 11. Conclusion",
        "",
        "The platform provides a modular computational framework for protein-target "
        "analysis, ligand preparation, molecular docking, interaction assessment, "
        "and preliminary drug-likeness screening. Its outputs can help prioritize "
        "candidate compounds for further investigation. Experimental studies are "
        "needed before biological or therapeutic conclusions can be drawn."
    ])

    markdown_text = "\n".join(lines) + "\n"

    json_report = {
        "report_title": "Computational Drug Discovery Platform",
        "generated_at": generated_at,
        "workflow_stages": [
            "Target Identification",
            "Protein Structure Retrieval",
            "Protein Quality Assessment",
            "Protein Preparation",
            "Binding Pocket Detection and Analysis",
            "Compound Retrieval",
            "Compound Cleaning",
            "Ligand Preparation",
            "Molecular Docking",
            "Protein-Ligand Interaction Analysis",
            "ADME Prediction",
            "Final Report Generation"
        ],
        "available_modules": [p.name for p in modules],
        "inventory": {
            "data_csv_files": [relative_path(p) for p in inventory["data_csv"]],
            "data_json_files": [relative_path(p) for p in inventory["data_json"]],
            "analysis_output_files": [
                relative_path(p) for p in inventory["result_files"]
            ],
            "total_csv_records": inventory["total_csv_records"]
        },
        "adme": adme,
        "protein_quality_json_files": [
            relative_path(p) for p in quality_reports
        ],
        "limitations": [
            "Computational predictions require experimental validation.",
            "Rule-based drug-likeness filters are not measured ADME results.",
            "Docking scores do not prove binding.",
            "Geometric contacts are not chemically classified interactions.",
            "No machine-learning completion is claimed without training and validation evidence."
        ]
    }

    return markdown_text, json_report



def create_word_report(markdown_text, output_path):
    """Convert the generated Markdown report into a Word document."""

    document = Document()

    document.add_heading(
        "Computational Drug Discovery Platform",
        level=0
    )

    for raw_line in markdown_text.splitlines():

        line = raw_line.strip()

        if not line:
            continue

        if line.startswith("# "):
            document.add_heading(line[2:], level=1)

        elif line.startswith("## "):
            document.add_heading(line[3:], level=1)

        elif line.startswith("### "):
            document.add_heading(line[4:], level=2)

        elif line.startswith("- "):
            paragraph = document.add_paragraph(style="List Bullet")
            paragraph.add_run(line[2:].replace("`", "").replace("**", ""))

        elif re.match(r"^\d+\.\s", line):
            paragraph = document.add_paragraph(style="List Number")
            paragraph.add_run(re.sub(r"^\d+\.\s", "", line))

        else:
            clean_line = line.replace("**", "").replace("`", "")
            document.add_paragraph(clean_line)

    document.save(output_path)


def style_worksheet(worksheet):
    """Apply basic readable formatting to an Excel worksheet."""

    worksheet.freeze_panes = "A2"
    worksheet.auto_filter.ref = worksheet.dimensions

    for cell in worksheet[1]:
        cell.font = Font(bold=True)
        cell.alignment = Alignment(wrap_text=True, vertical="top")

    for column_cells in worksheet.columns:
        values = [
            len(str(cell.value)) if cell.value is not None else 0
            for cell in column_cells
        ]
        width = min(max(max(values, default=10) + 2, 12), 60)
        worksheet.column_dimensions[
            column_cells[0].column_letter
        ].width = width

    for row in worksheet.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(
                wrap_text=True,
                vertical="top"
            )


def add_excel_sheet(workbook, title, headers, rows):
    worksheet = workbook.create_sheet(title)
    worksheet.append(headers)

    for row in rows:
        worksheet.append(row)

    style_worksheet(worksheet)
    return worksheet


def create_excel_report(report_json, inventory, modules,
                        adme, quality_reports, output_path):
    """Create a multi-sheet Excel report."""

    workbook = Workbook()
    summary = workbook.active
    summary.title = "Summary"

    summary.append(["Report Information", "Value"])
    summary.append(["Report title", report_json["report_title"]])
    summary.append(["Generated at", report_json["generated_at"]])
    summary.append(["Python modules", len(modules)])
    summary.append(["Data CSV files", len(inventory["data_csv"])])
    summary.append(["Data JSON files", len(inventory["data_json"])])
    summary.append(["Analysis output files", len(inventory["result_files"])])
    summary.append(["Total CSV data rows", inventory["total_csv_records"]])
    summary.append(["ADME report status", adme["status"]])
    style_worksheet(summary)

    workflow_rows = [
        [number, stage, "Included in defined workflow; execution not inferred"]
        for number, stage in enumerate(report_json["workflow_stages"], start=1)
    ]

    add_excel_sheet(
        workbook,
        "Workflow",
        ["Stage", "Workflow stage", "Validation status"],
        workflow_rows
    )

    add_excel_sheet(
        workbook,
        "Modules",
        ["Python module"],
        [[module.name] for module in modules]
    )

    data_rows = []

    for file_path in inventory["data_csv"]:
        data_rows.append([
            "CSV",
            relative_path(file_path),
            count_csv_rows(file_path)
        ])

    for file_path in inventory["data_json"]:
        data_rows.append([
            "JSON",
            relative_path(file_path),
            ""
        ])

    add_excel_sheet(
        workbook,
        "Data Files",
        ["File type", "Relative path", "CSV data rows"],
        data_rows
    )

    add_excel_sheet(
        workbook,
        "Analysis Outputs",
        ["Output file"],
        [[relative_path(p)] for p in inventory["result_files"]]
    )

    adme_rows = []

    if adme["report"] is not None:
        adme_report = adme["report"]

        for key, value in adme_report.items():
            if isinstance(value, (str, int, float, bool)):
                adme_rows.append([
                    key.replace("_", " ").capitalize(),
                    value
                ])

        for limitation in adme_report.get("limitations", []):
            adme_rows.append(["Limitation", limitation])
    else:
        adme_rows.append(["Status", "ADME report not found"])

    add_excel_sheet(
        workbook,
        "ADME Screening",
        ["Metric", "Result"],
        adme_rows
    )

    quality_rows = [
        [relative_path(p), json.dumps(load_json(p), default=str)]
        for p in quality_reports
    ]

    if not quality_rows:
        quality_rows.append([
            "Not available",
            "No JSON quality assessment reports found."
        ])

    add_excel_sheet(
        workbook,
        "Quality Reports",
        ["Report file", "JSON contents"],
        quality_rows
    )

    workbook.save(output_path)


def main():
    print("\n==========================================")
    print("       FINAL PROJECT REPORT GENERATOR")
    print("==========================================")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    inventory = get_inventory()
    modules = sorted(MODULE_DIR.glob("*.py")) if MODULE_DIR.exists() else []
    adme = summarize_adme()
    quality_reports = get_quality_reports()

    markdown_text, report_json = build_report(
        inventory, modules, adme, quality_reports
    )

    markdown_path = OUTPUT_DIR / "final_project_report.md"
    json_path = OUTPUT_DIR / "final_project_report.json"
    word_path = OUTPUT_DIR / "final_project_report.docx"
    excel_path = OUTPUT_DIR / "final_project_report.xlsx"

    # Markdown report
    markdown_path.write_text(markdown_text, encoding="utf-8")

    # JSON report
    json_path.write_text(
        json.dumps(
            report_json,
            indent=4,
            ensure_ascii=False,
            default=str
        ),
        encoding="utf-8"
    )

    # Word report
    create_word_report(markdown_text, word_path)

    # Excel report
    create_excel_report(
        report_json,
        inventory,
        modules,
        adme,
        quality_reports,
        excel_path
    )

    print("\n========== REPORT GENERATION COMPLETE ==========")
    print(f"Python modules found: {len(modules)}")
    print(f"Data CSV files found: {len(inventory['data_csv'])}")
    print(f"Analysis output files found: {len(inventory['result_files'])}")
    print(f"ADME report: {adme['status']}")
    print(f"Quality JSON reports: {len(quality_reports)}")

    print("\nGenerated files:")
    print(markdown_path)
    print(json_path)
    print(word_path)
    print(excel_path)


if __name__ == "__main__":
    main()
