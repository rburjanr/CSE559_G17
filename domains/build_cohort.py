"""Build the accession-unique, sequence-bearing E3 cohort without external packages."""

import argparse
import csv
import hashlib
import json
import posixpath
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "alignment/data/E3_substrate_pairs_and_e3_roster.xlsx"
DATA = Path(__file__).resolve().parent / "data"
ACCESSION = "UniProt accession"
SEQUENCE = "Protein sequence"
FIELDS = ["Gene symbol", ACCESSION, "E3-ome class", "E3-ome role", "Receptor family",
          "Sequence length (aa)", "Roster row", "Gene aliases", "Sequence SHA256"]
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def read_roster(path, sheet="E3 roster"):
    """Read stored XLSX values in memory; never recalculate or modify the workbook."""
    with ZipFile(path) as archive:
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ["".join(t.text or "" for t in item.findall(".//m:t", NS))
                       for item in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        relationships = {r.attrib["Id"]: r.attrib["Target"] for r in
                         ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        sheets = ET.fromstring(archive.read("xl/workbook.xml")).findall("m:sheets/m:sheet", NS)
        selected = next((item for item in sheets if item.attrib["name"] == sheet), None)
        if selected is None:
            raise ValueError(f"Missing workbook sheet: {sheet}")
        target = relationships[selected.attrib[RID]]
        target = target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/" + target)
        rows = []
        for row in ET.fromstring(archive.read(target)).findall("m:sheetData/m:row", NS):
            values = {}
            for cell in row.findall("m:c", NS):
                if cell.find("m:f", NS) is not None:
                    raise ValueError(f"Formula in roster cell {cell.attrib['r']}; stored input values required")
                value = cell.findtext("m:v", default="", namespaces=NS)
                if cell.attrib.get("t") == "s":
                    value = strings[int(value)]
                elif cell.attrib.get("t") == "inlineStr":
                    value = "".join(t.text or "" for t in cell.findall(".//m:t", NS))
                column = "".join(c for c in cell.attrib["r"] if c.isalpha())
                values[column] = value.strip()
            if any(values.values()):
                rows.append((int(row.attrib["r"]), values))
    if not rows:
        raise ValueError("Empty roster")
    header = rows[0][1]
    required = {"Gene symbol", ACCESSION, "E3-ome class", "Sequence length (aa)", SEQUENCE}
    if not required <= set(header.values()):
        raise ValueError(f"Missing roster columns: {sorted(required - set(header.values()))}")
    return [(number, {name: row.get(column, "") for column, name in header.items()})
            for number, row in rows[1:]]


def construct_cohort(roster, expected=677):
    cohort, missing, duplicates, seen, sequences = [], [], [], {}, {}
    sequence_rows = 0
    for number, row in roster:
        accession = row.get(ACCESSION, "").strip()
        gene = row.get("Gene symbol", "").strip()
        sequence = row.get(SEQUENCE, "").strip()
        if not sequence:
            missing.append({"roster_row": number, "gene": gene, "accession": accession})
            continue
        sequence_rows += 1
        if not accession:
            raise ValueError(f"Sequence-bearing roster row {number} has no accession")
        if not sequence.isascii() or any(letter not in "ACDEFGHIKLMNPQRSTVWY" for letter in sequence):
            raise ValueError(f"Unexpected sequence alphabet for {accession}")
        if float(row["Sequence length (aa)"]) != len(sequence):
            raise ValueError(f"Sequence length mismatch for {accession}")
        if accession in seen:
            if sequences[accession] != sequence:
                raise ValueError(f"Conflicting sequences for duplicate accession {accession}")
            retained = seen[accession]
            aliases = retained["Gene aliases"].split(";")
            if gene and gene not in aliases:
                retained["Gene aliases"] += ";" + gene
            duplicates.append({"accession": accession, "retained_gene": retained["Gene symbol"],
                               "removed_gene": gene, "retained_roster_row": retained["Roster row"],
                               "removed_roster_row": number, "identical_sequence": True})
            continue
        record = {field: row.get(field, "") for field in FIELDS}
        record.update({ACCESSION: accession, "Gene symbol": gene,
                       "Sequence length (aa)": len(sequence), "Roster row": number,
                       "Gene aliases": gene,
                       "Sequence SHA256": hashlib.sha256(sequence.encode("ascii")).hexdigest()})
        cohort.append(record)
        seen[accession] = record
        sequences[accession] = sequence
    if len(cohort) != expected or len({row[ACCESSION] for row in cohort}) != expected:
        raise ValueError(f"Expected {expected} unique nonempty accessions; obtained {len(cohort)}")
    return cohort, {"roster_rows": len(roster), "sequence_bearing_rows": sequence_rows,
                    "unique_sequence_bearing_accessions": len(cohort),
                    "missing_sequence_rows": missing, "duplicate_rows_removed": duplicates}


def write_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--out", type=Path, default=DATA / "e3_cohort.csv")
    parser.add_argument("--report", type=Path, default=DATA / "cohort_report.json")
    args = parser.parse_args()
    cohort, report = construct_cohort(read_roster(args.input))
    report.update({"input": str(args.input.relative_to(ROOT)) if args.input.is_relative_to(ROOT)
                   else str(args.input), "sheet": "E3 roster",
                   "input_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest()})
    write_csv(args.out, FIELDS, cohort)
    write_json(args.report, report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
