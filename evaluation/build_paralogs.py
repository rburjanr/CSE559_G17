import csv
from collections import defaultdict
from pathlib import Path
import io
import subprocess

ROOT = Path(__file__).resolve().parents[1]
URL = "https://www.ensembl.org/biomart/martservice"


def biomart(attributes, genes=None):
    columns = "".join(f'<Attribute name="{name}"/>' for name in attributes)
    filter_xml = f'<Filter name="ensembl_gene_id" value="{",".join(genes)}"/>' if genes else ""
    query = f'''<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default">{filter_xml}{columns}</Dataset></Query>'''
    result = subprocess.run(["curl", "-fsSLG", URL, "--data-urlencode", f"query={query}"],
                            check=True, capture_output=True, text=True)
    yield from csv.reader(io.StringIO(result.stdout), delimiter="\t")


def main():
    with (ROOT / "alignment/results/e3_index.csv").open(newline="") as handle:
        roster = {row["UniProt accession"].strip() for row in csv.DictReader(handle)}
    mapping = defaultdict(set)
    rows = biomart(["ensembl_gene_id", "uniprotswissprot", "uniprotsptrembl"])
    if next(rows) != ["Gene stable ID", "UniProtKB/Swiss-Prot ID", "UniProtKB/TrEMBL ID"]:
        raise ValueError("Unexpected BioMart mapping response")
    for gene, swiss, trembl in rows:
        accessions = {swiss, trembl} & roster
        if accessions:
            mapping[gene].update(accessions)
    pairs = set()
    genes = sorted(mapping)
    for start in range(0, len(genes), 50):
        rows = biomart(["ensembl_gene_id", "hsapiens_paralog_ensembl_gene"], genes[start:start + 50])
        if next(rows) != ["Gene stable ID", "Human paralogue gene stable ID"]:
            raise ValueError("Unexpected BioMart paralog response")
        for gene, paralog in rows:
            for a in mapping[gene]:
                for b in mapping[paralog]:
                    if a != b:
                        pairs.add(tuple(sorted((a, b))))
    output = ROOT / "evaluation/data/ensembl_human_paralogs.csv"
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["accession_a", "accession_b"])
        writer.writerows(sorted(pairs))
    print(f"{len(pairs)} pairs written to {output}")


if __name__ == "__main__":
    main()
