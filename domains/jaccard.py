"""Build an accession-indexed whole-protein Jaccard matrix from observed Pfam IDs."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np

from domains.annotate import load_cohort
from domains.build_cohort import ACCESSION, ROOT, write_csv, write_json

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = HERE / "results/whole_protein"
INDEX_FIELDS = [ACCESSION, "Gene symbol", "E3-ome class", "E3-ome role", "Receptor family",
                "Sequence length (aa)", "matrix_index", "pfam_count"]
SET_FIELDS = [ACCESSION, "Gene symbol", "E3-ome class", "matrix_index", "pfam_count", "pfam_accessions"]
PAIR_FIELDS = ["gene_a", "accession_a", "gene_b", "accession_b", "jaccard", "shared_pfam_accessions"]


def read_csv(path, required=()):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        return list(reader)


def collect_pfam_sets(cohort, annotations):
    """Use actual Pfam hit rows, never an InterPro entry's general Pfam membership."""
    domains = {row[ACCESSION]: set() for row in cohort}
    if len(domains) != len(cohort) or not all(domains):
        raise ValueError("Cohort accessions must be unique and nonempty")
    for row in annotations:
        accession = row[ACCESSION]
        if accession not in domains:
            raise ValueError(f"Annotation accession outside cohort: {accession}")
        if row["annotation_source"] != "pfam":
            continue
        identifier = row["domain_accession"]
        if (not re.fullmatch(r"PF\d{5}", identifier)
                or row.get("pfam_accession") != identifier):
            raise ValueError(f"{accession}: invalid or inconsistent Pfam identifier {identifier}")
        if row["entry_type"] != "domain":
            raise ValueError(f"{accession}: expected normalized type=domain, got {row['entry_type']}")
        domains[accession].add(identifier)
    return [frozenset(domains[row[ACCESSION]]) for row in cohort]


def jaccard(left, right):
    """Off-diagonal set similarity; an empty union gives zero. Identity is handled separately."""
    left, right = frozenset(left), frozenset(right)
    union = left | right
    return len(left & right) / len(union) if union else 0.0


def build_matrix(domain_sets):
    sets = [frozenset(group) for group in domain_sets]
    matrix = np.eye(len(sets), dtype=np.float64)
    for i, left in enumerate(sets):
        for j in range(i + 1, len(sets)):
            matrix[i, j] = matrix[j, i] = jaccard(left, sets[j])
    return matrix


def load_inputs(cohort_path, annotation_dir):
    cohort = load_cohort(cohort_path)
    if any(not row.get("E3-ome class") for row in cohort):
        raise ValueError("Missing E3-ome class in cohort")
    paths = {"cohort": Path(cohort_path), "annotations": annotation_dir / "annotations.csv",
             "status": annotation_dir / "annotation_status.csv",
             "coverage": annotation_dir / "coverage_summary.json"}
    annotations = read_csv(paths["annotations"],
                           [ACCESSION, "annotation_source", "domain_accession", "pfam_accession",
                            "entry_type", "interpro_version", "interpro_minor_version"])
    statuses = read_csv(paths["status"], [ACCESSION, "status"])
    if [row[ACCESSION] for row in statuses] != [row[ACCESSION] for row in cohort]:
        raise ValueError("Annotation status rows must cover all 677 cohort accessions in order")
    if any(row["status"] not in ("success_with_domains", "success_no_domains") for row in statuses):
        raise ValueError("All 677 annotations must be successful; failures cannot become empty Pfam sets")
    coverage = json.loads(paths["coverage"].read_text(encoding="utf-8"))
    if (coverage["total_proteins"] != 677 or coverage["proteins_successfully_queried"] != 677
            or coverage["failed_or_unresolved_proteins"] != 0 or coverage["entry_types"] != ["domain"]
            or coverage["annotation_occurrences"] != len(annotations)
            or coverage["occurrences_by_source"] != dict(Counter(r["annotation_source"] for r in annotations))):
        raise ValueError("Annotation coverage/filter does not match completed normalized domain data")
    if coverage["cohort_sha256"] != hashlib.sha256(Path(cohort_path).read_bytes()).hexdigest():
        raise ValueError("Cohort checksum differs from the completed annotation cohort")
    version = coverage["interpro_release"]
    if not version.get("interpro_version") or any(
            (r["interpro_version"], r["interpro_minor_version"])
            != (version["interpro_version"], version["interpro_minor_version"]) for r in annotations):
        raise ValueError("Annotation release mismatch")
    return cohort, annotations, collect_pfam_sets(cohort, annotations), coverage, paths


def independent_matrix(domain_sets):
    """Independent incidence-matrix calculation for validating every saved cell."""
    identifiers = sorted(set().union(*domain_sets))
    positions = {identifier: j for j, identifier in enumerate(identifiers)}
    incidence = np.zeros((len(domain_sets), len(identifiers)), dtype=np.int64)
    for i, group in enumerate(domain_sets):
        for identifier in group:
            incidence[i, positions[identifier]] = 1
    intersections = incidence @ incidence.T
    sizes = incidence.sum(axis=1)
    unions = sizes[:, None] + sizes[None, :] - intersections
    expected = np.divide(intersections, unions, out=np.zeros(unions.shape, dtype=np.float64),
                         where=unions != 0)
    np.fill_diagonal(expected, 1.0)
    return expected


def validate_outputs(out, cohort, annotations):
    matrix = np.load(out / "domain_jaccard.npy", allow_pickle=False)
    index = read_csv(out / "domain_jaccard_index.csv", INDEX_FIELDS)
    audit = read_csv(out / "pfam_domain_sets.csv", SET_FIELDS)
    accessions = [row[ACCESSION] for row in cohort]
    supported = collect_pfam_sets(cohort, annotations)
    audited = [frozenset(row["pfam_accessions"].split(";")) if row["pfam_accessions"] else frozenset()
               for row in audit]
    empty = [i for i, group in enumerate(supported) if not group]
    empty_rows = matrix[empty].copy()
    empty_rows[np.arange(len(empty)), empty] = 0
    empty_ok = bool((empty_rows == 0).all())
    checks = {
        "shape_677_by_677": matrix.shape == (677, 677),
        "numeric_dtype": bool(np.issubdtype(matrix.dtype, np.number)),
        "all_finite": bool(np.isfinite(matrix).all()),
        "values_in_unit_interval": bool(((matrix >= 0) & (matrix <= 1)).all()),
        "exactly_symmetric": bool(np.array_equal(matrix, matrix.T)),
        "diagonal_exactly_one": bool(np.array_equal(np.diag(matrix), np.ones(677))),
        "index_677_unique_nonempty_accessions": len(index) == len({r[ACCESSION] for r in index}) == 677
        and all(r[ACCESSION].strip() for r in index),
        "index_order_matches_cohort": [r[ACCESSION] for r in index] == accessions,
        "index_positions_explicit": [r["matrix_index"] for r in index] == [str(i) for i in range(677)],
        "index_gene_and_class_match_cohort": [(r["Gene symbol"], r["E3-ome class"]) for r in index]
        == [(r["Gene symbol"], r["E3-ome class"]) for r in cohort],
        "domain_set_rows_match_cohort_order": [r[ACCESSION] for r in audit] == accessions,
        "all_used_pfam_ids_supported_by_native_annotation_rows": len(audited) == 677
        and all(group <= source for group, source in zip(audited, supported)),
        "all_observed_pfam_ids_included_once_per_set": audited == supported,
        "audit_ids_sorted_and_unique": all(r["pfam_accessions"] == ";".join(sorted(group))
                                           for r, group in zip(audit, audited)),
        "pfam_counts_match_sets": [r["pfam_count"] for r in index]
        == [r["pfam_count"] for r in audit] == [str(len(group)) for group in supported],
        "empty_sets_have_only_self_similarity": empty_ok,
        "matrix_cells_match_independent_pfam_calculation_in_index_order": bool(
            np.array_equal(matrix, independent_matrix(supported))),
    }
    report = {"all_checks_passed": all(checks.values()), "checks": checks,
              "shape": list(matrix.shape), "dtype": str(matrix.dtype),
              "proteins_with_zero_pfam_domains": len(empty),
              "zero_pfam_accessions": [accessions[i] for i in empty]}
    write_json(out / "validation_report.json", report)
    if not report["all_checks_passed"]:
        raise ValueError(f"Validation failed: {[key for key, value in checks.items() if not value]}")
    return report


def describe(matrix, cohort, domain_sets):
    i, j = np.triu_indices(len(cohort), 1)
    values = matrix[i, j]
    ranking = np.argsort(-values, kind="stable")[:10]
    top = []
    for position in ranking:
        a, b = int(i[position]), int(j[position])
        top.append({"gene_a": cohort[a]["Gene symbol"], "accession_a": cohort[a][ACCESSION],
                    "gene_b": cohort[b]["Gene symbol"], "accession_b": cohort[b][ACCESSION],
                    "jaccard": float(values[position]),
                    "shared_pfam_accessions": ";".join(sorted(domain_sets[a] & domain_sets[b]))})
    summary = {"total_proteins": len(cohort), "matrix_shape": list(matrix.shape),
               "matrix_dtype": str(matrix.dtype), "representation": "set of observed Pfam domain accessions",
               "proteins_with_pfam_domains": sum(bool(group) for group in domain_sets),
               "proteins_with_zero_pfam_domains": sum(not group for group in domain_sets),
               "unique_pfam_ids": len(set().union(*domain_sets)),
               "off_diagonal_entries": int(2 * len(values)), "distinct_protein_pairs": len(values),
               "nonzero_off_diagonal_entries": int(2 * np.count_nonzero(values)),
               "nonzero_distinct_protein_pairs": int(np.count_nonzero(values)),
               "mean_off_diagonal_jaccard": float(values.mean()),
               "median_off_diagonal_jaccard": float(np.median(values)),
               "max_off_diagonal_jaccard": float(values.max()),
               "off_diagonal_statistics_population": "all unordered distinct protein pairs, including zeros",
               "top_pair_tie_breaker": "cohort row i, then cohort row j (i < j)",
               "empty_domain_policy": {"diagonal": 1.0, "distinct_both_empty": 0.0,
                                       "exactly_one_empty": 0.0}, "top_10_pairs": top}
    return summary, top


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", type=Path, default=HERE / "data/e3_cohort.csv")
    parser.add_argument("--annotation-dir", type=Path, default=HERE / "results/full")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    cohort, annotations, domain_sets, coverage, paths = load_inputs(args.cohort, args.annotation_dir)
    matrix = build_matrix(domain_sets)
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "domain_jaccard.npy"
    temporary = target.with_name(target.name + ".tmp")
    with temporary.open("wb") as handle:
        np.save(handle, matrix, allow_pickle=False)
    temporary.replace(target)
    index = [{**{field: row.get(field, "") for field in INDEX_FIELDS},
              "matrix_index": i, "pfam_count": len(domain_sets[i])} for i, row in enumerate(cohort)]
    audit = [{**{field: row.get(field, "") for field in SET_FIELDS},
              "matrix_index": i, "pfam_count": len(domain_sets[i]),
              "pfam_accessions": ";".join(sorted(domain_sets[i]))} for i, row in enumerate(cohort)]
    write_csv(args.out / "domain_jaccard_index.csv", INDEX_FIELDS, index)
    write_csv(args.out / "pfam_domain_sets.csv", SET_FIELDS, audit)
    validation = validate_outputs(args.out, cohort, annotations)
    summary, top = describe(matrix, cohort, domain_sets)
    summary.update({"interpro_release": coverage["interpro_release"], "pfam_release": coverage["pfam_release"],
                    "source_entry_types": coverage["entry_types"],
                    "pfam_annotation_occurrences_before_set_deduplication": sum(
                        row["annotation_source"] == "pfam" for row in annotations),
                    "total_pfam_set_memberships": sum(len(group) for group in domain_sets),
                    "inputs": {key: {"path": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT)
                                        else str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                               for key, path in paths.items()},
                    "matrix_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
                    "numpy_version": np.__version__, "validation_passed": validation["all_checks_passed"]})
    write_json(args.out / "summary.json", summary)
    write_csv(args.out / "top_10_pairs.csv", PAIR_FIELDS, top)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
