"""Read-only shared-evaluator loader/alignment smoke test; no scientific evaluation."""

import argparse
import ast
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

from domains.build_cohort import ACCESSION, ROOT, write_json
from domains.jaccard import DEFAULT_OUT


def evaluator_loaders(path=ROOT / "evaluation/evaluate.py"):
    """Execute the evaluator's exact loader definitions without its unused plotting imports."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    selected = [node for node in tree.body
                if (isinstance(node, ast.FunctionDef) and node.name in ("read_csv", "load_matrix"))
                or (isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "ACCESSION"
                                                        for t in node.targets))]
    if len(selected) != 3:
        raise ValueError("Evaluator loader definitions changed; inspect before running the smoke test")
    namespace = {"Path": Path, "csv": csv, "np": np}
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(path), "exec"), namespace)
    return namespace


def smoke_test(matrix_path, index_path):
    loader = evaluator_loaders()
    matrix, positions = loader["load_matrix"](matrix_path, index_path)
    baseline_dir = ROOT / "alignment/results"
    baseline, baseline_positions = loader["load_matrix"](
        baseline_dir / "sw_norm_sqrt.npy", baseline_dir / "e3_index.csv", allow_duplicates=True)
    roster = list(dict.fromkeys(r[ACCESSION] for r in loader["read_csv"](baseline_dir / "e3_index.csv")))
    labeled = set(roster) & {r["e3_accession"] for r in loader["read_csv"](
        ROOT / "data_prep/evaluation_ready_pairs_2994.csv")}
    # Same accession intersection and roster-order rule as evaluator.main().
    shared = [a for a in roster if a in labeled and a in positions and a in baseline_positions]
    domain_order = [positions[a] for a in shared]
    baseline_order = [baseline_positions[a] for a in shared]
    domain_selected = matrix[np.ix_(domain_order, domain_order)]
    baseline_selected = baseline[np.ix_(baseline_order, baseline_order)]
    cohort = [r[ACCESSION] for r in loader["read_csv"](ROOT / "domains/data/e3_cohort.csv")]
    index_order = [r[ACCESSION] for r in loader["read_csv"](index_path)]
    raw = np.load(matrix_path, allow_pickle=False)
    expected_order = [cohort.index(a) for a in shared]
    checks = {
        "evaluator_loader_accepts_matrix_and_unique_index": matrix.shape == (677, 677) and len(positions) == 677,
        "index_order_matches_domain_cohort": index_order == cohort,
        "all_677_alignment_accessions_covered": set(positions) == set(baseline_positions),
        "all_labeled_e3s_covered": set(shared) == labeled and len(shared) == 374,
        "shared_matrix_shapes_match": domain_selected.shape == baseline_selected.shape == (374, 374),
        "accession_aligned_values_match_saved_matrix": bool(np.array_equal(
            domain_selected, raw[np.ix_(expected_order, expected_order)])),
        "shared_off_diagonal_scores_finite": bool(np.isfinite(
            domain_selected[~np.eye(len(shared), dtype=bool)]).all()),
    }
    return {"all_checks_passed": all(checks.values()), "checks": checks,
            "loader_source": "evaluation/evaluate.py: read_csv, load_matrix, ACCESSION",
            "loader_source_sha256": hashlib.sha256((ROOT / "evaluation/evaluate.py").read_bytes()).hexdigest(),
            "method": "Exact loader definitions compiled from the evaluator AST, without plotting imports",
            "limitation": "Loader/alignment smoke test only; full evaluator CLI and plotting imports not exercised",
            "matplotlib_available": bool(importlib.util.find_spec("matplotlib")),
            "matrix_accessions": len(positions), "shared_labeled_accessions": len(shared),
            "shared_matrix_shape": list(domain_selected.shape),
            "scientific_evaluation_run": False, "permutations_or_bootstraps_run": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, default=DEFAULT_OUT / "domain_jaccard.npy")
    parser.add_argument("--index", type=Path, default=DEFAULT_OUT / "domain_jaccard_index.csv")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT / "evaluator_compatibility.json")
    args = parser.parse_args()
    report = smoke_test(args.matrix, args.index)
    write_json(args.out, report)
    print(json.dumps(report, indent=2))
    if not report["all_checks_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
