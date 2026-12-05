import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

from domains.build_cohort import ACCESSION, write_csv
from domains.check_evaluator import evaluator_loaders, smoke_test
from domains.jaccard import (HERE, INDEX_FIELDS, build_matrix, collect_pfam_sets,
                             independent_matrix, jaccard, load_inputs, main, validate_outputs)


def hit(accession="P00001", identifier="PF00001", source="pfam"):
    return {ACCESSION: accession, "annotation_source": source, "domain_accession": identifier,
            "pfam_accession": identifier if source == "pfam" else "", "entry_type": "domain"}


class JaccardTests(unittest.TestCase):
    def test_identical_sets(self):
        self.assertEqual(jaccard({"PF00001", "PF00002"}, {"PF00001", "PF00002"}), 1.0)

    def test_partially_overlapping_sets(self):
        self.assertEqual(jaccard({"PF00001", "PF00002"}, {"PF00002", "PF00003"}), 1 / 3)

    def test_disjoint_sets(self):
        self.assertEqual(jaccard({"PF00001"}, {"PF00002"}), 0.0)

    def test_one_empty_set_in_both_directions(self):
        self.assertEqual(jaccard(set(), {"PF00001"}), 0.0)
        self.assertEqual(jaccard({"PF00001"}, set()), 0.0)

    def test_two_empty_sets_distinct_from_self_similarity(self):
        self.assertEqual(jaccard(set(), set()), 0.0)
        np.testing.assert_array_equal(build_matrix([set(), set()]), np.eye(2))

    def test_symmetry_and_known_matrix_order(self):
        sets = [{"PF00001", "PF00002"}, {"PF00002", "PF00003"}, set(), {"PF00001"}]
        matrix = build_matrix(sets)
        np.testing.assert_array_equal(matrix, matrix.T)
        np.testing.assert_array_equal(matrix, [[1, 1 / 3, 0, 1 / 2], [1 / 3, 1, 0, 0],
                                               [0, 0, 1, 0], [1 / 2, 0, 0, 1]])
        np.testing.assert_array_equal(matrix, independent_matrix(sets))

    def test_repeated_domain_occurrences_count_once(self):
        cohort = [{ACCESSION: "P00001"}, {ACCESSION: "P00002"}]
        sets = collect_pfam_sets(cohort, [hit(), hit(), hit(identifier="PF00002"),
                                         hit("P00002", "PF00002")])
        self.assertEqual(sets, [frozenset({"PF00001", "PF00002"}), frozenset({"PF00002"})])
        self.assertEqual(build_matrix(sets)[0, 1], 0.5)

    def test_interpro_membership_is_not_an_observed_pfam_hit(self):
        row = hit(identifier="IPR000001", source="interpro")
        row["interpro_member_pfam"] = '{"PF00001":"General signature membership"}'
        self.assertEqual(collect_pfam_sets([{ACCESSION: "P00001"}], [row]), [frozenset()])

    def test_unintegrated_pfam_is_retained(self):
        row = hit()
        row["interpro_accession"] = ""
        self.assertEqual(collect_pfam_sets([{ACCESSION: "P00001"}], [row]), [frozenset({"PF00001"})])

    def test_empty_protein_rows_and_cohort_order_are_preserved(self):
        cohort = [{ACCESSION: "P00002"}, {ACCESSION: "P00001"}, {ACCESSION: "P00003"}]
        self.assertEqual(collect_pfam_sets(cohort, [hit()]),
                         [frozenset(), frozenset({"PF00001"}), frozenset()])

    def test_interpro_identifier_cannot_enter_pfam_set(self):
        with self.assertRaisesRegex(ValueError, "inconsistent Pfam"):
            collect_pfam_sets([{ACCESSION: "P00001"}], [hit(identifier="IPR000001")])

    def test_pfam_fields_must_agree(self):
        row = hit()
        row["pfam_accession"] = "PF99999"
        with self.assertRaisesRegex(ValueError, "inconsistent Pfam"):
            collect_pfam_sets([{ACCESSION: "P00001"}], [row])

    def test_foreign_annotation_accession_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "outside cohort"):
            collect_pfam_sets([{ACCESSION: "P00002"}], [hit()])

    def test_repeat_filter_drift_is_rejected(self):
        row = hit()
        row["entry_type"] = "repeat"
        with self.assertRaisesRegex(ValueError, "type=domain"):
            collect_pfam_sets([{ACCESSION: "P00001"}], [row])


class DeliverableTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.out = Path(self.temp.name)
        with redirect_stdout(io.StringIO()):
            main(["--out", str(self.out)])

    def test_saved_deliverables_and_actual_evaluator_loader(self):
        report = json.loads((self.out / "validation_report.json").read_text())
        self.assertTrue(report["all_checks_passed"])
        matrix = np.load(self.out / "domain_jaccard.npy", allow_pickle=False)
        self.assertEqual(matrix.shape, (677, 677))
        self.assertEqual(matrix.dtype, np.dtype("float64"))
        compatibility = smoke_test(self.out / "domain_jaccard.npy", self.out / "domain_jaccard_index.csv")
        self.assertTrue(compatibility["all_checks_passed"])
        self.assertFalse(compatibility["scientific_evaluation_run"])
        self.assertEqual(compatibility["shared_labeled_accessions"], 374)

    def test_shuffled_saved_index_is_rejected(self):
        path = self.out / "domain_jaccard_index.csv"
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f))
        rows[0], rows[1] = rows[1], rows[0]
        write_csv(path, INDEX_FIELDS, rows)
        cohort, annotations, _, _, _ = load_inputs(HERE / "data/e3_cohort.csv", HERE / "results/full")
        with self.assertRaisesRegex(ValueError, "index_order_matches_cohort"):
            validate_outputs(self.out, cohort, annotations)

    def test_valid_looking_but_wrong_score_is_rejected(self):
        path = self.out / "domain_jaccard.npy"
        matrix = np.load(path, allow_pickle=False)
        matrix[0, 1] = matrix[1, 0] = 0.123456789
        np.save(path, matrix, allow_pickle=False)
        cohort, annotations, _, _, _ = load_inputs(HERE / "data/e3_cohort.csv", HERE / "results/full")
        with self.assertRaisesRegex(ValueError, "independent_pfam_calculation"):
            validate_outputs(self.out, cohort, annotations)

    def test_evaluator_loader_rejects_duplicate_accessions(self):
        path = self.out / "duplicate_index.csv"
        write_csv(path, [ACCESSION], [{ACCESSION: "P00001"}, {ACCESSION: "P00001"}])
        scores = self.out / "two.npy"
        np.save(scores, np.eye(2), allow_pickle=False)
        with self.assertRaisesRegex(ValueError, "unique, nonempty"):
            evaluator_loaders()["load_matrix"](scores, path)


if __name__ == "__main__":
    unittest.main()
