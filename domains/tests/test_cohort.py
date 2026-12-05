import csv
import unittest

from domains.build_cohort import ACCESSION, DEFAULT_INPUT, ROOT, construct_cohort, read_roster


def record(accession="P12345", gene="FIRST", sequence="ACD"):
    return {ACCESSION: accession, "Gene symbol": gene, "Protein sequence": sequence,
            "Sequence length (aa)": str(len(sequence)), "E3-ome class": "RING"}


class CohortTests(unittest.TestCase):
    def test_actual_roster_and_alignment_order(self):
        cohort, report = construct_cohort(read_roster(DEFAULT_INPUT))
        self.assertEqual(report["roster_rows"], 679)
        self.assertEqual(report["sequence_bearing_rows"], 678)
        self.assertEqual(len(cohort), 677)
        self.assertEqual([r["accession"] for r in report["missing_sequence_rows"]], ["A0A2R8Y4M4"])
        duplicate = report["duplicate_rows_removed"]
        self.assertEqual(len(duplicate), 1)
        self.assertEqual((duplicate[0]["accession"], duplicate[0]["retained_gene"],
                          duplicate[0]["removed_gene"]), ("C9J1S8", "TRIM49D1", "TRIM49D2"))
        with (ROOT / "alignment/results/e3_index.csv").open(newline="") as handle:
            alignment = list(csv.DictReader(handle))
        expected = list(dict.fromkeys(row[ACCESSION] for row in alignment))
        self.assertEqual([row[ACCESSION] for row in cohort], expected)

    def test_first_occurrence_and_aliases(self):
        cohort, _ = construct_cohort([(2, record()), (3, record(gene="SECOND"))], expected=1)
        self.assertEqual(cohort[0]["Gene symbol"], "FIRST")
        self.assertEqual(cohort[0]["Gene aliases"], "FIRST;SECOND")

    def test_conflicting_duplicate_is_error(self):
        with self.assertRaisesRegex(ValueError, "Conflicting sequences"):
            construct_cohort([(2, record()), (3, record(sequence="ACE"))], expected=1)

    def test_missing_sequence_is_excluded(self):
        cohort, report = construct_cohort([(2, record()), (3, record("Q12345", sequence=""))], expected=1)
        self.assertEqual(len(cohort), 1)
        self.assertEqual(report["missing_sequence_rows"][0]["accession"], "Q12345")

    def test_missing_accession_is_error(self):
        with self.assertRaisesRegex(ValueError, "no accession"):
            construct_cohort([(2, record(accession=""))], expected=1)

    def test_expected_count_is_enforced(self):
        with self.assertRaisesRegex(ValueError, "Expected 677"):
            construct_cohort([(2, record())])

    def test_length_mismatch_is_error(self):
        row = record()
        row["Sequence length (aa)"] = "99"
        with self.assertRaisesRegex(ValueError, "length mismatch"):
            construct_cohort([(2, row)], expected=1)


if __name__ == "__main__":
    unittest.main()
