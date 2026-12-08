import hashlib
import io
import json
import tempfile
import unittest
from contextlib import contextmanager, redirect_stdout
from pathlib import Path

import numpy as np

from domains.build_cohort import ACCESSION, write_csv
from domains.jaccard import read_csv
from domains.windows import (AUDIT_FIELDS, MENTOR, POLICY, ROOT, WINDOW_INDEX_FIELDS,
                             definition_for, digest, main, map_window,
                             pfam_membership, prepare, select_occurrence, validate_outputs)


def protein(gene="TEST", cls="RING", aliases=None):
    return {ACCESSION: "P00001", "Gene symbol": gene, "Gene aliases": aliases or gene,
            "E3-ome class": cls, "E3-ome role": "non-receptor", "Receptor family": "",
            "Sequence length (aa)": "100", "Sequence SHA256": hashlib.sha256(b"A" * 100).hexdigest()}


def mentor(gene="TEST", sheet="RING", marker="IPR001841", column="N", category="G", **values):
    return {"sheet": sheet, "row": 2, "header": {"A": "Gene symbol", column: "Domain evidence"},
            "values": {"A": gene, category: "Category 1", column: marker, **values}}


def hit(identifier="PF00001", source="pfam", start=20, end=40, integrated="IPR001841", occurrence=1,
        fragments=None, entry_type="domain"):
    return {ACCESSION: "P00001", "Gene symbol": "TEST", "annotation_source": source,
            "domain_accession": identifier, "domain_name": "Test native domain", "entry_type": entry_type,
            "start": str(start), "end": str(end), "occurrence": str(occurrence),
            "fragments": json.dumps(fragments or [{"start": start, "end": end, "dc-status": "CONTINUOUS"}]),
            "interpro_accession": integrated if source == "pfam" else identifier,
            "pfam_accession": identifier if source == "pfam" else "",
            "sequence_match": "True", "protein_length": "100", "interpro_version": "111.0",
            "interpro_minor_version": "0", "retrieved_at": "2026-12-05T00:00:00+00:00", "_csv_row": 2}


class WindowPolicyTests(unittest.TestCase):
    def setUp(self):
        self.policy = json.loads(POLICY.read_text())

    def map(self, p=None, kind="catalytic", hits=None, records=None):
        return map_window(p or protein(), 0, kind, "A" * 100, hits or [],
                          records if records is not None else [mentor()], self.policy, {"P00001"})

    def test_actual_pfam_boundary_preferred_without_expanding_to_interpro_span(self):
        row = self.map(hits=[hit(), hit("IPR001841", "interpro", 18, 44)])
        self.assertEqual((row["start_1based"], row["end_1based"], row["window_length_aa"]), (20, 40, 21))
        self.assertEqual(row["window_sequence"], "A" * 21)
        self.assertEqual(row["pfam_accessions"], "PF00001")
        self.assertEqual(len(json.loads(row["annotation_keys_json"])), 2)

    def test_missing_mentor_identity_cannot_be_filled_from_a_ring_hit(self):
        row = self.map(hits=[hit()], records=[mentor(marker="")])
        self.assertEqual(row["reason_code"], "mentor_marker_missing")
        self.assertEqual(row["start_1based"], "")
        self.assertEqual(row["pfam_count"], "")

    def test_negative_curator_category_cannot_map(self):
        record = mentor()
        record["values"]["G"] = "Category 2"
        self.assertEqual(self.map(hits=[hit()], records=[record])["reason_code"], "mentor_curation_not_positive")

    def test_aliases_preserve_both_consistent_mentor_rows(self):
        records = [mentor("ONE"), mentor("TWO")]
        records[1]["row"] = 3
        row = self.map(p=protein("ONE", aliases="ONE;TWO"), hits=[hit()], records=records)
        self.assertEqual(row["window_status"], "mapped")
        self.assertEqual(len(json.loads(row["evidence_refs_json"])), 2)

    def test_alias_disagreement_does_not_select_first_record(self):
        records = [mentor("ONE"), mentor("TWO", marker="IPR011016")]
        row = self.map(p=protein("ONE", aliases="ONE;TWO"), hits=[hit()], records=records)
        self.assertEqual(row["reason_code"], "mentor_records_disagree")

    def test_missing_mentor_record_has_specific_reason(self):
        self.assertEqual(self.map(records=[])["reason_code"], "mentor_record_missing")

    def test_receptor_architecture_does_not_define_either_region(self):
        p = protein(cls="CRL3 substrate receptor (BTB protein)")
        p["E3-ome role"] = "receptor"
        self.assertEqual(self.map(p=p, hits=[hit()])["reason_code"], "receptor_catalytic_region_not_defined")
        self.assertEqual(self.map(p=p, kind="recognition", hits=[hit()])["reason_code"], "recognition_role_not_defined")

    def test_rbr_triad_hit_is_not_substituted_for_an_undefined_family_window(self):
        row = self.map(p=protein(cls="RING-between-RING"), hits=[hit("IPR044066", "interpro")])
        self.assertEqual(row["reason_code"], "rbr_scope_not_defined")

    def test_mixed_mechanism_does_not_choose_hect_or_ring(self):
        row = self.map(p=protein(cls="RING, HECT"), hits=[hit()])
        self.assertEqual(row["reason_code"], "mixed_catalytic_mechanisms")

    def test_maea_route_correction_does_not_create_a_general_class_fallback(self):
        p = protein("MAEA", cls="Degenerate RING (U-box)")
        p[ACCESSION] = "Q7L5Y9"
        self.assertEqual(definition_for(p, "catalytic", [], self.policy)[0], "degenerate_ring")
        self.assertEqual(definition_for(p, "recognition", [], self.policy)[1], "recognition_role_not_defined")
        p[ACCESSION] = "P00001"
        self.assertEqual(definition_for(p, "catalytic", [], self.policy)[0], "ubox")

    def test_ubr12_recognition_requires_mentor_function_and_actual_hit(self):
        record = mentor("UBR1", column="R", marker="E3 activity/N-recognin/N-domain/UBR-box/RING")
        row = self.map(p=protein("UBR1"), kind="recognition", records=[record],
                       hits=[hit("PF02207", integrated="IPR003126")])
        self.assertEqual(row["window_status"], "mapped")
        self.assertIn("20835242", row["evidence_refs_json"])
        self.assertEqual(row["domain_accession"], "PF02207")
        missing = self.map(p=protein("UBR1"), kind="recognition", records=[record])
        self.assertEqual(missing["reason_code"], "no_matching_annotation")

    def test_ubr_box_rule_is_not_transferred_to_ubr5(self):
        row = self.map(p=protein("UBR5", cls="HECT E3 ligase"), kind="recognition",
                       hits=[hit("PF02207", integrated="IPR003126")])
        self.assertEqual(row["reason_code"], "recognition_role_not_defined")

    def test_proposed_atypical_identity_maps_only_the_named_domain(self):
        record = mentor(sheet="Atypical", column="J", category="F", marker="UBC domain")
        row = self.map(p=protein(cls="Atypical E3 (E2/E3 hybrid)"), records=[record],
                       hits=[hit("PF00179", integrated="IPR000608")])
        self.assertEqual(row["window_status"], "mapped")
        self.assertEqual(row["definition_id"], "atypical_ubc")
        self.assertIn("proposed-or-shown", row["status_reason"])

    def test_hect_crosswalk_requires_both_the_mentor_marker_and_a_hect_hit(self):
        p = protein(cls="HECT E3 ligase")
        record = mentor(sheet="HECT", column="L", marker="Yes")
        row = self.map(p=p, records=[record], hits=[hit("PF00632", integrated="IPR000569")])
        self.assertEqual(row["window_status"], "mapped")
        self.assertEqual(row["domain_accession"], "PF00632")
        self.assertEqual(self.map(p=p, records=[record], hits=[hit()])["reason_code"], "no_matching_annotation")
        record["values"]["L"] = ""
        self.assertEqual(self.map(p=p, records=[record], hits=[hit("PF00632")])["reason_code"], "mentor_marker_missing")

    def test_multiple_disjoint_occurrences_remain_unresolved(self):
        row = self.map(hits=[hit(start=10, end=20), hit(start=60, end=70, occurrence=2)])
        self.assertEqual(row["reason_code"], "multiple_domain_occurrences")

    def test_overlapping_competing_pfam_boundaries_are_not_arbitrarily_selected(self):
        selected, reason, _ = select_occurrence([hit(), hit("PF00002", start=25, end=45)], ["IPR001841"])
        self.assertIsNone(selected)
        self.assertEqual(reason, "competing_source_boundaries")

    def test_discontinuous_domain_is_not_converted_to_an_enclosing_window(self):
        fragments = [{"start": 20, "end": 25, "dc-status": "C_TERMINAL_DISC"},
                     {"start": 35, "end": 40, "dc-status": "N_TERMINAL_DISC"}]
        self.assertEqual(self.map(hits=[hit(fragments=fragments)])["reason_code"], "geometry_unresolved")

    def test_mentor_phd_conflict_vetoes_a_ring_annotation(self):
        conflict = mentor(sheet="PHD", M="RING (20-40); PHD (19-41)", O="PHD domain")
        row = self.map(hits=[hit()], records=[mentor(), conflict])
        self.assertEqual(row["reason_code"], "mentor_domain_conflict")
        self.assertIn("PHD domain", row["evidence_refs_json"])
        self.assertEqual(row["start_1based"], "")

    def test_rejected_ubox_conflict_is_still_preserved_when_mapping_ring(self):
        conflict = mentor(sheet="Degenerate RING (U-box)", R="RING and U-box conflict")
        self.assertEqual(self.map(hits=[hit()], records=[mentor(), conflict])["reason_code"], "mentor_domain_conflict")

    def test_pfam_general_membership_is_never_a_hit(self):
        source = hit("IPR001841", "interpro")
        source["interpro_member_pfam"] = '{"PF99999":"Not an observed hit"}'
        row = self.map(hits=[source])
        self.assertEqual(row["window_status"], "mapped")
        self.assertEqual(row["pfam_count"], 0)
        self.assertEqual(row["pfam_accessions"], "")

    def test_families_are_not_added_to_frozen_domain_filter(self):
        row = self.map(hits=[hit("IPR001841", "interpro", entry_type="family")])
        self.assertEqual(row["reason_code"], "no_matching_annotation")

    def test_full_containment_preserves_partial_hits_separately_and_deduplicates_ids(self):
        hits = [hit(start=20, end=40), hit(start=22, end=30, occurrence=2),
                hit("PF00002", start=18, end=30), hit("PF00003", start=41, end=50)]
        ids, included, partial = pfam_membership(hits, 20, 40)
        self.assertEqual(ids, {"PF00001"})
        self.assertEqual(len(included), 2)
        self.assertEqual([h["domain_accession"] for h in partial], ["PF00002"])

    def test_fully_contained_repeat_is_not_added_to_the_domain_only_set(self):
        ids, included, _ = pfam_membership([hit(entry_type="repeat")], 1, 100)
        self.assertEqual(ids, set())
        self.assertEqual(included, [])


@contextmanager
def changed_file(path):
    original = path.read_bytes()
    try:
        yield
    finally:
        path.write_bytes(original)


class WindowArtifactTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        cls.out = Path(cls.temporary.name) / "windows"
        with redirect_stdout(io.StringIO()):
            main(["--out", str(cls.out)])
        cls.inputs = prepare(ROOT / "domains/data/e3_cohort.csv", ROOT / "domains/results/full", MENTOR,
                             ROOT / "alignment/data/E3_substrate_pairs_and_e3_roster.xlsx", POLICY,
                             ROOT / "data_prep/evaluation_ready_pairs_2994.csv")

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def validate(self):
        cohort, annotations, sequences, audit, *_ = self.inputs
        return validate_outputs(self.out, audit, cohort, annotations, sequences)

    def test_saved_artifacts_validate_and_provenance_hashes_match(self):
        self.assertTrue(self.validate()["all_checks_passed"])
        provenance = json.loads((self.out / "provenance.json").read_text())
        for record in provenance["inputs"].values():
            self.assertEqual(digest(ROOT / record["path"]), record["sha256"])
        for name, checksum in provenance["outputs"].items():
            self.assertEqual(digest(self.out / name), checksum)

    def test_real_cohort_has_two_slots_and_the_unique_accession_alias_is_retained(self):
        rows = read_csv(self.out / "window_audit.csv")
        self.assertEqual(len(rows), 1354)
        self.assertEqual(len({(r[ACCESSION], r["window_type"]) for r in rows}), 1354)
        alias = next(r for r in rows if r[ACCESSION] == "C9J1S8" and r["window_type"] == "catalytic")
        self.assertEqual(alias["window_status"], "mapped")
        self.assertEqual(alias["Gene aliases"], "TRIM49D1;TRIM49D2")
        self.assertEqual(len(json.loads(alias["evidence_refs_json"])), 2)

    def test_real_recognition_results_are_narrow_and_do_not_create_catalytic_boundaries(self):
        rows = read_csv(self.out / "window_audit.csv")
        mapped = [r for r in rows if r["window_type"] == "recognition" and r["window_status"] == "mapped"]
        self.assertEqual([r["Gene symbol"] for r in mapped], ["UBR1", "UBR2"])
        self.assertTrue(all((r["start_1based"], r["end_1based"], r["domain_accession"]) ==
                            ("99", "166", "PF02207") for r in mapped))
        catalytic = [r for r in rows if r["window_type"] == "catalytic" and r["Gene symbol"] in ("UBR1", "UBR2")]
        self.assertTrue(all(r["reason_code"] == "mentor_marker_missing" for r in catalytic))

    def test_maea_uses_existing_mentor_rule_and_exact_native_boundary(self):
        rows = read_csv(self.out / "window_audit.csv")
        row = next(r for r in rows if r[ACCESSION] == "Q7L5Y9" and r["window_type"] == "catalytic")
        self.assertEqual((row["window_status"], row["definition_id"], row["domain_accession"]),
                         ("mapped", "degenerate_ring", "IPR044063"))
        self.assertEqual((row["start_1based"], row["end_1based"], row["window_length_aa"]), ("314", "381", "68"))
        self.assertEqual(row["E3-ome class"], "Degenerate RING (U-box)")
        self.assertIn("class routing", row["review_notes"])
        refs = {r["sheet"]: r["cells"] for r in json.loads(row["evidence_refs_json"])}
        self.assertEqual(refs["Degenerate RING (others)"]["J10"]["value"], "IPR044063")
        self.assertEqual(refs["Degenerate RING (U-box)"]["K9"]["value"], "IPR044063")
        index = read_csv(self.out / "catalytic/domain_jaccard_index.csv")
        self.assertEqual(len(index), 304)
        self.assertEqual(sum(r[ACCESSION] == "Q7L5Y9" for r in index), 1)

    def test_nfx1_boundary_is_retained_and_phd_overlap_is_explicit(self):
        rows = read_csv(self.out / "window_audit.csv")
        row = next(r for r in rows if r[ACCESSION] == "Q12986" and r["window_type"] == "catalytic")
        self.assertEqual((row["window_status"], row["start_1based"], row["end_1based"]), ("mapped", "358", "409"))
        self.assertEqual(row["annotation_ambiguity"], "True")
        overlap = json.loads(row["review_annotation_keys_json"])
        self.assertEqual([(r["domain_accession"], r["start"], r["end"]) for r in overlap], [("IPR019787", "355", "411")])
        self.assertIn("annotation ambiguity", row["review_notes"])
        coverage = json.loads((self.out / "coverage_summary.json").read_text())
        self.assertEqual(coverage["by_window_type"]["catalytic"]["mapped_annotation_ambiguity"], 1)

    def test_rnf212b_records_available_domain_without_assigning_a_window(self):
        rows = read_csv(self.out / "window_audit.csv")
        row = next(r for r in rows if r[ACCESSION] == "A8MTL3" and r["window_type"] == "catalytic")
        self.assertEqual(row["reason_code"], "no_matching_annotation")
        self.assertTrue(all(row[k] == "" for k in ["start_1based", "end_1based", "window_sequence", "pfam_count"]))
        self.assertEqual(json.loads(row["annotation_keys_json"]), [])
        available = json.loads(row["review_annotation_keys_json"])
        self.assertEqual({(h["domain_accession"], h["start"], h["end"]) for h in available},
                         {("IPR001841", "5", "43"), ("PF14634", "5", "43")})
        self.assertIn("IPR017907", row["review_notes"])
        self.assertIn("outside policy 1.0", row["review_notes"])

    def test_annotation_ambiguity_flag_tampering_is_detected(self):
        path = self.out / "window_audit.csv"
        with changed_file(path):
            rows = read_csv(path)
            next(r for r in rows if r[ACCESSION] == "Q12986" and r["window_type"] == "catalytic")["annotation_ambiguity"] = "False"
            write_csv(path, AUDIT_FIELDS, rows)
            with self.assertRaisesRegex(ValueError, "audit_matches_source_mapping"):
                self.validate()

    def test_format_compatibility_is_distinct_from_scientific_readiness(self):
        report = json.loads((self.out / "evaluator_compatibility.json").read_text())
        self.assertTrue(report["all_format_checks_passed"])
        self.assertFalse(report["region_comparison_ready"])
        self.assertEqual(report["shared_labeled_accessions"], 0)
        self.assertFalse(report["scientific_evaluation_run"])

    def test_symmetric_valid_looking_matrix_tampering_is_detected(self):
        path = self.out / "catalytic/domain_jaccard.npy"
        with changed_file(path):
            matrix = np.load(path, allow_pickle=False)
            matrix[0, 1] = matrix[1, 0] = 0.123456
            np.save(path, matrix, allow_pickle=False)
            with self.assertRaisesRegex(ValueError, "independent_incidence"):
                self.validate()

    def test_index_shuffle_is_detected(self):
        path = self.out / "catalytic/domain_jaccard_index.csv"
        with changed_file(path):
            rows = read_csv(path)
            rows[0], rows[1] = rows[1], rows[0]
            write_csv(path, WINDOW_INDEX_FIELDS, rows)
            with self.assertRaisesRegex(ValueError, "index_unique_and_ordered"):
                self.validate()

    def test_fabricated_audit_boundary_is_detected(self):
        path = self.out / "window_audit.csv"
        with changed_file(path):
            rows = read_csv(path)
            mapped = next(r for r in rows if r["window_status"] == "mapped")
            mapped["start_1based"] = str(int(mapped["start_1based"]) + 1)
            write_csv(path, AUDIT_FIELDS, rows)
            with self.assertRaisesRegex(ValueError, "actual_annotation_occurrences"):
                self.validate()

    def test_coverage_tampering_is_detected(self):
        path = self.out / "coverage_summary.json"
        with changed_file(path):
            report = json.loads(path.read_text())
            report["both_windows"] = 677
            path.write_text(json.dumps(report))
            with self.assertRaisesRegex(ValueError, "coverage_json"):
                self.validate()

    def test_sequence_unverified_annotation_cannot_supply_a_window(self):
        self.assert_modified_annotation_rejected("sequence_match", "False", "verified sequence")

    def test_invalid_fragment_span_cannot_supply_a_window(self):
        self.assert_modified_annotation_rejected("start", "0", "Invalid coordinate")

    def assert_modified_annotation_rejected(self, field, value, error):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory)
            source = ROOT / "domains/results/full"
            for name in ("annotation_status.csv", "coverage_summary.json"):
                (target / name).write_bytes((source / name).read_bytes())
            annotations = read_csv(source / "annotations.csv")
            annotations[0][field] = value
            write_csv(target / "annotations.csv", list(annotations[0]), annotations)
            with self.assertRaisesRegex(ValueError, error):
                prepare(ROOT / "domains/data/e3_cohort.csv", target, MENTOR,
                        ROOT / "alignment/data/E3_substrate_pairs_and_e3_roster.xlsx", POLICY,
                        ROOT / "data_prep/evaluation_ready_pairs_2994.csv")

    def test_rebuild_is_deterministic(self):
        # Restore the validation report after intentional-corruption tests, then compare all artifacts.
        self.validate()
        before = {str(p.relative_to(self.out)): digest(p) for p in self.out.rglob("*") if p.is_file()}
        with redirect_stdout(io.StringIO()):
            main(["--out", str(self.out)])
        after = {str(p.relative_to(self.out)): digest(p) for p in self.out.rglob("*") if p.is_file()}
        self.assertEqual(before, after)


if __name__ == "__main__":
    unittest.main()
