import hashlib
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import call, patch
from urllib.error import HTTPError, URLError

from domains.annotate import main, process
from domains.build_cohort import ACCESSION
from domains.interpro import BASE, AnnotationError, Client, ReleaseMismatch, SCHEMA, normalize

ACC = "Q9UKV5"
PROTEIN_URL = BASE + f"protein/uniprot/{ACC}/"
ENTRIES_URL = BASE + f"entry/all/protein/uniprot/{ACC}/?page_size=200"
ROW = {ACCESSION: ACC, "Gene symbol": "TEST", "Sequence length (aa)": "100",
       "Sequence SHA256": hashlib.sha256(b"A" * 100).hexdigest()}


def envelope(url, payload=None, status=200, version="111.0"):
    return {"schema_version": SCHEMA, "url": url, "retrieved_at": "2026-12-05T00:00:00+00:00",
            "http_status": status,
            "headers": {"InterPro-Version": version, "InterPro-Version-Minor": "0"},
            "payload": payload}


def protein():
    return {"metadata": {"accession": ACC, "length": 100, "sequence": "A" * 100}}


def entry(identifier="PF00001", source="pfam", kind="domain", integrated="IPR000001"):
    return {"metadata": {"accession": identifier, "source_database": source, "type": kind,
                         "name": "Test domain", "integrated": integrated,
                         "member_databases": {"pfam": {"PF00001": "Test domain", "PF99999": "Not observed"}}
                         if source == "interpro" else None},
            "proteins": [{"accession": ACC.lower(), "protein_length": 100,
                          "entry_protein_locations": [{"fragments": [
                              {"start": 5, "end": 20, "dc-status": "CONTINUOUS"}],
                              "model": identifier, "score": 1e-8, "representative": False}]}]}


def page(entries, next_page=None, count=None):
    return {"count": len(entries) if count is None else count,
            "next": next_page, "previous": None, "results": entries}


class InterproTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.client = Client(Path(self.temp.name), delay=0, retries=0)

    def test_mapping_keeps_unintegrated_pfam_and_does_not_invent_hits(self):
        entries = [entry(), entry("IPR000001", "interpro", integrated=None),
                   entry("PF00002", integrated=None)]
        rows = normalize(ROW, entries, [envelope(PROTEIN_URL, protein())])
        self.assertEqual(len(rows), 3)
        mapped = next(r for r in rows if r["domain_accession"] == "PF00001")
        self.assertEqual(mapped["interpro_accession"], "IPR000001")
        self.assertEqual(mapped["interpro_name"], "Test domain")
        self.assertNotIn("PF99999", [r["domain_accession"] for r in rows])
        unintegrated = next(r for r in rows if r["domain_accession"] == "PF00002")
        self.assertEqual(unintegrated["interpro_accession"], "")

    def test_discontinuous_and_repeated_occurrences_are_preserved(self):
        item = entry()
        locations = item["proteins"][0]["entry_protein_locations"]
        locations[0]["fragments"] = [{"start": 5, "end": 10}, {"start": 20, "end": 25}]
        locations.append({"fragments": [{"start": 40, "end": 60}]})
        rows = normalize(ROW, [item], [envelope(PROTEIN_URL, protein())])
        self.assertEqual([(r["start"], r["end"]) for r in rows], [(5, 25), (40, 60)])
        self.assertEqual(len(json.loads(rows[0]["fragments"])), 2)

    def test_strict_type_filter_can_be_changed_from_cached_data(self):
        entries = [entry(kind="repeat")]
        snapshots = [envelope(PROTEIN_URL, protein())]
        self.assertEqual(normalize(ROW, entries, snapshots), [])
        self.assertEqual(len(normalize(ROW, entries, snapshots, ["domain", "repeat"])), 1)

    def test_bad_coordinates_and_missing_locations_fail(self):
        bad = entry()
        bad["proteins"][0]["entry_protein_locations"][0]["fragments"][0]["end"] = 101
        with self.assertRaisesRegex(AnnotationError, "invalid coordinates"):
            normalize(ROW, [bad], [envelope(PROTEIN_URL, protein())])
        bad["proteins"][0]["entry_protein_locations"] = []
        with self.assertRaisesRegex(AnnotationError, "missing locations"):
            normalize(ROW, [bad], [envelope(PROTEIN_URL, protein())])

    def test_successful_204_is_zero_only_after_protein_verification(self):
        with patch.object(self.client, "request", side_effect=[
                envelope(PROTEIN_URL, protein()), envelope(ENTRIES_URL, status=204)]):
            rows, status = process(ROW, self.client, ["domain"])
        self.assertEqual(rows, [])
        self.assertEqual(status["status"], "success_no_domains")
        self.assertEqual(status["domain_occurrences"], 0)

    def test_failed_request_is_never_no_domain(self):
        with patch.object(self.client, "request", side_effect=AnnotationError("timeout")):
            rows, status = process(ROW, self.client, ["domain"])
        self.assertEqual(rows, [])
        self.assertEqual(status["status"], "failed")
        self.assertEqual(status["domain_occurrences"], "")

    def test_malformed_success_response_fails(self):
        with patch.object(self.client, "request", side_effect=[
                envelope(PROTEIN_URL, protein()), envelope(ENTRIES_URL, {"unexpected": []})]):
            _, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "failed")

    def test_changed_sequence_is_unresolved_before_annotation_request(self):
        data = protein()
        data["metadata"]["sequence"] = "C" * 100
        with patch.object(self.client, "request", return_value=envelope(PROTEIN_URL, data)) as request:
            _, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "unresolved")
        self.assertEqual(request.call_count, 1)

    def test_cache_resume_and_pagination_after_failure(self):
        next_url = ENTRIES_URL + "&cursor=next"
        with patch.object(self.client, "request", side_effect=[
                envelope(PROTEIN_URL, protein()),
                envelope(ENTRIES_URL, page([entry()], next_url, count=2)),
                AnnotationError("temporary outage")]):
            _, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "failed")
        self.assertFalse((Path(self.temp.name) / ACC / "entries_0002.json").exists())
        with patch.object(self.client, "request", return_value=envelope(
                next_url, page([entry("PF00002", integrated=None)], count=2))) as request:
            rows, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "success_with_domains")
        self.assertEqual(len(rows), 2)
        self.assertEqual(request.call_count, 1)
        with patch.object(self.client, "request", side_effect=AssertionError("Network must not run")):
            replay, status = process(ROW, self.client, ["domain"])
        self.assertEqual(replay, rows)

    def test_incomplete_pagination_does_not_export_partial_hits(self):
        with patch.object(self.client, "request", side_effect=[
                envelope(PROTEIN_URL, protein()), envelope(ENTRIES_URL, page([entry()], count=2))]):
            rows, status = process(ROW, self.client, ["domain"])
        self.assertEqual(rows, [])
        self.assertEqual(status["status"], "failed")

    def test_mixed_release_rejected_without_overwriting_cache(self):
        with patch.object(self.client, "request", return_value=envelope(PROTEIN_URL, protein())):
            self.client.get(PROTEIN_URL, f"{ACC}/protein.json")
        with patch.object(self.client, "request", return_value=envelope(ENTRIES_URL, page([]), version="112.0")):
            with self.assertRaisesRegex(AnnotationError, "Mixed API releases"):
                self.client.get(ENTRIES_URL, f"{ACC}/entries_0001.json")
        self.assertFalse((Path(self.temp.name) / ACC / "entries_0001.json").exists())

    def test_offline_missing_cache_is_explicit(self):
        self.client.offline = True
        with patch.object(self.client, "request", side_effect=AssertionError("Network must not run")):
            _, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "not_cached")

    def test_release_mismatch_stops_remaining_requests_and_exports_progress(self):
        out = Path(self.temp.name) / "results"
        with patch("domains.annotate.Client", return_value=self.client), \
                patch.object(self.client, "request", side_effect=ReleaseMismatch("new API release")) as request, \
                redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            code = main(["--accessions", ACC, "C9J1S8", "--out", str(out)])
        self.assertEqual(code, 1)
        self.assertEqual(request.call_count, 1)
        summary = json.loads((out / "coverage_summary.json").read_text())
        self.assertEqual(summary["failed_proteins"], 1)
        self.assertEqual(summary["pending_proteins"], 1)
        self.assertEqual(summary["not_requested_proteins"], 675)

    def test_404_is_unresolved(self):
        error = HTTPError(PROTEIN_URL, 404, "Not Found", {}, None)
        with patch("domains.interpro.urlopen", side_effect=error):
            _, status = process(ROW, self.client, ["domain"])
        self.assertEqual(status["status"], "unresolved")

    def test_timeout_retries_are_bounded(self):
        self.client.retries = 2
        with patch("domains.interpro.urlopen", side_effect=URLError("timed out")) as request, \
                patch("domains.interpro.time.sleep"):
            with self.assertRaisesRegex(AnnotationError, "after 3 attempts"):
                self.client.request(PROTEIN_URL)
        self.assertEqual(request.call_count, 3)

    def test_429_honors_retry_after(self):
        self.client.retries = 1
        error = HTTPError(PROTEIN_URL, 429, "Too Many Requests", {"Retry-After": "7"}, None)
        response = io.BytesIO(json.dumps(protein()).encode())
        response.status = 200
        response.headers = {"InterPro-Version": "111.0", "InterPro-Version-Minor": "0"}
        with patch("domains.interpro.urlopen", side_effect=[error, response]), \
                patch("domains.interpro.time.sleep") as sleep:
            result = self.client.request(PROTEIN_URL)
        self.assertEqual(result["http_status"], 200)
        self.assertIn(call(7.0), sleep.call_args_list)


if __name__ == "__main__":
    unittest.main()
