"""Retrieve whole-protein InterPro/Pfam annotations for an explicit E3 cohort selection."""

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

from domains.build_cohort import ACCESSION, DATA, write_csv, write_json
from domains.interpro import (ANNOTATION_FIELDS, AnnotationError, CacheMiss, Client,
                              ReleaseMismatch, UnresolvedError, fetch_protein, normalize, utc_now)

HERE = Path(__file__).resolve().parent
STATUS_FIELDS = [ACCESSION, "Gene symbol", "status", "domain_occurrences", "pfam_occurrences",
                 "interpro_occurrences", "last_retrieved_at", "error"]


def load_cohort(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {ACCESSION, "Gene symbol", "Sequence length (aa)", "Sequence SHA256"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Missing cohort columns: {sorted(required - set(reader.fieldnames or []))}")
        rows = list(reader)
    accessions = [row[ACCESSION] for row in rows]
    if len(rows) != 677 or len(set(accessions)) != 677:
        raise ValueError("Cohort must contain exactly 677 unique accessions")
    for row in rows:
        if not re.fullmatch(r"[A-Z0-9]{6}|[A-Z0-9]{10}", row[ACCESSION]):
            raise ValueError(f"Invalid bare UniProt accession: {row[ACCESSION]}")
        if not re.fullmatch(r"[a-f0-9]{64}", row.get("Sequence SHA256", "")):
            raise ValueError(f"Missing sequence checksum for {row[ACCESSION]}; rebuild cohort")
        if int(row["Sequence length (aa)"]) <= 0:
            raise ValueError(f"Invalid sequence length for {row[ACCESSION]}")
    return rows


def process(row, client, entry_types):
    status = {field: "" for field in STATUS_FIELDS}
    status.update({ACCESSION: row[ACCESSION], "Gene symbol": row["Gene symbol"]})
    try:
        entries, envelopes = fetch_protein(client, row)
        annotations = normalize(row, entries, envelopes, entry_types)
        counts = Counter(item["annotation_source"] for item in annotations)
        status.update({"status": "success_with_domains" if annotations else "success_no_domains",
                       "domain_occurrences": len(annotations), "pfam_occurrences": counts["pfam"],
                       "interpro_occurrences": counts["interpro"],
                       "last_retrieved_at": max(e["retrieved_at"] for e in envelopes)})
        return annotations, status
    except ReleaseMismatch:
        raise
    except CacheMiss as exc:
        status.update(status="not_cached", error=str(exc))
    except UnresolvedError as exc:
        status.update(status="unresolved", error=str(exc))
    except (AnnotationError, ValueError, TypeError, KeyError, AttributeError, UnicodeError) as exc:
        status.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    return [], status


def export(out, cohort_path, cohort, selected, annotations, statuses, client, entry_types, interrupted=False):
    counts = Counter(row["status"] for row in statuses)
    summary = {
        "generated_at": utc_now(), "scope": "whole-protein", "total_proteins": len(cohort),
        "selected_proteins": len(selected),
        "proteins_successfully_queried": counts["success_with_domains"] + counts["success_no_domains"],
        "proteins_with_qualifying_domains": counts["success_with_domains"],
        "proteins_successfully_queried_with_no_qualifying_domains": counts["success_no_domains"],
        "failed_or_unresolved_proteins": counts["failed"] + counts["unresolved"] + counts["not_cached"],
        "failed_proteins": counts["failed"], "unresolved_proteins": counts["unresolved"],
        "not_cached_proteins": counts["not_cached"], "not_requested_proteins": counts["not_requested"],
        "pending_proteins": counts["pending"], "annotation_occurrences": len(annotations),
        "occurrences_by_source": dict(Counter(r["annotation_source"] for r in annotations)),
        "entry_types": list(entry_types), "interpro_release": client.pinned_release,
        "pfam_release": None, "pfam_release_note": "Not reported by these API responses; not inferred",
        "network_requests_this_run": client.network_requests, "cache_hits_this_run": client.cache_hits,
        "cache_directory": str(client.cache_dir),
        "cohort_sha256": hashlib.sha256(Path(cohort_path).read_bytes()).hexdigest(),
        "interrupted": interrupted,
    }
    write_csv(out / "annotations.csv", ANNOTATION_FIELDS, annotations)
    write_csv(out / "annotation_status.csv", STATUS_FIELDS, statuses)
    write_json(out / "coverage_summary.json", summary)
    write_csv(out / "coverage_summary.csv", ["metric", "value"],
              [{"metric": key, "value": json.dumps(value) if isinstance(value, (dict, list)) else value}
               for key, value in summary.items()])
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--accessions", nargs="+", help="Pilot accessions (deduplicated, in roster order)")
    selection.add_argument("--all", action="store_true", help="Explicitly select all 677 accessions")
    parser.add_argument("--cohort", type=Path, default=DATA / "e3_cohort.csv")
    parser.add_argument("--cache-dir", type=Path, default=HERE / "cache")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    parser.add_argument("--entry-types", nargs="+", default=["domain"],
                        choices=["domain", "family", "repeat", "homologous_superfamily"])
    parser.add_argument("--delay", type=float, default=1.0, help="Minimum seconds between request starts")
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--retries", type=int, default=3, help="Retries after the initial attempt")
    parser.add_argument("--offline", action="store_true", help="Only read local cached responses")
    parser.add_argument("--refresh", action="store_true", help="Refetch selected records within the pinned release")
    parser.add_argument("--ca-file", type=Path, help="Optional trusted CA bundle; TLS verification stays enabled")
    args = parser.parse_args(argv)
    if args.delay < 0 or args.timeout <= 0 or args.retries < 0:
        parser.error("Require delay >= 0, timeout > 0, and retries >= 0")
    if args.refresh and args.offline:
        parser.error("--refresh and --offline cannot be combined")
    try:
        cohort = load_cohort(args.cohort)
        selected = {row[ACCESSION] for row in cohort} if args.all else set(args.accessions)
        unknown = selected - {row[ACCESSION] for row in cohort}
        if unknown:
            parser.error(f"Accessions outside the sequence-bearing cohort: {sorted(unknown)}")
        client = Client(args.cache_dir, args.delay, args.timeout, args.retries,
                        args.offline, args.refresh, args.ca_file)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    statuses = [{**dict.fromkeys(STATUS_FIELDS, ""), ACCESSION: row[ACCESSION],
                 "Gene symbol": row["Gene symbol"],
                 "status": "pending" if row[ACCESSION] in selected else "not_requested"}
                for row in cohort]
    annotations, interrupted = [], False
    try:
        for i, row in enumerate(cohort):
            if row[ACCESSION] not in selected:
                continue
            records, status = process(row, client, args.entry_types)
            annotations.extend(records)
            statuses[i] = status
            print(f"{row[ACCESSION]}: {status['status']}"
                  + (f" ({status['error']})" if status["error"] else f" ({len(records)} occurrences)"),
                  flush=True)
    except ReleaseMismatch as exc:
        statuses[i].update(status="failed", error=str(exc))
        print(f"Stopped to avoid mixing releases: {exc}", file=sys.stderr)
    except KeyboardInterrupt:
        interrupted = True
        print("Interrupted; exporting current progress. Completed raw requests remain cached.", file=sys.stderr)
    summary = export(args.out, args.cohort, cohort, selected, annotations, statuses,
                     client, args.entry_types, interrupted)
    print(json.dumps(summary, indent=2))
    return 130 if interrupted else (1 if summary["failed_or_unresolved_proteins"] else 0)


if __name__ == "__main__":
    sys.exit(main())
