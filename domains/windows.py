"""Build conservative domain windows and accession-indexed Pfam Jaccard matrices, offline."""

import argparse
import hashlib
import json
import posixpath
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from domains.build_cohort import (ACCESSION, DEFAULT_INPUT, NS, RID, ROOT, SEQUENCE,
                                  construct_cohort, read_roster, write_csv, write_json)
from domains.check_evaluator import evaluator_loaders
from domains.jaccard import (HERE, INDEX_FIELDS, SET_FIELDS, build_matrix,
                            independent_matrix, load_inputs, read_csv)

DEFAULT_OUT = HERE / "results/windows"
POLICY = HERE / "data/window_policy.json"
MENTOR = ROOT / "alignment/data/E3ome_candidate_gene_curation.xlsx"
LABELS = ROOT / "data_prep/evaluation_ready_pairs_2994.csv"
TYPES = ("catalytic", "recognition")
IDENTITY_FIELDS = [ACCESSION, "Gene symbol", "Gene aliases", "E3-ome class", "E3-ome role",
                   "Receptor family", "Sequence length (aa)", "Sequence SHA256"]
AUDIT_FIELDS = ["cohort_index", *IDENTITY_FIELDS, "labeled_evaluation", "window_type",
                "window_status", "reason_code", "status_reason", "definition_id", "definition_version",
                "annotation_source", "domain_accession", "domain_name", "entry_type", "occurrence",
                "start_1based", "end_1based", "coordinate_system", "window_length_aa", "protein_fraction",
                "window_sequence", "window_sequence_sha256", "evidence_refs_json", "annotation_keys_json",
                "evidence_fragments_json", "pfam_count", "pfam_accessions", "pfam_hit_keys_json",
                "partial_pfam_hit_count", "partial_pfam_hit_keys_json", "interpro_version",
                "interpro_minor_version", "annotation_ambiguity", "review_notes",
                "review_annotation_keys_json"]
WINDOW_INDEX_FIELDS = [*INDEX_FIELDS, "cohort_index", "window_type", "definition_id",
                       "start_1based", "end_1based", "window_length_aa"]
COVERAGE_FIELDS = ["window_type", "E3-ome class", "total", "mapped", "unresolved",
                   "mapped_fraction", "labeled_total", "mapped_labeled", "mapped_zero_pfam",
                   "mapped_annotation_ambiguity"]
MENTOR_COLUMNS = {
    "RING": ["A", "G", "N", "K", "L", "M", "R", "U"],
    "Degenerate RING (others)": ["A", "G", "J", "I", "P"],
    "Degenerate RING (U-box)": ["A", "G", "J", "K", "I", "R"],
    "HECT": ["A", "G", "L", "J", "K", "Q", "S"],
    "RBR": ["A", "G", "J", "I", "K", "L", "M", "N", "S"],
    "Atypical": ["A", "F", "H", "J", "K", "Q"],
    "PHD": ["A", "E", "F", "M", "N", "O", "P"],
    "CRL1": ["A", "I", "Q", "S", "T", "M", "N", "O", "AF"],
    "CRL2, CRL5": ["A", "J", "R", "AB", "AC", "W", "X", "Y", "Z"],
    "CRL3": ["A", "I", "Q", "R", "X", "Y", "Z", "M", "N", "O"],
    "CRL4": ["A", "I", "S", "N", "O", "P", "Q"],
    "APC": ["A", "F", "H"],
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def packed(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def read_mentor(path):
    """Preserve stored workbook cells and their exact worksheet coordinates, in memory."""
    result = defaultdict(list)
    with ZipFile(path) as archive:
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ["".join(t.text or "" for t in x.findall(".//m:t", NS))
                       for x in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        rels = {r.attrib["Id"]: r.attrib["Target"] for r in
                ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        for sheet in ET.fromstring(archive.read("xl/workbook.xml")).findall("m:sheets/m:sheet", NS):
            target = rels[sheet.attrib[RID]]
            target = target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/" + target)
            header = None
            for row in ET.fromstring(archive.read(target)).findall("m:sheetData/m:row", NS):
                values = {}
                for cell in row.findall("m:c", NS):
                    value = cell.findtext("m:v", "", NS)
                    if cell.attrib.get("t") == "s":
                        value = strings[int(value)] if value else ""
                    elif cell.attrib.get("t") == "inlineStr":
                        value = "".join(t.text or "" for t in cell.findall(".//m:t", NS))
                    if value:
                        values[re.sub(r"\d", "", cell.attrib["r"])] = value.strip()
                if not values:
                    continue
                if header is None:
                    header = values
                    continue
                if values.get("A"):
                    result[values["A"]].append({"sheet": sheet.attrib["name"],
                                               "row": int(row.attrib["r"]),
                                               "values": values, "header": header})
    return result


def mentor_ref(record, columns):
    return {"input": "mentor_workbook", "sheet": record["sheet"], "row": record["row"],
            "cells": {f"{c}{record['row']}": {"header": record["header"].get(c, ""),
                                               "value": record["values"].get(c, "")}
                      for c in dict.fromkeys(columns)}}


def source_key(hit):
    return {"input": "annotations", "csv_row": hit["_csv_row"],
            **{k: v for k, v in hit.items() if not k.startswith("_")}}


def definition_for(protein, kind, records, policy):
    """Role assignment comes from explicit mentor identities, never protein architecture alone."""
    genes = protein.get("Gene aliases", protein["Gene symbol"]).split(";")
    if kind == "recognition":
        definition = policy["definitions"]["ubr12_recognition"]
        if set(genes) & set(definition["genes"]):
            return "ubr12_recognition", "", ""
        return "", "recognition_role_not_defined", "No supported recognition-domain rule for this protein."
    # MAEA's roster U-box label previously hid its positive Gid-type RING evidence
    # in Degenerate RING (others)!G10/J10 (also repeated in the U-box sheet's K9).
    # Reuse the existing definition for this accession; do not add a general fallback.
    if protein[ACCESSION] == "Q7L5Y9" and "MAEA" in genes:
        return "degenerate_ring", "", ""
    cls = protein["E3-ome class"]
    if ("RING, HECT" in cls or "atypical" in cls.lower() and cls.startswith(("RING", "Degenerate"))
            or cls.startswith("RING,") and "degenerate RING" in cls):
        return "", "mixed_catalytic_mechanisms", "Mentor classification names competing catalytic mechanisms."
    if cls.startswith("RING-between-RING"):
        return "", "rbr_scope_not_defined", "RBR family evidence does not specify the intended catalytic window."
    if cls.startswith("HECT"):
        return "hect", "", ""
    if cls.startswith("Degenerate RING (U-box)"):
        return "ubox", "", ""
    if cls.startswith("Degenerate RING"):
        return "degenerate_ring", "", ""
    if cls.startswith("RING"):
        if any(r["sheet"] == "Atypical" and "RZ" in r["values"].get("J", "") for r in records):
            return "", "mixed_catalytic_mechanisms", "Mentor also proposes an RZ/RING mechanism."
        return "ring", "", ""
    if cls.startswith("Atypical"):
        for record in records:
            if record["sheet"] == "Atypical":
                for key in ("atypical_a20", "atypical_ubc"):
                    if record["values"].get("J") == policy["definitions"][key]["marker"]:
                        return key, "", ""
        return "", "atypical_region_not_defined", "No uniquely specified supported atypical catalytic domain."
    return "", "receptor_catalytic_region_not_defined", "Receptor classification supplies no catalytic-domain rule."


def conflict_refs(records):
    refs = []
    for record in records:
        values = record["values"]
        if record["sheet"] == "PHD" and values.get("M"):
            refs.append(mentor_ref(record, ["A", "E", "F", "M", "N", "O", "P"]))
        if record["sheet"] == "Degenerate RING (U-box)" and "conflict" in values.get("R", "").lower():
            refs.append(mentor_ref(record, ["A", "G", "H", "I", "J", "K", "R"]))
    return refs


def select_occurrence(candidates, identifiers):
    """Select an observed boundary only if the candidates support one continuous occurrence."""
    if not candidates:
        return None, "no_matching_annotation", "No normalized domain hit matches the mentor definition."
    if any(len(json.loads(h["fragments"])) != 1 or
           json.loads(h["fragments"])[0].get("dc-status") != "CONTINUOUS" for h in candidates):
        return None, "geometry_unresolved", "Discontinuous annotation requires an explicit geometry policy."
    ordered = sorted(candidates, key=lambda h: (int(h["start"]), int(h["end"])))
    groups, right = 0, -1
    for hit in ordered:
        if int(hit["start"]) > right:
            groups += 1
        right = max(right, int(hit["end"]))
    if groups != 1:
        return None, "multiple_domain_occurrences", "Multiple disjoint candidate occurrences; no region is chosen."
    preferred = [h for h in candidates if h["annotation_source"] == "pfam"]
    if not preferred:
        for identifier in identifiers:
            preferred = [h for h in candidates if h["domain_accession"] == identifier]
            if preferred:
                break
    if len({(h["start"], h["end"]) for h in preferred}) != 1:
        return None, "competing_source_boundaries", "Preferred source supplies multiple distinct boundaries."
    return sorted(preferred, key=lambda h: (h["domain_accession"], int(h["occurrence"])))[0], "mapped", ""


def pfam_membership(hits, start, end):
    contained, partial = [], []
    for hit in hits:
        if hit["annotation_source"] != "pfam" or hit["entry_type"] != "domain":
            continue
        fragments = json.loads(hit["fragments"])
        if all(start <= f["start"] <= f["end"] <= end for f in fragments):
            contained.append(hit)
        elif any(f["start"] <= end and f["end"] >= start for f in fragments):
            partial.append(hit)
    return frozenset(h["domain_accession"] for h in contained), contained, partial


def map_window(protein, cohort_index, kind, sequence, hits, records, policy, labeled):
    row = {field: "" for field in AUDIT_FIELDS}
    row.update({field: protein.get(field, "") for field in IDENTITY_FIELDS})
    row.update(cohort_index=cohort_index, window_type=kind, labeled_evaluation=protein[ACCESSION] in labeled,
               coordinate_system="1-based inclusive", definition_version=policy["version"],
               evidence_refs_json=packed([mentor_ref(r, MENTOR_COLUMNS[r["sheet"]])
                                          for r in records if r["sheet"] in MENTOR_COLUMNS]),
               annotation_keys_json="[]", evidence_fragments_json="[]",
               pfam_hit_keys_json="[]", partial_pfam_hit_keys_json="[]",
               annotation_ambiguity=False, review_annotation_keys_json="[]")
    definition_id, reason, explanation = definition_for(protein, kind, records, policy)
    row["definition_id"] = definition_id
    row.update(window_status="definition_unresolved", reason_code=reason, status_reason=explanation)
    if not definition_id:
        return row
    definition = policy["definitions"][definition_id]
    matches = [r for r in records if r["sheet"] == definition["sheet"]]
    if not matches:
        row.update(reason_code="mentor_record_missing", status_reason="No mentor gene record in the required class sheet.")
        return row
    column, category = definition["column"], definition["category_column"]
    row["evidence_refs_json"] = packed([mentor_ref(r, ["A", category, column]) for r in matches])
    if len({(r["values"].get(category, ""), r["values"].get(column, "")) for r in matches}) != 1:
        row.update(reason_code="mentor_records_disagree", status_reason="Accession aliases have different mentor domain/curation evidence.")
        return row
    record = matches[0]
    if record["values"].get(category) != definition["category"]:
        row.update(window_status="mentor_not_confirmed", reason_code="mentor_curation_not_positive",
                   status_reason="Relevant mentor sheet does not confirm Category 1 membership.")
        return row
    marker = record["values"].get(column, "")
    if ("marker" in definition and marker != definition["marker"] or
            any(term not in marker for term in definition.get("required_terms", []))):
        row.update(window_status="mentor_marker_missing", reason_code="mentor_marker_missing",
                   status_reason="Required mentor domain/function marker is absent.")
        return row
    identifiers = definition.get("interpro_ids", re.findall(r"IPR\d{6}", marker))
    pfam_ids = definition.get("pfam_ids", [])
    if not identifiers and not pfam_ids:
        row.update(window_status="mentor_marker_missing", reason_code="mentor_marker_missing",
                   status_reason="Mentor supplies no explicit domain identity for this rule.")
        return row
    if "functional_support" in definition:
        row["evidence_refs_json"] = packed(json.loads(row["evidence_refs_json"]) + [
            {"input": "policy", "definition": definition_id, "functional_support": definition["functional_support"]}])
    candidates = [h for h in hits if h["entry_type"] == "domain" and
                  ((h["annotation_source"] == "interpro" and h["domain_accession"] in identifiers) or
                   (h["annotation_source"] == "pfam" and
                    (h["domain_accession"] in pfam_ids or h["interpro_accession"] in identifiers)))]
    row["annotation_keys_json"] = packed([source_key(h) for h in candidates])
    conflicts = conflict_refs(records) if kind == "catalytic" else []
    if conflicts:
        row.update(window_status="conflicting_evidence", reason_code="mentor_domain_conflict",
                   status_reason="Mentor records RING/PHD or RING/U-box conflicts; no automatic resolution.",
                   evidence_refs_json=packed(json.loads(row["evidence_refs_json"]) + conflicts))
        return row
    selected, reason, explanation = select_occurrence(candidates, identifiers)
    if selected is None:
        status = "multiple_candidates" if reason in ("multiple_domain_occurrences", "competing_source_boundaries") else reason
        row.update(window_status=status, reason_code=reason, status_reason=explanation)
        return row
    start, end = int(selected["start"]), int(selected["end"])
    window = sequence[start - 1:end]
    pfam_set, contained, partial = pfam_membership(hits, start, end)
    row.update(window_status="mapped", reason_code="mapped",
               status_reason=definition["description"], start_1based=start, end_1based=end,
               window_length_aa=len(window), protein_fraction=len(window) / len(sequence),
               window_sequence=window, window_sequence_sha256=hashlib.sha256(window.encode("ascii")).hexdigest(),
               evidence_fragments_json=selected["fragments"], pfam_count=len(pfam_set),
               pfam_accessions=";".join(sorted(pfam_set)),
               pfam_hit_keys_json=packed([source_key(h) for h in contained]),
               partial_pfam_hit_count=len(partial), partial_pfam_hit_keys_json=packed([source_key(h) for h in partial]))
    for field in ("annotation_source", "domain_accession", "domain_name", "entry_type", "occurrence",
                  "interpro_version", "interpro_minor_version"):
        row[field] = selected[field]
    return row


def add_review_notes(row, protein, hits, records):
    """Record the three reviewed cases without changing general biological rules."""
    if row["window_type"] != "catalytic":
        return
    accession = protein[ACCESSION]
    if accession == "Q7L5Y9":
        if (row["window_status"], row["domain_accession"], row["start_1based"], row["end_1based"]) != (
                "mapped", "IPR044063", 314, 381):
            raise ValueError("MAEA correction requires the mentor-supported IPR044063 occurrence at 314-381")
        refs = [mentor_ref(r, ["A", "G", "J", "K"]) for r in records
                if r["sheet"] == "Degenerate RING (U-box)"]
        row["evidence_refs_json"] = packed(json.loads(row["evidence_refs_json"]) + refs)
        row["review_notes"] = ("Previous class routing to the U-box sheet missed the positive IPR044063 evidence "
                               "in Degenerate RING (others). Corrected using the existing degenerate_ring rule; "
                               "the original roster class is preserved.")
    elif accession == "Q12986":
        overlap = [h for h in hits if h["annotation_source"] == "interpro" and
                   h["domain_accession"] == "IPR019787" and (int(h["start"]), int(h["end"])) == (355, 411)]
        if (row["window_status"], row["domain_accession"], row["start_1based"], row["end_1based"]) != (
                "mapped", "IPR001841", 358, 409) or len(overlap) != 1:
            raise ValueError("NFX1 review requires its existing RING mapping and overlapping PHD occurrence")
        row["annotation_ambiguity"] = True
        row["review_notes"] = ("Mentor-supported RING window IPR001841 at 358-409 retained. It overlaps the "
                               "IPR019787 PHD annotation at 355-411; this is an annotation ambiguity, "
                               "not a resolved domain-identity reassignment.")
        row["review_annotation_keys_json"] = packed([source_key(h) for h in overlap])
    elif accession == "A8MTL3":
        available = [h for h in hits if h["domain_accession"] in ("IPR001841", "PF14634") and
                     (int(h["start"]), int(h["end"])) == (5, 43)]
        if row["window_status"] != "no_matching_annotation" or len(available) != 2:
            raise ValueError("RNF212B review requires the unresolved mentor ID link and available RING annotations")
        row["review_notes"] = ("RING-domain annotations IPR001841 and PF14634 exist at 5-43. Mentor RING!N267 "
                               "instead names the conserved-site ID IPR017907. Linking these identities requires "
                               "an additional crosswalk outside policy 1.0; the window remains unresolved.")
        row["review_annotation_keys_json"] = packed([source_key(h) for h in available])


def prepare(cohort_path, annotation_dir, mentor_path, roster_path, policy_path, labels_path):
    cohort, annotations, _, annotation_coverage, paths = load_inputs(cohort_path, annotation_dir)
    built, _ = construct_cohort(read_roster(roster_path))
    if [{k: str(v) for k, v in r.items()} for r in built] != cohort:
        raise ValueError("Roster sequences/metadata differ from the frozen annotation cohort")
    sequences = {r[ACCESSION]: r[SEQUENCE] for _, r in read_roster(roster_path) if r[SEQUENCE]}
    grouped = defaultdict(list)
    seen = set()
    for line, hit in enumerate(annotations, 2):
        if hit["sequence_match"] != "True":
            raise ValueError("Window coordinates require verified sequence identity")
        source, identifier = hit["annotation_source"], hit["domain_accession"]
        key = (hit[ACCESSION], source, identifier, hit["occurrence"])
        pattern = r"PF\d{5}" if source == "pfam" else r"IPR\d{6}"
        if (source not in ("pfam", "interpro") or hit["entry_type"] != "domain" or
                not re.fullmatch(pattern, identifier) or int(hit["occurrence"]) < 1 or key in seen):
            raise ValueError("Invalid or duplicate native domain annotation identity")
        seen.add(key)
        length = len(sequences[hit[ACCESSION]])
        fragments = json.loads(hit["fragments"])
        if (not fragments or int(hit["protein_length"]) != length or
                any(type(f.get("start")) is not int or type(f.get("end")) is not int or
                    not 1 <= f["start"] <= f["end"] <= length for f in fragments) or
                int(hit["start"]) != min(f["start"] for f in fragments) or
                int(hit["end"]) != max(f["end"] for f in fragments)):
            raise ValueError("Invalid coordinate/fragment geometry in annotations")
        hit["_csv_row"] = line
        grouped[hit[ACCESSION]].append(hit)
    mentor, policy = read_mentor(mentor_path), json.loads(policy_path.read_text(encoding="utf-8"))
    labeled = {r["e3_accession"] for r in read_csv(labels_path)} & set(sequences)
    audit = []
    for i, protein in enumerate(cohort):
        records = [r for gene in protein["Gene aliases"].split(";") for r in mentor.get(gene, [])]
        # Aliases may share consistent mentor evidence; preserve every supporting cell.
        for kind in TYPES:
            row = map_window(protein, i, kind, sequences[protein[ACCESSION]],
                             grouped[protein[ACCESSION]], records, policy, labeled)
            add_review_notes(row, protein, grouped[protein[ACCESSION]], records)
            audit.append(row)
    paths.update(mentor_workbook=mentor_path, roster=roster_path, policy=policy_path,
                 evaluation_labels=labels_path, builder=Path(__file__),
                 cohort_builder=HERE / "build_cohort.py", annotation_loader=HERE / "annotate.py",
                 jaccard_builder=HERE / "jaccard.py", evaluator_loader_adapter=HERE / "check_evaluator.py",
                 evaluator=ROOT / "evaluation/evaluate.py",
                 alignment_matrix=ROOT / "alignment/results/sw_norm_sqrt.npy",
                 alignment_index=ROOT / "alignment/results/e3_index.csv")
    return cohort, annotations, sequences, audit, labeled, paths, annotation_coverage


def coverage_report(audit, cohort, labeled):
    rows, detail = [], {}
    for kind in TYPES:
        slots = [r for r in audit if r["window_type"] == kind]
        mapped = [r for r in slots if r["window_status"] == "mapped"]
        detail[kind] = {"mapped": len(mapped), "unresolved": len(slots) - len(mapped),
                        "mapped_labeled": sum(r[ACCESSION] in labeled for r in mapped),
                        "unresolved_labeled": sum(r[ACCESSION] in labeled for r in slots if r["window_status"] != "mapped"),
                        "matrix_shape": [len(mapped), len(mapped)],
                        "mapped_zero_pfam": sum(r["pfam_count"] == 0 for r in mapped),
                        "mapped_with_pfam": sum(r["pfam_count"] > 0 for r in mapped),
                        "pfam_set_memberships": sum(r["pfam_count"] for r in mapped),
                        "mapped_with_partial_pfam_hits": sum(r["partial_pfam_hit_count"] > 0 for r in mapped),
                        "partial_pfam_hit_occurrences": sum(r["partial_pfam_hit_count"] for r in mapped),
                        "mapped_annotation_ambiguity": sum(r["annotation_ambiguity"] for r in mapped),
                        "annotation_ambiguity_accessions": [r[ACCESSION] for r in mapped if r["annotation_ambiguity"]],
                        "status_counts": dict(sorted(Counter(r["window_status"] for r in slots).items())),
                        "unresolved_reasons": dict(sorted(Counter(r["reason_code"] for r in slots
                                                                  if r["window_status"] != "mapped").items())),
                        "unresolved_labeled_reasons": dict(sorted(Counter(r["reason_code"] for r in slots
                            if r["window_status"] != "mapped" and r[ACCESSION] in labeled).items()))}
        for cls in ["ALL", *sorted({r["E3-ome class"] for r in cohort})]:
            subset = [r for r in slots if cls == "ALL" or r["E3-ome class"] == cls]
            valid = [r for r in subset if r["window_status"] == "mapped"]
            rows.append({"window_type": kind, "E3-ome class": cls, "total": len(subset),
                         "mapped": len(valid), "unresolved": len(subset) - len(valid),
                         "mapped_fraction": len(valid) / len(subset),
                         "labeled_total": sum(r[ACCESSION] in labeled for r in subset),
                         "mapped_labeled": sum(r[ACCESSION] in labeled for r in valid),
                         "mapped_zero_pfam": sum(r["pfam_count"] == 0 for r in valid),
                         "mapped_annotation_ambiguity": sum(r["annotation_ambiguity"] for r in valid)})
    both = set.intersection(*[{r[ACCESSION] for r in audit if r["window_type"] == kind and
                              r["window_status"] == "mapped"} for kind in TYPES])
    return {"total_proteins": len(cohort), "audit_rows": len(audit), "labeled_total": len(labeled),
            "by_window_type": detail, "both_windows": len(both), "both_windows_labeled": len(both & labeled),
            "both_window_accessions": [r[ACCESSION] for r in cohort if r[ACCESSION] in both],
            "neither_window": len(cohort) - len({r[ACCESSION] for r in audit if r["window_status"] == "mapped"}),
            "coverage_denominator": "All 677 sequence-bearing unique cohort accessions, including unresolved slots",
            "region_comparison_ready": len(both & labeled) >= 6}, rows


def export_matrices(out, audit):
    for kind in TYPES:
        target = out / kind
        target.mkdir(parents=True, exist_ok=True)
        mapped = [r for r in audit if r["window_type"] == kind and r["window_status"] == "mapped"]
        sets = [frozenset(r["pfam_accessions"].split(";")) if r["pfam_accessions"] else frozenset() for r in mapped]
        temporary = target / "domain_jaccard.npy.tmp"
        with temporary.open("wb") as handle:
            np.save(handle, build_matrix(sets), allow_pickle=False)
        temporary.replace(target / "domain_jaccard.npy")
        index = [{**{k: r.get(k, "") for k in WINDOW_INDEX_FIELDS}, "matrix_index": i}
                 for i, r in enumerate(mapped)]
        set_rows = [{**{k: r.get(k, "") for k in SET_FIELDS}, "matrix_index": i}
                    for i, r in enumerate(mapped)]
        write_csv(target / "domain_jaccard_index.csv", WINDOW_INDEX_FIELDS, index)
        write_csv(target / "pfam_domain_sets.csv", SET_FIELDS, set_rows)


def check_evaluator(out, cohort, labeled):
    loader = evaluator_loaders()
    alignment = ROOT / "alignment/results"
    baseline, baseline_positions = loader["load_matrix"](alignment / "sw_norm_sqrt.npy",
                                                         alignment / "e3_index.csv", allow_duplicates=True)
    order = list(baseline_positions)
    loaded, checks, reports = {}, {}, {}
    for kind in TYPES:
        target = out / kind
        matrix, positions = loader["load_matrix"](target / "domain_jaccard.npy", target / "domain_jaccard_index.csv")
        loaded[kind] = (matrix, positions)
        shared = [a for a in order if a in labeled and a in positions]
        selected = matrix[np.ix_([positions[a] for a in shared], [positions[a] for a in shared])]
        expected = [r[ACCESSION] for r in cohort if r[ACCESSION] in positions]
        checks[kind + "_loader_and_order"] = list(positions) == expected and matrix.shape == (len(positions), len(positions))
        checks[kind + "_finite_labeled_scores"] = bool(np.isfinite(selected).all())
        reports[kind] = {"matrix_accessions": len(positions), "labeled_accessions": len(shared),
                         "labeled_matrix_shape": list(selected.shape), "standalone_cli_cohort_large_enough": len(shared) >= 6}
    shared = [a for a in order if a in labeled and all(a in p for _, p in loaded.values())]
    shapes = []
    for matrix, positions in [*loaded.values(), (baseline, baseline_positions)]:
        selected = matrix[np.ix_([positions[a] for a in shared], [positions[a] for a in shared])]
        shapes.append(list(selected.shape))
    checks["paired_views_align_by_accession"] = all(s == [len(shared), len(shared)] for s in shapes)
    return {"all_format_checks_passed": all(checks.values()), "checks": checks, "by_window_type": reports,
            "shared_labeled_accessions": len(shared), "shared_matrix_shape": [len(shared), len(shared)],
            "shared_accessions": shared, "region_comparison_ready": len(shared) >= 6,
            "minimum_cli_labeled_cohort": 6,
            "readiness_reason": "ready" if len(shared) >= 6 else "Fewer than six common labeled E3s; evaluator CLI would reject this comparison.",
            "method": "Exact read_csv/load_matrix/ACCESSION definitions compiled from evaluation/evaluate.py; accession intersection follows evaluator.main",
            "evaluator_sha256": digest(ROOT / "evaluation/evaluate.py"),
            "scientific_evaluation_run": False,
            "limitation": "Loader and accession-alignment validation only; no retrieval metrics, plotting, permutations or bootstraps."}


def validate_outputs(out, expected_audit, cohort, annotations, sequences):
    saved = read_csv(out / "window_audit.csv", AUDIT_FIELDS)
    expected = [{k: str(r[k]) for k in AUDIT_FIELDS} for r in expected_audit]
    checks = {"audit_matches_source_mapping": saved == expected,
              "one_slot_per_accession_and_type": [(r[ACCESSION], r["window_type"]) for r in saved] ==
              [(p[ACCESSION], kind) for p in cohort for kind in TYPES]}
    labeled = {r[ACCESSION] for r in expected_audit if r["labeled_evaluation"]}
    coverage, coverage_rows = coverage_report(expected_audit, cohort, labeled)
    checks["coverage_json_matches_audit"] = json.loads((out / "coverage_summary.json").read_text()) == coverage
    checks["coverage_csv_matches_audit"] = read_csv(out / "coverage_summary.csv", COVERAGE_FIELDS) == [
        {k: str(r[k]) for k in COVERAGE_FIELDS} for r in coverage_rows]
    blank_fields = ["start_1based", "end_1based", "window_length_aa", "protein_fraction", "window_sequence",
                    "window_sequence_sha256", "pfam_count", "pfam_accessions", "annotation_source", "domain_accession"]
    checks["unresolved_slots_have_no_invented_coordinates_or_empty_sets"] = all(
        all(r[k] == "" for k in blank_fields) for r in saved if r["window_status"] != "mapped")
    checks["mapped_sequences_and_hashes_match_roster"] = all(
        1 <= int(r["start_1based"]) <= int(r["end_1based"]) <= len(sequences[r[ACCESSION]]) and
        r["window_sequence"] == sequences[r[ACCESSION]][int(r["start_1based"]) - 1:int(r["end_1based"])] and
        int(r["window_length_aa"]) == len(r["window_sequence"]) and
        r["window_sequence_sha256"] == hashlib.sha256(r["window_sequence"].encode("ascii")).hexdigest()
        for r in saved if r["window_status"] == "mapped")
    annotation_records = {h["_csv_row"]: source_key(h) for h in annotations}
    checks["review_annotations_are_actual_native_source_records"] = all(
        h == annotation_records.get(h.get("csv_row")) and h[ACCESSION] == r[ACCESSION]
        for r in saved for h in json.loads(r["review_annotation_keys_json"]))
    checks["mapped_annotation_ambiguity_has_overlapping_evidence"] = all(
        r["window_status"] == "mapped" and bool(json.loads(r["review_annotation_keys_json"])) and
        all(int(h["start"]) <= int(r["end_1based"]) and int(h["end"]) >= int(r["start_1based"])
            for h in json.loads(r["review_annotation_keys_json"]))
        for r in saved if r["annotation_ambiguity"] == "True")
    groups = defaultdict(list)
    for hit in annotations:
        groups[hit[ACCESSION]].append(hit)
    for kind in TYPES:
        mapped = [r for r in saved if r["window_type"] == kind and r["window_status"] == "mapped"]
        target = out / kind
        matrix = np.load(target / "domain_jaccard.npy", allow_pickle=False)
        index = read_csv(target / "domain_jaccard_index.csv", WINDOW_INDEX_FIELDS)
        sets = [pfam_membership(groups[r[ACCESSION]], int(r["start_1based"]), int(r["end_1based"]))[0] for r in mapped]
        source_keys = {(h[ACCESSION], h["annotation_source"], h["domain_accession"], h["occurrence"], h["start"], h["end"])
                       for h in annotations}
        checks[kind + "_selected_boundaries_are_actual_annotation_occurrences"] = all(
            (r[ACCESSION], r["annotation_source"], r["domain_accession"], r["occurrence"], r["start_1based"], r["end_1based"]) in source_keys
            for r in mapped)
        checks[kind + "_native_pfam_sets_match_window_membership"] = [r["pfam_accessions"] for r in mapped] == [";".join(sorted(s)) for s in sets]
        checks[kind + "_matrix_invariants"] = (matrix.shape == (len(mapped), len(mapped)) and matrix.dtype == np.float64
            and bool(np.isfinite(matrix).all()) and bool(((matrix >= 0) & (matrix <= 1)).all())
            and np.array_equal(matrix, matrix.T) and np.array_equal(np.diag(matrix), np.ones(len(mapped))))
        checks[kind + "_matrix_independent_incidence_calculation"] = bool(np.array_equal(matrix, independent_matrix(sets)))
        checks[kind + "_index_unique_and_ordered"] = ([r[ACCESSION] for r in index] == [r[ACCESSION] for r in mapped]
            and len(index) == len({r[ACCESSION] for r in index}) and all(r[ACCESSION] for r in index)
            and [r["matrix_index"] for r in index] == [str(i) for i in range(len(mapped))])
        checks[kind + "_index_metadata_and_pfam_counts"] = index == [
            {**{k: r.get(k, "") for k in WINDOW_INDEX_FIELDS}, "matrix_index": str(i)} for i, r in enumerate(mapped)]
        sets_audit = read_csv(target / "pfam_domain_sets.csv", SET_FIELDS)
        checks[kind + "_set_audit_matches_index_and_hits"] = sets_audit == [
            {**{k: r.get(k, "") for k in SET_FIELDS}, "matrix_index": str(i)} for i, r in enumerate(mapped)]
    report = {"all_checks_passed": bool(all(checks.values())), "checks": {k: bool(v) for k, v in checks.items()}}
    write_json(out / "validation_report.json", report)
    if not report["all_checks_passed"]:
        raise ValueError(f"Window validation failed: {[k for k, v in checks.items() if not v]}")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", type=Path, default=HERE / "data/e3_cohort.csv")
    parser.add_argument("--annotation-dir", type=Path, default=HERE / "results/full")
    parser.add_argument("--mentor", type=Path, default=MENTOR)
    parser.add_argument("--roster", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--policy", type=Path, default=POLICY)
    parser.add_argument("--labels", type=Path, default=LABELS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    cohort, annotations, sequences, audit, labeled, paths, source_coverage = prepare(
        args.cohort, args.annotation_dir, args.mentor, args.roster, args.policy, args.labels)
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / "window_audit.csv", AUDIT_FIELDS, audit)
    coverage, rows = coverage_report(audit, cohort, labeled)
    write_json(args.out / "coverage_summary.json", coverage)
    write_csv(args.out / "coverage_summary.csv", COVERAGE_FIELDS, rows)
    export_matrices(args.out, audit)
    validation = validate_outputs(args.out, audit, cohort, annotations, sequences)
    compatibility = check_evaluator(args.out, cohort, labeled)
    write_json(args.out / "evaluator_compatibility.json", compatibility)
    outputs = sorted(p for p in args.out.rglob("*") if p.is_file() and p.name != "provenance.json" and p.suffix != ".md")
    write_json(args.out / "provenance.json", {
        "policy_version": json.loads(args.policy.read_text())["version"],
        "inputs": {key: {"path": str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p), "sha256": digest(p)}
                   for key, p in paths.items()},
        "outputs": {str(p.relative_to(args.out)): digest(p) for p in outputs},
        "interpro_release": source_coverage["interpro_release"], "pfam_release": source_coverage["pfam_release"],
        "pfam_entry_types": ["domain"], "coordinate_system": "1-based inclusive",
        "empty_set_policy": {"self": 1.0, "distinct_both_empty": 0.0, "one_empty": 0.0},
        "missing_window_policy": "Unresolved audit slot; omit from its matrix and index, never replace with an empty set",
        "network_requests": 0, "numpy_version": np.__version__,
        "validation_passed": validation["all_checks_passed"],
        "evaluator_format_passed": compatibility["all_format_checks_passed"]})
    if not compatibility["all_format_checks_passed"]:
        raise ValueError("Shared evaluator format/alignment checks failed")
    print(json.dumps(coverage, indent=2))


if __name__ == "__main__":
    main()
