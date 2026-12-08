# Evidence-supported catalytic and recognition windows

Policy version **1.0**. These are conservative, partial windows for the frozen
677-accession cohort. Unsupported proteins retain unresolved audit slots.
The whole-protein annotation/Jaccard outputs are unchanged.

## Reproduce and validate

Run from the repository root with the project's existing Python/NumPy dependencies:

```bash
python3 -B -m domains.windows
python3 -B -m unittest discover -s domains/tests -v
```

The builder makes no network requests and requires no local raw API cache. It
reads the committed cohort, roster sequences, normalized annotations, successful
annotation statuses/coverage, mentor workbook, evaluation labels, and
[versioned policy](../../data/window_policy.json). It checks the cohort against
the roster and requires exact sequence agreement before using coordinates.
Evaluation labels affect coverage reporting only, never window selection.

Outputs are deterministic for unchanged inputs and dependencies. The builder
reloads its exports, validates them, and checks the evaluator's actual CSV/matrix
loader definitions without importing plotting dependencies. Input and output
SHA-256 hashes, helper-code hashes, annotation release and NumPy version are in
[provenance.json](provenance.json).

## Biological definitions and evidence

The mentor curation workbook is
`alignment/data/E3ome_candidate_gene_curation.xlsx`. Gene symbols and the cohort's
verified identical-sequence aliases provide the join to accessions. The table
below describes implemented rules; it is not a general E3 domain classifier.

| Rule | Required mentor evidence | Coordinate evidence | Mapped |
|---|---|---|---:|
| RING | `RING!G` Category 1 and an explicit InterPro ID in column N | Actual normalized InterPro domain with that ID, or a native Pfam domain hit reporting integration to that ID | 262 |
| Other degenerate RING | `Degenerate RING (others)!G` Category 1 and explicit ID in J | Same exact-identity rule | 6 |
| U-box | `Degenerate RING (U-box)!G` Category 1 and explicit ID in J | Same exact-identity rule | 6 |
| HECT | `HECT!G` Category 1 and L = Yes, whose header identifies catalytic-domain marker `IPR035983` | Actual normalized `PF00632` HECT ubiquitin-transferase domain and/or `IPR000569` HECT domain | 27 |
| Atypical A20 | `Atypical!F` Category 1 and J = A20-type zinc finger | Actual `IPR002653` domain or native Pfam domain integrated to it | 1 |
| Atypical UBC | `Atypical!F` Category 1 and J = UBC domain | Actual `IPR000608` catalytic-core domain or native Pfam domain integrated to it | 2 |
| UBR1/UBR2 recognition | `RING!G` Category 1 and column R explicitly naming both N-recognin and UBR-box | Actual `PF02207` and/or `IPR003126` domain | 2 |

The HECT rule is an explicit, documented identity crosswalk: the mentor's
`IPR035983` marker is a homologous-superfamily entry excluded from our normalized
domain-only table. The selected coordinates are those of an observed normalized
HECT domain, without borrowing the excluded superfamily's span. G2E3, whose
mentor classification combines RING and HECT, remains unresolved.

The atypical worksheet describes domains as **proposed or shown**. Mapping such
a domain records a supported identity and observed boundary; it does not upgrade
the evidence to experimentally proven catalytic activity. RABGEF1 supplies the
single mapped A20 window. TNFAIP3 has multiple A20 occurrences and remains
unresolved. UBE2O and BIRC6 supply the two UBC windows.

Recognition is limited to UBR1 and UBR2. Mentor cells `RING!R281` and `RING!R282`
name N-recognin/UBR-box features. The functional interpretation is additionally
supported by the human UBR1/UBR2 UBR-box structures in
[Structural basis of substrate recognition and specificity in the N-end rule pathway
(PMID 20835242)](https://pubmed.ncbi.nlm.nih.gov/20835242/), inspected on
2026-12-08. That source supports domain function only. Both exported windows use
the frozen actual Pfam boundaries **99–166, 1-based inclusive**. No literature
residue ranges were transferred to the cohort. The rule is not generalized to
UBR5, other UBR proteins, or the separate N-domain.

## Boundary selection and unresolved evidence

Every selected window is exactly one observed **continuous** domain occurrence:

1. Collect actual normalized hits matching the rule's explicit identities.
   Native Pfam integration is usable only on an actual hit row; an InterPro
   entry's general member-signature list never supplies a match.
2. Require one overlapping group of candidate occurrences. Multiple disjoint
   groups remain unresolved. Discontinuous fragments also remain unresolved.
3. Prefer a unique native Pfam boundary. If preferred Pfam hits give different
   boundaries, leave the choice unresolved. Otherwise, when only InterPro hits
   qualify, use the first explicitly listed mentor identity with a unique
   boundary. Tied IDs with identical boundaries use stable ID order.
4. Preserve that selected source boundary exactly. Do not pad, trim, merge
   alternative spans, concatenate segments, or use an unannotated complement.

Consistent mentor records for TRIM49D1/TRIM49D2 support one C9J1S8 window and both
cell references are retained. Disagreeing alias evidence would remain unresolved.

Mentor RING/PHD overlapping-region records and explicit RING/U-box conflicts
veto automatic catalytic mapping for PHRF1, TRIM28, TRIM33, UHRF2, TRIM21 and
RBBP6. The current policy conservatively leaves each entire catalytic slot
unresolved rather than choosing among conflicting occurrences.

There is no general recognition assignment from F-box/LRR/WD40/Kelch/SOCS/BTB
architecture, receptor status, or non-catalytic sequence. Receptor association
domains are not relabeled as catalytic domains. RBR family marker `IPR031127`
is not automatically replaced by TRIAD supradomain `IPR044066` or a RING-only
surrogate. Historical PHD, predicted BC-box and other manual ranges are not
transferred without sequence/isoform verification. Families, repeats and
superfamilies excluded from the completed normalized table are not added.

### Final review corrections

Biological policy **1.0 is unchanged**. The final review makes only these
accession-specific routing and evidence-documentation corrections:

- **MAEA (Q7L5Y9):** map the catalytic window to the actual continuous
  `IPR044063` Gid-type RING domain at **314–381**. Positive mentor evidence is
  `Degenerate RING (others)!G10/J10`; the same identity is also recorded in
  `Degenerate RING (U-box)!K9`. The previous miss was caused by routing solely
  from the roster's U-box label to that sheet's blank J9 marker. The correction
  uses the existing `degenerate_ring` definition for MAEA only, preserves its
  original roster class, and does not introduce a general class fallback.
- **NFX1 (Q12986):** retain the mentor-supported `IPR001841` catalytic window at
  **358–409**. Set `annotation_ambiguity=True` and preserve the overlapping
  `IPR019787` PHD-domain annotation at **355–411** as review evidence. The flag
  records an unresolved annotation-identity overlap without changing the
  selected RING window or assigning a new recognition window.
- **RNF212B (A8MTL3):** retain the unresolved catalytic slot. Actual RING-domain
  annotations `IPR001841` and `PF14634` exist at **5–43**, but mentor `RING!N267`
  supplies the conserved-site ID `IPR017907`. Linking that site to the full
  domain requires an additional crosswalk outside the current policy. Available
  annotations are recorded as review evidence, not promoted to window candidates
  or a Pfam set.

No other window assignments or boundaries change in this review. Recognition
remains restricted to the same UBR1 and UBR2 windows.

## Audit schema and provenance

[window_audit.csv](window_audit.csv) has **1,354 rows**, in cohort order with
catalytic then recognition for every accession. The unique key is
`UniProt accession` + `window_type`.

| Fields | Interpretation |
|---|---|
| `cohort_index`, identity/class/role/family/alias fields | Original cohort identity; zero-based cohort position |
| `Sequence length (aa)`, `Sequence SHA256` | Full coordinate-bearing protein sequence identity |
| `labeled_evaluation` | Membership in the conservative evaluation-ready pair table |
| `window_type`, `window_status`, `reason_code`, `status_reason` | Region role, mapping outcome and explanation |
| `definition_id`, `definition_version` | Exact versioned policy rule |
| `annotation_source`, `domain_accession`, `domain_name`, `entry_type`, `occurrence` | Selected native annotation occurrence |
| `start_1based`, `end_1based`, `coordinate_system` | 1-based inclusive observed coordinates |
| `window_length_aa`, `protein_fraction` | Extracted length and length/full protein length; distinct from cohort coverage |
| `window_sequence`, `window_sequence_sha256` | Exact `protein[start-1:end]` extraction and hash |
| `evidence_refs_json` | Mentor sheet/cell coordinates, original headers/values, conflicts, and functional-source reference where applicable |
| `annotation_keys_json` | Complete candidate normalized-hit records, original CSV row numbers, timestamps, identities and fragments |
| `evidence_fragments_json` | Selected occurrence's original fragment geometry |
| `pfam_count`, `pfam_accessions`, `pfam_hit_keys_json` | Native-domain set and supporting actual occurrences |
| `partial_pfam_hit_count`, `partial_pfam_hit_keys_json` | Overlapping Pfam occurrences excluded by full containment |
| `interpro_version`, `interpro_minor_version` | Selected annotation release, currently 111.0 / 0 |
| `annotation_ambiguity` | Explicit mapped-window annotation-ambiguity flag; true only for the retained NFX1 catalytic window |
| `review_notes`, `review_annotation_keys_json` | Explanation of the three reviewed cases and complete supporting native annotation records for the NFX1 overlap / RNF212B unavailable ID link |

An unresolved slot has **blank coordinates, sequence, length, fraction and Pfam
count**. A mapped region with no qualifying Pfam domains has a real count of
zero. These two situations are deliberately different.

## Coverage

Coverage denominators retain all 677 unique sequence-bearing accessions and all
374 labeled evaluation accessions. The data-prep dataset's additional
sequence-missing `A0A2R8Y4M4` is outside this cohort.

| Region | Mapped | Unresolved | Mapped labeled | Unresolved labeled | Matrix shape |
|---|---:|---:|---:|---:|---|
| Catalytic | **304** | **373** | **212** | **162** | **304 × 304** |
| Recognition | **2** | **675** | **2** | **372** | **2 × 2** |
| Both windows | **0** | | **0** | | |

There are 306 proteins with at least one mapped window and 371 with neither.
Of the 304 catalytic windows, **242 have qualifying Pfam domains** and **62 have
zero** under the frozen domain-only filter and strict containment rule. Both
recognition windows have the observed Pfam set `{PF02207}`.
MAEA adds one unlabeled catalytic window with an observed empty Pfam-domain set,
so labeled coverage remains 212. One mapped catalytic window (NFX1) carries the
explicit annotation-ambiguity flag.

Every nonempty Pfam set in this export contains one ID. Consequently the saved
off-diagonal Jaccard scores are binary 0/1: they compare the observed domain
identity, without measuring sequence differences within that domain. There are
37 catalytic windows with a partially overlapping Pfam occurrence excluded by
the containment rule; those exclusions are visible in the audit.

| Unresolved catalytic reason | Count |
|---|---:|
| Receptor class supplies no catalytic-region definition | 292 |
| Required mentor coordinate/domain marker missing | 29 |
| RBR window scope not specified | 14 |
| Multiple disjoint candidate occurrences | 13 |
| Unsupported/unspecified atypical region | 10 |
| Mentor RING/PHD or RING/U-box conflict | 6 |
| Mixed catalytic mechanisms | 4 |
| No gene record in the required class sheet | 4 |
| No matching qualifying normalized hit | 1 |
| **Total** | **373** |

All **675** unresolved recognition slots lack a supported rule in this policy.
Missing normalized hits are not proof of biological domain absence. In
particular, entries can be excluded by the domain-only filter or differ from
historical mentor identities.

[coverage_summary.csv](coverage_summary.csv) reports each raw mentor class and
overall coverage for both window types. [coverage_summary.json](coverage_summary.json)
adds status/reason counts, labeled reason counts, both-window accessions,
Pfam availability, excluded partial-hit counts and mapped annotation-ambiguity
counts/accessions. The CSV also reports the ambiguity count for each class.

## Pfam Jaccard and handoff

Each region directory contains:

- `domain_jaccard.npy`: symmetric finite float64 matrix, values in [0,1].
- `domain_jaccard_index.csv`: unique `UniProt accession`, cohort metadata,
  zero-based subset `matrix_index`, Pfam count and window metadata.
- `pfam_domain_sets.csv`: sorted unique actual Pfam domain IDs in matrix order.

For a mapped window, every fragment of an actual normalized native-Pfam
`entry_type=domain` occurrence must be fully contained in the window. Partial
overlaps are retained as exclusion evidence, not clipped or counted. Repeated
occurrences contribute one set member. This is a deliberately strict boundary
policy; alternative overlap thresholds would define a different analysis.

The matrix formula is `|D_i intersection D_j| / |D_i union D_j|`. The established
whole-protein empty-set convention is retained: diagonal 1, distinct empty/empty
or empty/nonempty pairs 0. Unresolved windows are omitted from their matrix and
index rather than being encoded as empty sets.

For Huatao, filter the audit to `window_status=mapped` separately by
`window_type`, use `window_sequence`, and preserve accession identity. The
existing ESM embedding script needs an input adapter; its model-processing
chunks are separate from biological windows. Cropped-sequence encoding and
full-protein-context residue pooling remain different methods and must be named
explicitly before comparison.

For Zhen, the existing evaluator accepts both matrix/index pairs without a new
file format. Its default whole-protein Smith–Waterman reference remains in use,
and additional matrices intersect by labeled accession. Include whole-protein
Jaccard for a representation-matched baseline when evaluating catalytic Jaccard
alone; send output to a new directory under `domains/`.

**Format compatibility passes, but paired region evaluation is not ready.**
There are no accessions with both windows. UBR1/UBR2 recognition mapping does not
manufacture their missing catalytic markers (`RING!N281:N282` are blank).
Recognition alone has only two labeled proteins, below the evaluator's minimum
of six. A paired catalytic/recognition invocation would therefore be rejected.
The two-protein recognition matrix has no meaningful retrieval benchmark cohort.

[evaluator_compatibility.json](evaluator_compatibility.json) reports successful
actual-loader checks separately from this scientific-readiness failure. It is a
loader/alignment smoke test, not a full evaluator CLI run. No retrieval metrics,
plotting, permutations or bootstraps were generated.

## Validation

[validation_report.json](validation_report.json) checks source-derived audit
content, one slot per accession/type, null unresolved coordinates, sequence/hash
agreement, actual selected occurrence boundaries, native Pfam containment,
coverage reconciliation, unique ordered indexes, matrix invariants, and every
matrix cell against an independent incidence-matrix Jaccard calculation.
Review annotations must match actual native source records, and an ambiguity
flag must have overlapping annotation evidence on a mapped window.

Window tests exercise false-positive prevention, conflicting/negative mentor
evidence, aliases, unsupported classes, narrow recognition scope, discontinuous
and repeated domains, full containment, filter drift, invalid/unverified
coordinates, deterministic replay and deliberately corrupted audit, matrix,
index and coverage files. The original domains tests remain part of the suite.
Regression cases enforce the narrow MAEA routing correction, the retained NFX1
boundary and ambiguity flag, and RNF212B's unresolved status despite available
domain coordinates.

Expanding recognition coverage or creating a common region-comparison cohort
requires additional explicit biological definitions and evidence. It must not
be accomplished by filling unresolved slots with arbitrary boundaries.
