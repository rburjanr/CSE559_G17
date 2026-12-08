# Whole-protein InterPro/Pfam annotation and Pfam-set Jaccard

This directory implements accession-wise annotation and whole-protein Pfam-set
Jaccard similarity. A conservative, partial catalytic/recognition window extension
is documented in [the window README](results/windows/README.md). Existing
alignment, evaluation, and data-prep files are not changed. Annotation uses Python
3.11+ and its standard library. Matrix construction also uses NumPy, an existing
project dependency; no new dependency or requirements file is needed.

## Input and cohort

Input: `alignment/data/E3_substrate_pairs_and_e3_roster.xlsx`, sheet `E3 roster`.
Run commands from the repository root:

```bash
python3 -m domains.build_cohort
python3 -B -m unittest discover -s domains/tests -v
```

The builder reads stored XLSX values without modifying the workbook. It preserves
worksheet order, removes missing sequences, and retains the first row for each
nonempty UniProt accession. Duplicate accessions must have identical sequences.
Sequence lengths and alphabet are checked. The final size must be exactly 677.

Observed counts: 679 roster rows, 678 sequence-bearing rows, 677 unique
sequence-bearing accessions. `A0A2R8Y4M4` (`LOC122513141`, worksheet row 39) has no
sequence and is excluded. `C9J1S8` is retained as `TRIM49D1` (row 246);
`TRIM49D2` (row 247) is recorded as an alias, with the identical sequence checked.
Both genes therefore share one external annotation record.

Outputs:

- `data/e3_cohort.csv`: gene, accession, class, role, receptor family, sequence
  length, original worksheet row, gene aliases, and SHA-256 of the supplied sequence.
- `data/cohort_report.json`: counts, excluded/duplicate records, input path, sheet,
  and workbook SHA-256. Rebuilding unchanged input produces identical files.

## API and qualifying annotations

The pipeline uses the [EBI InterPro REST API](https://interpro-documentation.readthedocs.io/en/latest/api.html)
and [Pfam API documentation](https://pfam-docs.readthedocs.io/en/latest/api.html).
For each unique accession it retrieves:

1. `https://www.ebi.ac.uk/interpro/api/protein/uniprot/{accession}/`
2. `https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{accession}/?page_size=200`

The first response verifies accession identity, length, and exact sequence SHA-256
against the supplied roster. A sequence mismatch is **unresolved**; coordinates
are not transferred to a different sequence. This is an accession-based lookup of
existing annotations, not a new InterProScan run on the supplied sequence.

The entry response is paginated. All pages and all member-database entry types
are cached, but the normalized table defaults to **Pfam and InterPro entries with
`metadata.type == "domain"`**. Families, repeats, homologous superfamilies, and
other databases are excluded by default. Type is taken from the API, not inferred
from a name containing the word "domain". For example, the pilot's Pfam `PF25563`
is a repeat and is excluded, while its integrated InterPro entry is type domain.
This explicit initial filter can be changed without refetching cached entries:

```bash
python3 -m domains.annotate --accessions Q9UKV5 C9J1S8 --offline \
  --entry-types domain family repeat --out domains/results/pilot_expanded
```

Pfam rows use stable `PFxxxxx` identifiers directly. Their `metadata.integrated`
field supplies the InterPro mapping when available; InterPro names are looked up
in the same complete entry response. Unintegrated Pfam hits are retained with
empty InterPro fields. InterPro rows use `IPRxxxxxx` identifiers. The two sources
remain distinct. Whole-protein Jaccard uses only native Pfam hit IDs, as defined
below; InterPro identifiers and general signature memberships do not enter sets.

## Normalized fields and coordinates

`annotations.csv` contains one row per **source entry / protein location**:

| Fields | Meaning |
| --- | --- |
| `UniProt accession`, `Gene symbol` | Cohort identity; first retained gene |
| `annotation_source` | `pfam` or `interpro` |
| `domain_accession`, `domain_name`, `entry_type` | Native source identifier, API name, and type |
| `start`, `end` | Minimum start and maximum end of this occurrence, in the API's 1-based inclusive protein coordinates |
| `fragments` | JSON preserving every original fragment, including `dc-status`; use this for future discontinuous-domain window work |
| `occurrence` | Location number within this source entry, starting at 1 |
| `pfam_accession`, `pfam_name` | Actual Pfam hit identity; empty on InterPro-only rows |
| `interpro_accession`, `interpro_name` | Integrated InterPro mapping, or native identity for InterPro rows |
| `interpro_member_pfam` | JSON of the InterPro entry's general Pfam membership; **not** evidence those signatures all match this protein |
| `model`, `score`, `representative` | Original location attributes when present; score is not given a new interpretation |
| `protein_length`, `sequence_match` | Verified protein length and exact roster-sequence agreement |
| `retrieved_at` | Latest UTC retrieval timestamp among this protein's cached responses, not the export time |
| `interpro_version`, `interpro_minor_version` | Actual response version headers |

The inspected list response has top-level `count`, `next`, `previous`, `results`.
Each result has `metadata` and `proteins`. Entry metadata contains `accession`,
`name`, `source_database`, `type`, `integrated`, `member_databases`, `go_terms`.
Protein matches contain `accession`, `protein_length`, `source_database`,
`organism`, `in_alphafold`, `entry_protein_locations`. Locations contain
`fragments`, `representative`, `model`, `score`; fragments contain `start`, `end`,
`dc-status`. Raw snapshots retain additional fields unchanged.

Multiple locations remain separate rows, including the five locations for
`C9J1S8` / `IPR003879` in the pilot. Discontinuous fragments stay within a single
occurrence. InterPro and Pfam boundaries can differ and are not merged.

## Pilot, full run, and offline replay

The initial pilot queried **Q9UKV5 and C9J1S8**: one protein metadata
request and one entry-list request per accession, four successful requests total.
Both API sequences exactly match the roster. Both lists fit on one page.

Raw responses were retrieved on **2026-12-05 UTC** (2026-12-04 in America/Phoenix),
between `05:15:41` and `05:16:22` UTC. All four responses reported
**InterPro-Version 111.0**, **InterPro-Version-Minor 0**. These responses do not
report a separate Pfam release; it is recorded as unknown rather than inferred.
Exact retrieval timestamps, HTTP Date/version headers, URLs, and raw JSON are
stored in `cache/{accession}/`. This directory is the evidence for the release
and date statements above.

Replay the two-accession pilot with no network access:

```bash
python3 -m domains.annotate --accessions Q9UKV5 C9J1S8 --offline \
  --out domains/results/pilot
```

The default domain filter produces 19 occurrences: 7 for Q9UKV5 and 12 for C9J1S8,
comprising 6 Pfam rows and 13 InterPro rows. Both proteins have qualifying domains.
The other 675 proteins are explicitly `not_requested`, not failures or no-domain
proteins. `results/pilot/` contains only pilot annotations and their coverage.

The full annotation run is complete in `results/full/`: all **677 accessions**
were successfully queried, with 634 having qualifying InterPro/Pfam domain hits
and 43 having no qualifying hits. There are 4,009 occurrences (1,447 Pfam and
2,562 InterPro), no unresolved/failed accessions, no sequence mismatches, no
invalid coordinates, and no duplicate rows. The release is **InterPro 111.0,
minor 0**. These annotation-coverage counts include both sources and differ from
the Pfam-only coverage used for Jaccard below.

The first pass and its three HTTP 408 failures were preserved in
`results/full/first_pass/`. Only `Q99728`, `P22681`, and `Q9ULV8` were retried, each
successfully with one annotation request and cached protein metadata. That stage
is preserved in `results/full/retry_failed_1/`; successful records were retained
when assembling the final files. See `results/full/validation_report.json` and
`results/full/resume_metadata.json` for checks and timing. All 1,354 raw responses
are retained in the original cache.

The original full-run command was:

```bash
python3 -m domains.annotate --all --out domains/results/full
```

`--all` is mandatory for a full cohort run; omitting both `--all` and
`--accessions` is an error. Accessions passed repeatedly are deduplicated and
processed in roster order. The full run reuses the pilot cache, queries each
remaining accession once per endpoint, and follows pagination when necessary.
It does not mean exactly 677 HTTP requests: normally there are two requests per
uncached protein, plus additional pages or retries.

To reproduce annotations entirely from cache without replacing the completed
run's provenance files:

```bash
python3 -m domains.annotate --all --offline --out domains/results/full_replay
```

## Cache, failures, and coverage

Successful raw responses are written atomically after every request. Rerunning
the same command reuses cached pages, including successful queries with no hits.
If a later page fails, earlier cached pages remain reusable, but partial hits are
not exported as complete annotations. `--offline` never makes requests.
`--refresh` refetches selected data; it cannot be combined with `--offline`.
Malformed caches fail explicitly and can be replaced using `--refresh`.

`cache/release.json` pins the InterPro major/minor release from the first valid
response. Cached or live responses from a different release are rejected. If EBI
advances releases before the full run, use a fresh `--cache-dir` and output
directory to obtain a consistent new snapshot; do not mix releases. The live API
does not provide a historical-release guarantee. Keep the cache to reproduce an
existing snapshot. A release mismatch stops the run immediately and leaves
remaining selected accessions `pending`, avoiding further incompatible requests.

Requests are serial, with at least 1 second between request starts by default.
Each has a 30-second timeout and up to 3 retries for network failures and transient
HTTP errors, with exponential backoff and `Retry-After` support. Configure using
`--delay`, `--timeout`, and `--retries`. TLS verification stays enabled. If Python
has no default CA file, the installed `/etc/ssl/cert.pem` is used when available;
`--ca-file /path/to/trusted-bundle.pem` is also supported.

Each run exports `annotations.csv`, `annotation_status.csv`, and
`coverage_summary.json` / `coverage_summary.csv` into its output directory.
Coverage reports total/selected proteins, successful complete queries, proteins
with domains, successful queries without qualifying domains, failed/unresolved
proteins, and separately unrequested, pending, or uncached proteins.

- `success_with_domains`: verified sequence, complete response, qualifying hits.
- `success_no_domains`: verified sequence and complete successful query, but no
  qualifying hits. HTTP 204 is accepted only after the protein was verified.
- `failed`: transport/retry exhaustion, invalid JSON/schema, invalid coordinates,
  incomplete pagination, or release mismatch. No zero-domain inference is made.
- `unresolved`: unknown/obsolete accession, missing protein metadata, changed
  accession, or sequence mismatch. No coordinate transfer or zero-domain inference.
- `not_cached`: an explicitly requested offline lookup lacks required cache data.
- `not_requested` / `pending`: outside the requested selection / not yet processed.

Failures have empty occurrence counts, rather than zero. Failures are retried on
the next invocation because they are not stored as successful empty responses.
The process exits 1 if selected proteins failed, are unresolved, or lack required
offline cache data. Ctrl-C exports current progress and exits 130; completed raw
requests remain cached. The summary's current-run network/cache counters describe
that invocation; raw response timestamps remain unchanged during offline replay.

Annotation can proceed independently of substrate labels. Later comparative
evaluation will use `data_prep/evaluation_ready_pairs_2994.csv` and the shared
evaluator's accession intersection. No data-prep rerun is required for this stage.

## Whole-protein Pfam-set Jaccard

Input files are `data/e3_cohort.csv` and the completed normalized
`results/full/annotations.csv`, `annotation_status.csv`, and `coverage_summary.json`.
The builder requires exactly 677 unique, nonempty accessions, all successfully
annotated. A failed annotation cannot be interpreted as an empty domain set.
Original cohort order is preserved on both matrix axes and in every audit/index
row, including the first retained `C9J1S8` record.

For each accession, `D_i` is the **set of unique Pfam accessions from actual
`annotation_source=pfam`, `entry_type=domain` rows**. `pfam_accession` and
`domain_accession` must agree and have the stable form `PFxxxxx`. Repeated
occurrences of the same ID at different coordinates contribute once. We use the
existing normalized domain filter; Pfam families/repeats present only in raw
cache are not added. InterPro IDs, mapped InterPro entries, and an InterPro
entry's general Pfam membership never supply extra Pfam hits. All normalized
InterPro annotations remain unchanged for later window work.

For distinct proteins, the formula is:

```text
J(i,j) = |D_i intersection D_j| / |D_i union D_j|
```

The empty-set policy is explicit:

- Every diagonal element is exactly **1.0**, including an empty-set protein's self-similarity.
- Distinct proteins with two empty sets have similarity **0.0**.
- If exactly one set is empty, similarity is **0.0**.
- Other off-diagonal values use the formula above.

Reproduce the matrix and all of its validation/statistics files from the
repository root; this command makes no network requests:

```bash
python3 -m domains.jaccard
```

Optional arguments are `--cohort`, `--annotation-dir`, and `--out`. The defaults
use the completed files above and write into `domains/results/whole_protein/`:

| File | Contents |
| --- | --- |
| `domain_jaccard.npy` | Symmetric, finite `float64` matrix with shape `(677, 677)`, scores in `[0,1]`, diagonal exactly 1 |
| `domain_jaccard_index.csv` | Exactly 677 rows; `UniProt accession`, `Gene symbol`, `E3-ome class`, `E3-ome role`, `Receptor family`, `Sequence length (aa)`, zero-based `matrix_index`, `pfam_count` |
| `pfam_domain_sets.csv` | One row per accession in cohort order; gene/class, matrix position, count, and sorted semicolon-delimited `pfam_accessions`; an empty field with count 0 explicitly represents an empty set |
| `summary.json` | Coverage, off-diagonal statistics, top pairs, source release/filter, NumPy version, input hashes, and matrix hash |
| `top_10_pairs.csv` | Distinct protein pairs with both genes/accessions, Jaccard, and shared Pfam IDs |
| `validation_report.json` | Matrix/index/set/provenance assertions, including the explicit list of 75 empty-Pfam accessions |
| `evaluator_compatibility.json` | Separate loader/alignment smoke-test result, produced by the command below |

The saved matrix is reloaded with `allow_pickle=False`. Validation checks every
requested numeric invariant, exact index/cohort order, metadata/count agreement,
and Pfam support against normalized native-source rows. Every saved score is
also independently recomputed using a binary protein-by-Pfam incidence matrix;
this verifies the values and the row/column interpretation together. Input and
matrix SHA-256 hashes are recorded. Repeating the same command with unchanged
inputs produces identical artifacts.

### Coverage and descriptive results

- Cohort: **677** proteins, **602 with Pfam domains**, **75 with zero Pfam domains**.
- Vocabulary: **384 unique Pfam IDs**. The 1,447 Pfam occurrences become **1,349
  protein/Pfam set memberships** after repeated occurrences are collapsed.
- Nonzero off-diagonal matrix entries: **25,284**, corresponding to **12,642
  unordered distinct protein pairs**.
- Across all **228,826 unordered distinct pairs**, including zeros: mean
  **0.02732627384153**, median **0**, maximum **1**. The full off-diagonal matrix
  has 457,652 cells because each unordered pair appears twice.

Top-pair ties are broken by original cohort row `i`, then row `j`, with `i < j`.
The ten reported highest-scoring pairs all score 1 and share `PF13639`; their
complete genes/accessions are in `top_10_pairs.csv`. A score of 1 means equality
of the observed Pfam sets, without an inference about substrate sharing.

### Evaluator compatibility and tests

```bash
python3 -B -m domains.check_evaluator
python3 -B -m unittest discover -s domains/tests -v
```

The smoke test executes the **actual `read_csv`, `load_matrix`, and `ACCESSION`
definitions extracted from `evaluation/evaluate.py`**, then follows the shared
evaluator's accession-intersection and roster-order rules. It confirms that the
new matrix/index load successfully, cover all 677 unique alignment accessions,
and align all **374 labeled E3s** into matching `(374,374)` matrix views with
finite off-diagonal scores. No retrieval metrics, permutations, bootstraps, or
scientific evaluation outputs are generated.

Matplotlib is unavailable in the current environment, so this is explicitly a
loader/alignment smoke test, not a full evaluator-module import or CLI run. It
uses Python's AST to compile those unchanged loader definitions without importing
unused plotting dependencies. It does not install dependencies or modify the
evaluator. Its result and evaluator source hash are saved in the compatibility
report.

The original **41 cohort/annotation/whole-protein tests** pass. Jaccard tests cover identical, partially overlapping,
disjoint, one-empty and two-empty sets; self-similarity and symmetry; repeated
hits; unintegrated Pfam hits; exclusion of general InterPro/Pfam memberships;
invalid identifiers/filter drift; and saved output/loading. Tests also verify
that changing a valid-looking score or shuffling the index is detected.

## Evidence-supported domain windows

Run `python3 -B -m domains.windows` from the repository root. This offline builder
uses the completed normalized annotations, the mentor curation workbook, and
the sequence-verified 677-accession cohort. It does not change the completed
whole-protein results or any other representation's code/data.

The [versioned policy](data/window_policy.json) deliberately leaves unsupported
regions unresolved. The outputs in [results/windows/](results/windows/README.md)
include a 1,354-row audit table, coverage by class and label availability, two
region-specific Pfam Jaccard matrix/index pairs, input/output hashes, and
validation/evaluator-loader reports. Current coverage is 304 catalytic windows
(212 labeled) and two recognition windows (both labeled), with no proteins
having both. The matrices satisfy the evaluator's input format, but there is
currently no common labeled cohort for catalytic-versus-recognition evaluation.

The final review corrected MAEA's class routing to its existing mentor-supported
IPR044063 rule (314–381), retained NFX1 at 358–409 with an explicit overlapping
PHD-annotation flag, and left RNF212B unresolved with its available 5–43 RING
annotations recorded as review evidence. Biological policy 1.0 and the two
recognition windows are unchanged.

See the window README for definitions, boundary/source precedence, exact
missingness reasons, the strict Pfam-containment rule, and handoff instructions
for ESM embedding and evaluation. Run the full domains suite with
`python3 -B -m unittest discover -s domains/tests -v`.
