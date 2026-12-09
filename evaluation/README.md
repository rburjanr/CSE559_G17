# Shared E3 substrate-retrieval evaluation

Run from the repository root with NumPy and Matplotlib installed.

```bash
python3 evaluation/evaluate.py
```

The default run uses the existing normalized Smith–Waterman matrix and the
2,994 evaluation-ready pairs. To compare other representations, pass each
similarity matrix and its row/column index. The following paths are examples.

```bash
python3 evaluation/evaluate.py \
  --matrix ESM-2 esm2.npy esm2_index.csv \
  --matrix "Domain Jaccard" domains.npy domains_index.csv \
  --paralogs paralog_pairs.csv \
  --out evaluation/results_comparison
```

Each NumPy matrix must be square, with higher scores indicating greater
similarity. Its CSV index must have a unique `UniProt accession` per row, in the
order used on both axes. Off-diagonal scores must be finite on the shared
cohort. Omit absent accessions from the index and matrix. Ties use the
original roster order. The optional paralog CSV takes `accession_a` and
`accession_b` columns, with each pair excluded in both directions for all
representations and benchmarks in the annotated-paralog scenario.

For the region comparison, pass the recognition-window and catalytic-window
similarity matrices in one separate invocation and select a separate output
directory. The evaluator will compare both with whole-protein Smith–Waterman
on E3s covered by all three matrices. Include the matching whole-protein
matrix as an additional input if the window scores use another representation.

## Outputs

- `retrieval.png` plots precision and hit rate at k = 5, 10, and 15 for unconstrained retrieval. Dots
  and intervals show the popularity-controlled permutation mean and central
  95% of permutation results.
- `summary.csv` reports precision, hit rate, mean substrate-set Jaccard, and
  same-class retrieval rate. It includes the popularity ranking, three
  permutation nulls, and paired query-bootstrap differences against
  Smith–Waterman. Each resampling calculation uses 1,000 draws with seed 0.
- `coverage.csv` reports labeled accessions available for each representation
  and the intersection used for comparison.
- `per_query.csv` records metrics and retrieved accessions per query.
- `by_class.csv` reports mean observed metrics and query counts by class.

Each control uses a shared candidate mask. Queries with fewer than k
eligible candidates are omitted from that scenario's averages. The
alignment-score masks are sensitivity analyses. The annotated-paralog
control uses the supplied Ensembl-derived annotation file.

All metrics use documented substrate sets. The popularity ranking uses the
full documented substrate counts available for this retrospective comparison.

## Ensembl paralog data

`data/ensembl_human_paralogs.csv` contains 4,768 unique, unordered pairs of project E3 roster accessions; 1,986 pairs have both accessions in the 374 labeled E3 cohort. BioMart was queried on 2026-12-09 from the human `hsapiens_gene_ensembl` dataset, with Ensembl release 116 reported by the Ensembl data API. The source attributes were `ensembl_gene_id`, `hsapiens_paralog_ensembl_gene`, `uniprotswissprot`, and `uniprotsptrembl`. Each gene-level paralog relationship was expanded across its BioMart UniProt mappings, restricted to roster accessions, stripped of self-pairs, deduplicated and sorted. Missing cross-references can leave true paralogs unfiltered; multiple accessions mapped to a gene inherit its gene-level relationships, which need not establish a direct isoform-level relationship. The result is an Ensembl-annotated control, not a complete or manually verified list of all human paralogs.

Regenerate the list with `python3 evaluation/build_paralogs.py` (requires network access and curl). It uses the current BioMart dataset, so later releases or cross-reference updates may change the output. The original export is retained in the CSV for reproducibility of the reported runs.

The committed runs are in `results_comparison/` (374 shared labeled E3s) and `results_catalytic/` (212 shared labeled E3s). Each includes the paralog exclusion and alignment-score cutoff scenarios. The catalytic run compares whole-protein and catalytic-window alignment and Jaccard on the same 212 E3s. Recognition-window data has no overlap with catalytic-window data and only two labeled E3s, so it cannot support the requested joint retrieval comparison.
