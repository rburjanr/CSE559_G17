# Project 2: E3 Ubiquitin-Ligase Substrate Recognition: What Do Different Representations Capture?
## CSE 559 - G17

Our main question is which E3 representation (sequence alignment, ESM-2 or ESM C embeddings, or whole-protein domain Jaccard) places E3s that share substrates closest together, and whether this reflects substrate recognition or just E3 class and family. For each human E3 with a known substrate, we rank all other E3s by similarity and check how often the closest ones share a substrate, compared with shuffled and popularity baselines. We also ask whether comparing only the catalytic or recognition region of each protein changes the answer.

## Repository layout
| Folder | Contents | Details |
|---|---|---|
| `data_prep/` | E3-substrate pair table construction, cross-check against the mentor workbook, evaluation-ready pairs, E3 dataset | `data_prep/README.md` |
| `alignment/` | Smith-Waterman all-vs-all similarity (whole protein and catalytic windows), substrate-sharing evaluation, shuffled baselines, controls, settings sweep, figures | `alignment/README.md` |
| `esm2/` | ESM-2 (650M) and ESM C (600M) mean-pooled embeddings and cosine similarity matrices | `esm2/README.md` |
| `domains/` | Pfam domain annotation, whole-protein domain Jaccard, catalytic and recognition window analysis | `domains/README.md` |
| `evaluation/` | Shared representation evaluator, retrieval figure and result tables | `evaluation/README.md` |

## Status
| Component | Status |
|---|---|
| Deduplicated human E3-substrate pair table (3,163 pairs; 2,994 evaluation-ready, 374 E3s) | Done, cross-checked against the mentor workbook (all 3,110 mentor pairs recovered) |
| Sequence alignment (Smith-Waterman, BLOSUM62) similarity, controls and settings sweep | Done |
| ESM-2 and ESM C embedding similarity matrices | Done |
| Whole-protein Pfam domain Jaccard | Done |
| Domain windows | Catalytic windows for 304 E3s (212 with documented substrates); recognition windows for 2 E3s (UBR1, UBR2), so no recognition-window comparison is possible |
| Catalytic-window Smith-Waterman similarity | Done |
| Shared representation evaluator | Done; accepts any similarity matrix and restricts every method to the same E3s |

## Results from the shared evaluator

The whole-protein comparison uses **374 shared labeled E3 queries**. Precision is the fraction of the top-k neighbors that share at least one documented substrate; hit rate is the fraction of queries with at least one such neighbor. These are retrospective evaluations of documented interactions, not prospective validation.

| k | Alignment precision / hit | ESM-2 precision / hit | Domain Jaccard precision / hit | Popularity ranking precision / hit |
|---|---:|---:|---:|---:|
| 5 | 14.2% / 37.4% | 12.6% / 37.7% | 11.7% / 32.4% | 29.1% / 58.0% |
| 10 | 11.0% / 47.6% | 9.8% / 45.5% | 9.6% / 42.0% | 26.8% / 67.4% |
| 15 | 9.7% / 51.3% | 9.1% / 51.3% | 8.5% / 48.1% | 23.6% / 70.1% |

The table below compares exclusion of annotated Ensembl paralogs with alignment-score sensitivity cutoffs. Values are precision@5; all scenarios retain 374 eligible queries. Score cutoffs remove pairs at or above the given whole-protein Smith–Waterman similarity, and are not equivalent to curated paralog annotations.

| Candidate filter | Alignment | ESM-2 | Domain Jaccard | Popularity ranking |
|---|---:|---:|---:|---:|
| None | 14.2% | 12.6% | 11.7% | 29.1% |
| Exclude Ensembl paralogs | 6.7% | 7.1% | 5.9% | 28.9% |
| Alignment score < 0.5 | 12.8% | 11.3% | 10.6% | 29.1% |
| Alignment score < 0.3 | 11.7% | 10.4% | 9.6% | 29.0% |
| Alignment score < 0.2 | 9.9% | 8.4% | 7.5% | 28.9% |

The separate catalytic-region comparison intersects all four matrices and uses **212 shared labeled E3 queries**. The whole-protein columns are recalculated on this smaller cohort; they should not be compared directly with the 374-query values above.

| k | Whole-protein alignment precision / hit | Catalytic alignment precision / hit | Whole-protein Jaccard precision / hit | Catalytic Jaccard precision / hit |
|---|---:|---:|---:|---:|
| 5 | 17.5% / 39.6% | 18.2% / 41.5% | 15.7% / 39.2% | 7.9% / 25.9% |
| 10 | 13.0% / 49.1% | 14.2% / 50.9% | 11.7% / 46.7% | 8.7% / 42.9% |
| 15 | 11.1% / 55.2% | 12.0% / 57.5% | 10.5% / 53.3% | 9.2% / 53.8% |

Recognition windows are available for only two labeled E3s, with no overlap with the catalytic windows, so a joint recognition/catalytic retrieval comparison is not possible. Catalytic Jaccard scores are binary in this dataset and have many ties; see the [window documentation](domains/results/windows/README.md).

The [whole-protein results](evaluation/results_comparison/summary.csv) and [catalytic results](evaluation/results_catalytic/summary.csv) include all scenarios, query counts, controls and intervals. The [Ensembl paralog list](evaluation/data/ensembl_human_paralogs.csv) is mapped at gene level to project roster accessions and is incomplete wherever BioMart lacks a mapping; see the [evaluation guide](evaluation/README.md) for provenance and limitations.

## Reproduce the main comparison

Python 3.12 or newer is recommended (ESM C requires it). For the alignment and evaluation steps:

```
pip install numpy pandas matplotlib parasail
```

Reproduce the three-way whole-protein comparison:

```
python3 evaluation/evaluate.py \
  --matrix "ESM-2" esm2/results/esm2_650m_cosine.npy esm2/results/esm2_index.csv \
  --matrix "Domain Jaccard" domains/results/whole_protein/domain_jaccard.npy domains/results/whole_protein/domain_jaccard_index.csv \
  --paralogs evaluation/data/ensembl_human_paralogs.csv \
  --out evaluation/results_comparison
```

Smith-Waterman is included by default from `alignment/results/`. Use a new
`--out` folder so the committed results are not overwritten. See the
[evaluation guide](evaluation/README.md) for the matrix input format and the
optional curated paralog filter (`--paralogs`).

Reproduce the catalytic comparison on its shared cohort:

```
python3 evaluation/evaluate.py \
  --matrix "Catalytic alignment" alignment/results/windows/sw_catalytic_norm_sqrt.npy alignment/results/windows/sw_catalytic_index.csv \
  --matrix "Whole-protein Jaccard" domains/results/whole_protein/domain_jaccard.npy domains/results/whole_protein/domain_jaccard_index.csv \
  --matrix "Catalytic Jaccard" domains/results/windows/catalytic/domain_jaccard.npy domains/results/windows/catalytic/domain_jaccard_index.csv \
  --paralogs evaluation/data/ensembl_human_paralogs.csv \
  --out evaluation/results_catalytic
```

Other steps:
- Whole-protein alignment: `python alignment/src/evaluate_sw.py` (see `alignment/README.md`).
- Catalytic-window alignment: `python alignment/src/align_windows.py`
- Embeddings (about 2 hours on a CPU-only machine; ESM C downloads about 2.3 GB): see `esm2/README.md`.

## Team and contributions
| Member | Contribution |
|---|---|
| Rahul Burjanroppa | Repository and project description; sequence-alignment arm, settings sweep and catalytic-window alignment (`alignment/`) |
| Chin Kuo | Pfam domain annotation, whole-protein domain Jaccard and domain windows (`domains/`) |
| Huatao Wu | ESM-2 and ESM C embeddings and similarity matrices (`esm2/`) |
| Zichen Zhao | E3-substrate pair table construction and validation (`data_prep/`) |
| Zhen Liu | Shared representation evaluator, comparative baselines and multi-cutoff figure (`evaluation/`) |

## Data
Mentor-provided input files are expected in `alignment/data/` with their original filenames (see `alignment/README.md` for the list and which script uses each).