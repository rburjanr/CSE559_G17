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

## Results from the committed evaluation (alignment)

All cutoffs use the same 374 E3s with documented substrates.

| Cutoff | Alignment precision | Alignment hit rate | Popularity-controlled shuffle precision | Popularity ranking precision |
|---|---:|---:|---:|---:|
| 5 | 14.2% | 37.4% | 6.7% | 29.1% |
| 10 | 11.0% | 47.6% | 6.2% | 26.8% |
| 15 | 9.7% | 51.3% | 6.0% | 23.6% |

Alignment exceeds the popularity-controlled shuffle at every cutoff. Ranking
by documented substrate count gives higher precision at every cutoff.
At k = 5, mean substrate-set Jaccard is 1.82% for alignment and 0.48% for
popularity ranking.

The committed [figure](evaluation/results/retrieval.png) and
[summary table](evaluation/results/summary.csv) show alignment only. The
comparison across representations is produced by the command below.

## Reproduce the main comparison

Python 3.12 or newer is recommended (ESM C requires it). For the alignment and evaluation steps:

```
pip install numpy pandas matplotlib parasail
```

Compare all four similarity matrices on the same E3s (about 12 seconds):

```
python3 evaluation/evaluate.py \
  --matrix "ESM-2" esm2/results/esm2_650m_cosine.npy esm2/results/esm2_index.csv \
  --matrix "ESM C" esm2/results/esmc_600m_cosine.npy esm2/results/esm2_index.csv \
  --matrix "Domain Jaccard" domains/results/whole_protein/domain_jaccard.npy domains/results/whole_protein/domain_jaccard_index.csv \
  --out evaluation/results_comparison
```

Smith-Waterman is included by default from `alignment/results/`. Use a new
`--out` folder so the committed results are not overwritten. See the
[evaluation guide](evaluation/README.md) for the matrix input format and the
optional curated paralog filter (`--paralogs`).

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