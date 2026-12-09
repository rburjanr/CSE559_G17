# ESM-2 and ESM C embeddings (Huatao Wu)

Whole-protein embeddings of the 678 roster sequences from ESM-2 and ESM C.
Each model gives one cosine-similarity matrix for `evaluation/evaluate.py`.

## Dependencies

Python 3.12; `pip install torch transformers pandas openpyxl`. ESM C also needs
`pip install esm==3.5.1` (with `transformers` 5.16 or newer and `torch` 2.11 or
newer). Model weights download from HuggingFace on the first run (about 2.3 GB
for ESM C).

## Run

From the repository root:

```
python esm2/src/embed.py --model esm2
python esm2/src/embed.py --model esmc
```
Each command takes about 2 hours on a CPU-only machine (678 sequences). Add
`--limit N` to embed only the first N sequences as a quick test. The outputs
below are already in the repository; if you recompute them, write them
somewhere else or restore the committed files (`git checkout -- esm2/results`)
before committing.

## Settings

- Models: ESM-2 650M (`facebook/esm2_t33_650M_UR50D`), a commonly used size that
  still runs on a laptop GPU. ESM C 600M (`biohub/ESMC-600M`) was picked as a
  second model of about the same size.
- Layer and pooling: final-layer hidden states, averaged over all residues, with
  the `<cls>` and `<eos>` tokens left out. This is the usual way to get one
  vector per protein, and it has no parameter that could be tuned on the
  substrate labels.
- Long sequences: ESM-2 takes at most 1,022 residues, and 76 sequences are
  longer (up to 5,207, RNF213). They are cut into 1,022-residue windows starting
  every 511 residues, and the last window ends at the last residue. A residue
  covered by two windows gets the average of both. ESM C uses the same windows,
  so both models see the same input.
- Similarity: cosine between protein vectors. The values are bunched together
  (half of the ESM-2 pairs are above 0.91), so only the ranking within a row is
  meaningful.
- TRIM49D1/TRIM49D2 share C9J1S8; only the first row is kept, as in
  `alignment/src/evalcore.py`.

## Outputs in `results/`

- `esm2_650m_cosine.npy`
- `esmc_600m_cosine.npy`
- `esm2_index.csv` (the row and column order, shared by both matrices)
