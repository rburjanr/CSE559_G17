"""All-vs-all Smith-Waterman of the catalytic windows in domains/results/windows/window_audit.csv,
with the same settings as the whole-protein run (BLOSUM62, gap 11+k = parasail 12/1, score/sqrt(self_i*self_j)).
Writes alignment/results/windows/sw_catalytic_norm_sqrt.npy and sw_catalytic_index.csv (accession order = rows).
Run from the repository root: python alignment/src/align_windows.py"""
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, parasail
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "alignment" / "results" / "windows"
a = pd.read_csv(ROOT / "domains/results/windows/window_audit.csv")
w = a[(a.window_type == "catalytic") & (a.window_status == "mapped")].reset_index(drop=True)
seqs = w["window_sequence"].tolist(); n = len(seqs)
def row(i):
    return i, [parasail.sw_striped_32(seqs[i], seqs[j], 12, 1, parasail.blosum62).score for j in range(i, n)]
if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    raw = np.zeros((n, n))
    with Pool(2) as p:
        for i, v in p.imap_unordered(row, range(n), chunksize=8): raw[i, i:] = v
    raw = np.triu(raw) + np.triu(raw, 1).T; d = np.diag(raw).copy()
    np.save(OUT / "sw_catalytic_norm_sqrt.npy", raw / np.sqrt(np.outer(d, d)))
    w[["UniProt accession", "Gene symbol", "E3-ome class", "start_1based", "end_1based", "window_length_aa"]].to_csv(OUT / "sw_catalytic_index.csv", index=False)
    print(n, "catalytic windows; length min/median/max", w.window_length_aa.min(), int(w.window_length_aa.median()), w.window_length_aa.max())
