import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parent.parent.parent
ROSTER = ROOT / "alignment/data/E3_substrate_pairs_and_e3_roster.xlsx"
INDEX = ROOT / "alignment/results/e3_index.csv"
OUT = ROOT / "esm2/results"
MAX_RESIDUES = 1022
STRIDE = 511


def load_roster():
    roster = pd.read_excel(ROSTER, sheet_name="E3 roster")
    roster = roster.dropna(subset=["Protein sequence"])
    roster = roster.reset_index(drop=True)
    index = pd.read_csv(INDEX)
    if list(roster["UniProt accession"]) != list(index["UniProt accession"]):
        raise ValueError("Roster order does not match alignment/results/e3_index.csv")
    return roster


def window_starts(length):
    if length <= MAX_RESIDUES:
        return [0]
    starts = []
    start = 0
    while start < length - MAX_RESIDUES:
        starts.append(start)
        start = start + STRIDE
    starts.append(length - MAX_RESIDUES)
    return starts


def load_model(model_name, device):
    if model_name == "esm2":
        from transformers import AutoTokenizer, EsmModel
        tokenizer = AutoTokenizer.from_pretrained("facebook/esm2_t33_650M_UR50D")
        model = EsmModel.from_pretrained("facebook/esm2_t33_650M_UR50D", add_pooling_layer=False)
    else:
        from esm.models.esmc import EsmcModel, EsmcTokenizer
        tokenizer = EsmcTokenizer()
        model = EsmcModel.from_pretrained("biohub/ESMC-600M", device=device, dtype=torch.float32)
    model = model.to(device)
    model.eval()
    return tokenizer, model


def residue_vectors(model_name, tokenizer, model, sequence, device):
    tokens = tokenizer(sequence, return_tensors="pt")
    input_ids = tokens["input_ids"].to(device)
    if input_ids.shape[1] != len(sequence) + 2:
        raise ValueError("expected one token per residue plus <cls> and <eos>")
    if model_name == "esm2":
        attention_mask = tokens["attention_mask"].to(device)
        output = model(input_ids=input_ids, attention_mask=attention_mask)
    else:
        output = model(input_ids=input_ids)
    hidden = output.last_hidden_state[0]
    hidden = hidden[1:len(sequence) + 1]
    return hidden.cpu().numpy()


def embed(model_name, tokenizer, model, sequence, device):
    length = len(sequence)
    dim = model.config.hidden_size
    total = np.zeros((length, dim), dtype=np.float64)
    count = np.zeros(length, dtype=np.int64)
    starts = window_starts(length)
    for start in starts:
        end = min(start + MAX_RESIDUES, length)
        vectors = residue_vectors(model_name, tokenizer, model, sequence[start:end], device)
        total[start:end] = total[start:end] + vectors
        count[start:end] = count[start:end] + 1
    for i in range(length):
        total[i] = total[i] / count[i]
    vector = total.mean(axis=0)
    return vector.astype(np.float32), len(starts)


def cosine(embeddings):
    norms = np.linalg.norm(embeddings, axis=1)
    unit = np.zeros(embeddings.shape, dtype=np.float32)
    for i in range(len(embeddings)):
        unit[i] = embeddings[i] / norms[i]
    return np.dot(unit, unit.T)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=["esm2", "esmc"], required=True)
    parser.add_argument("--limit", type=int, help="embed only the first N roster rows (smoke test)")
    args = parser.parse_args()

    if torch.backends.mps.is_available():
        device = "mps"
    else:
        device = "cpu"
    torch.set_grad_enabled(False)

    if args.model == "esm2":
        prefix = "esm2_650m"
    else:
        prefix = "esmc_600m"

    roster = load_roster()
    if args.limit:
        roster = roster.head(args.limit)
    tokenizer, model = load_model(args.model, device)

    sequences = list(roster["Protein sequence"])
    accessions = list(roster["UniProt accession"])
    embeddings = np.zeros((len(sequences), model.config.hidden_size), dtype=np.float32)
    chunked = 0
    started = time.time()
    for i in range(len(sequences)):
        sequence = sequences[i].strip().upper()
        vector, n_windows = embed(args.model, tokenizer, model, sequence, device)
        embeddings[i] = vector
        if n_windows > 1:
            chunked = chunked + 1
        if (i + 1) % 50 == 0 or i + 1 == len(sequences):
            print(i + 1, "/", len(sequences), "sequences,", round(time.time() - started), "s")
    if args.limit:
        print("smoke test only; no files written")
        return

    keep = []
    seen = set()
    for i in range(len(accessions)):
        if accessions[i] not in seen:
            seen.add(accessions[i])
            keep.append(i)

    OUT.mkdir(parents=True, exist_ok=True)
    np.save(OUT / (prefix + "_cosine.npy"), cosine(embeddings[keep]))
    roster.loc[keep, ["Gene symbol", "UniProt accession"]].to_csv(OUT / "esm2_index.csv", index=False)
    print(len(sequences), "sequences,", chunked, "chunked,", len(keep), "unique accessions")


if __name__ == "__main__":
    main()
