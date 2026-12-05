"""Sensitivity of the alignment result to scoring matrix and gap penalties.
Re-aligns all pairs under other standard settings (each is BLAST's default for its matrix, plus one
alternative gap setting for BLOSUM62) and re-runs the main evaluation (sqrt-normalized score, precision@5,
popularity-controlled null). Does not overwrite the main matrices. Writes results/sw_settings_sweep.csv.
parasail convention: open = BLAST open + extend, so BLAST 11/1 -> parasail 12/1."""
import sys; sys.path.insert(0,"src")
import numpy as np, pandas as pd, parasail
from multiprocessing import Pool
from evalcore import *
CONFIGS=[("BLOSUM62, BLAST 11+k (main)","blosum62",12,1),
         ("BLOSUM62, BLAST 10+2k","blosum62",12,2),
         ("BLOSUM45, BLAST 15+2k","blosum45",17,2),
         ("BLOSUM80, BLAST 10+k","blosum80",11,1)]
r=pd.read_excel("data/E3_substrate_pairs_and_e3_roster.xlsx",sheet_name="E3 roster").dropna(subset=["Protein sequence"]).reset_index(drop=True)
seqs=r["Protein sequence"].tolist(); n=len(seqs)
def row(a):
    i,mname,o,e=a; m=getattr(parasail,mname)
    return i,[parasail.sw_striped_32(seqs[i],seqs[j],o,e,m).score for j in range(i,n)]
def sw_matrix(mname,o,e):
    raw=np.zeros((n,n))
    with Pool(2) as p:
        for i,v in p.imap_unordered(row,[(i,mname,o,e) for i in range(n)],chunksize=8): raw[i,i:]=v
    raw=np.triu(raw)+np.triu(raw,1).T; d=np.diag(raw).copy()
    return raw/np.sqrt(np.outer(d,d))
if __name__=="__main__":
    idx,pairs,keep=load()
    sub=pairs.groupby("e3")["sub"].apply(set)
    has=[i for i in keep if idx.loc[i,"UniProt accession"] in sub.index]
    sets=[sub[idx.loc[i,"UniProt accession"]] for i in has]; S=share_matrix(sets)
    deg=np.array([len(s) for s in sets]); m=len(has); bins=np.digitize(deg,[2,3,6,11,31])
    main_nb=None; rows=[]
    for name,mname,o,e in CONFIGS:
        sq=sw_matrix(mname,o,e); sim=sq[np.ix_(has,has)]; nb=topk_neighbors(sim,5)
        obs=metrics(nb,S,[5]); rng=np.random.default_rng(0); d=[]
        for _ in range(1000):
            pm=np.arange(m)
            for b in np.unique(bins):
                w=np.where(bins==b)[0]; pm[w]=rng.permutation(w)
            d.append(S[pm[:,None],pm[nb]].mean())
        d=np.array(d)
        if main_nb is None: main_nb=nb
        ov=np.mean([len(set(nb[i])&set(main_nb[i]))/5 for i in range(m)])
        iu=np.triu_indices(m,1); s=sim[iu]
        rows.append(dict(setting=name,prec5=obs["prec@5"],hit5=obs["hit@5"],popctrl_null=d.mean(),null_lo=np.percentile(d,2.5),null_hi=np.percentile(d,97.5),z=(obs["prec@5"]-d.mean())/d.std(),top5_overlap_with_main=ov,pairs_ge_0_5=int((s>=.5).sum()),pairs_ge_0_3=int((s>=.3).sum()),pairs_ge_0_2=int((s>=.2).sum())))
        print(rows[-1],flush=True)
    pd.DataFrame(rows).to_csv("results/sw_settings_sweep.csv",index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
