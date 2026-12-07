"""ESM-2 wild-type-marginal log-likelihood ratio for ClinVar missense variants on MANE RefSeq proteins.
usage: esm_score.py <hf_model_name> [max_proteins]   -> data/esm_<short>.parquet (resumable via per-protein cache)
Score = log p(mt) - log p(wt) at the position, from one unmasked pass (windows of 1022 for long proteins).
"""
import os, sys, gzip, re, time
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from Bio.SeqUtils import seq1

R = os.path.join(os.path.dirname(__file__), "..")
name = sys.argv[1]; short = name.split("/")[-1].split("_")[1]  # e.g. t12
maxp = int(sys.argv[2]) if len(sys.argv) > 2 else None
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
cv["nm"] = cv.Name.str.extract(r"^(NM_\d+)")[0]
mane = pd.read_csv(f"{R}/data/raw/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
nm2np = dict(zip(mane.RefSeq_nuc.str.split(".").str[0], mane.RefSeq_prot))
seqs, cur = {}, None
for line in gzip.open(f"{R}/data/raw/MANE.GRCh38.v1.5.refseq_protein.faa.gz", "rt"):
    if line.startswith(">"): cur = line[1:].split()[0]; seqs[cur] = []
    else: seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
cv["np"] = cv.nm.map(nm2np)
cv["wt"] = cv.wt3.map(seq1); cv["mt"] = cv.mt3.map(seq1); cv["p"] = cv.pos_aa.astype(int)
cv = cv[cv.np.isin(seqs.keys())]
ok = [seqs[n][p - 1] == w if p <= len(seqs[n]) else False for n, p, w in zip(cv.np, cv.p, cv.wt)]
cv = cv[ok]
cv = cv[cv.wt.isin(list("ACDEFGHIKLMNPQRSTVWY")) & cv.mt.isin(list("ACDEFGHIKLMNPQRSTVWY"))]
print("variants on MANE with matching wt:", len(cv), "proteins:", cv.np.nunique(), flush=True)

dev = "mps" if torch.backends.mps.is_available() else "cpu"
tok = AutoTokenizer.from_pretrained(name); model = EsmForMaskedLM.from_pretrained(name).to(dev).eval()
AA = "ACDEFGHIKLMNPQRSTVWY"; aa_ids = [tok.convert_tokens_to_ids(a) for a in AA]
W = 1022

def logprobs(seq):
    L = len(seq); out = np.zeros((L, 20), dtype=np.float32)
    starts = [0] if L <= W else list(range(0, L - W, W // 2)) + [L - W]
    best = np.full(L, -1.0)
    for s in starts:
        sub = seq[s:s + W]
        with torch.no_grad():
            ids = tok(sub, return_tensors="pt")["input_ids"].to(dev)
            lp = torch.log_softmax(model(ids).logits[0, 1:-1].float(), -1)[:, aa_ids].cpu().numpy()
        centre = np.minimum(np.arange(len(sub)), len(sub) - 1 - np.arange(len(sub)))  # distance from window edge
        idx = np.arange(s, s + len(sub)); take = centre > best[idx]
        out[idx[take]] = lp[take]; best[idx[take]] = centre[take]
    return out

cache = f"{R}/data/esm_cache_{short}"; os.makedirs(cache, exist_ok=True)
prots = cv.np.unique()[:maxp]; t0 = time.time()
for i, n in enumerate(prots):
    fn = f"{cache}/{n}.npy"
    if not os.path.exists(fn):
        try:
            lp = logprobs(seqs[n])
        except RuntimeError:  # MPS out of memory on a long protein: retry on CPU
            torch.mps.empty_cache(); model.to("cpu"); dev = "cpu"
            lp = logprobs(seqs[n]); model.to("mps"); dev = "mps"
        np.save(fn, lp.astype(np.float16))
        if dev == "mps": torch.mps.empty_cache()
    if i % 500 == 0: print(i, n, round(time.time() - t0), "s", flush=True)
sc = []
for n, g in cv[cv.np.isin(prots)].groupby("np"):
    lp = np.load(f"{cache}/{n}.npy").astype(np.float32)
    sc.append(pd.Series(lp[g.p - 1, [AA.index(m) for m in g.mt]] - lp[g.p - 1, [AA.index(w) for w in g.wt]], index=g.VariationID))
s = pd.concat(sc).rename(f"esm2_{short}").reset_index()
s.to_parquet(f"{R}/data/esm_{short}.parquet", index=False)
print("scored", len(s), "in", round(time.time() - t0), "s")
