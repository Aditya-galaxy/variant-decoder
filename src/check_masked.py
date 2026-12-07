"""Compare wild-type-marginal vs masked-marginal ESM-2 35M scores on a sample of short ClinVar proteins (CPU)."""
import gzip, numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from Bio.SeqUtils import seq1
from sklearn.metrics import roc_auc_score
torch.set_num_threads(4)
cv = pd.read_parquet("data/clinvar_missense.parquet").merge(pd.read_parquet("data/esm_t12.parquet"), on="VariationID")
cv["nm"] = cv.Name.str.extract(r"^(NM_\d+)")[0]
m = pd.read_csv("data/raw/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
cv["np"] = cv.nm.map(dict(zip(m.RefSeq_nuc.str.split(".").str[0], m.RefSeq_prot)))
seqs, cur = {}, None
for l in gzip.open("data/raw/MANE.GRCh38.v1.5.refseq_protein.faa.gz", "rt"):
    if l[0] == ">": cur = l[1:].split()[0]; seqs[cur] = []
    else: seqs[cur].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
cv = cv[cv.np.isin(seqs)]; cv["L"] = cv.np.map(lambda n: len(seqs[n]))
cv["wt"] = cv.wt3.map(seq1); cv["mt"] = cv.mt3.map(seq1); cv["p"] = cv.pos_aa.astype(int)
g = cv[cv.L < 500].groupby("np").y.agg(["sum", "size"]); keep = g[(g["sum"] >= 5) & (g["size"] - g["sum"] >= 5)].index[:40]
sub = cv[cv.np.isin(keep)].copy()
name = "facebook/esm2_t12_35M_UR50D"; tok = AutoTokenizer.from_pretrained(name); model = EsmForMaskedLM.from_pretrained(name).eval()
out = []
for n, grp in sub.groupby("np"):
    s = seqs[n]; ids = tok(s, return_tensors="pt")["input_ids"]
    pos = sorted(grp.p.unique()); batch = ids.repeat(len(pos), 1)
    for i, p in enumerate(pos): batch[i, p] = tok.mask_token_id
    with torch.no_grad(): lp = torch.log_softmax(model(batch).logits, -1)
    pi = {p: i for i, p in enumerate(pos)}
    for r in grp.itertuples():
        out.append((r.VariationID, (lp[pi[r.p], r.p, tok.convert_tokens_to_ids(r.mt)] - lp[pi[r.p], r.p, tok.convert_tokens_to_ids(r.wt)]).item()))
sub = sub.merge(pd.DataFrame(out, columns=["VariationID", "masked"]), on="VariationID")
print(len(sub), "variants,", sub.np.nunique(), "proteins")
print("wt-marginal AUROC", round(roc_auc_score(sub.y, -sub.esm2_t12), 3), " masked AUROC", round(roc_auc_score(sub.y, -sub.masked), 3),
      " Spearman", round(sub[["esm2_t12", "masked"]].corr("spearman").iloc[0, 1], 3))
