"""E2: current ClinVar missense + temporal holdout, AlphaMissense vs gene-level baselines.

Baselines use only information available before 2025-01 when scoring 'new' variants:
  B1t gene prior  = smoothed fraction pathogenic per gene among 2025-01-labelled variants
  B2  constraint  = gnomAD v4.1 LOEUF + missense Z (no labels)
  B4  constraint + BLOSUM + aa identity, logistic regression fit on old variants only
"""
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0); NBOOT = 1000
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
cv = cv[~cv.flipped & ~cv.gene.str.contains(";", na=True)].copy()

# AlphaMissense lookup (cached filtered parquet; raw file can then be deleted)
amp = f"{R}/data/am_clinvar.parquet"
if not os.path.exists(amp):
    keys = cv[["chrom", "pos", "ref", "alt"]].assign(chrom="chr" + cv.chrom.astype(str), pos=cv.pos.astype(int)).drop_duplicates()
    parts = []
    for ch in pd.read_csv(f"{R}/data/raw/AlphaMissense_hg38.tsv.gz", sep="\t", skiprows=4, header=None,
                          usecols=[0, 1, 2, 3, 8], names=["chrom", "pos", "ref", "alt", "am"], chunksize=2_000_000):
        parts.append(ch.merge(keys, on=["chrom", "pos", "ref", "alt"]))
    pd.concat(parts).to_parquet(amp, index=False)
am = pd.read_parquet(amp); am["chrom"] = am.chrom.str.replace("chr", "")
cv["chrom"] = cv.chrom.astype(str)
cv = cv.merge(am.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")

g = pd.read_csv(f"{R}/data/raw/gnomad.v4.1.constraint_metrics.tsv", sep="\t", low_memory=False)
g = g[g.mane_select.astype(str).str.lower() == "true"].groupby("gene").first()
cv = cv.join(g[["lof.oe_ci.upper", "mis.z_score"]].rename(columns={"lof.oe_ci.upper": "loeuf", "mis.z_score": "mis_z"}), on="gene")

old = cv[~cv.is_new]; p0 = old.y.mean()
S = old.groupby("gene").y.sum(); N = old.groupby("gene").y.size()
cv["B1t_gene_prior"] = ((cv.gene.map(S).fillna(0) + p0) / (cv.gene.map(N).fillna(0) + 1))
# for OLD variants, leave-one-out so a variant never sees its own label
o = ~cv.is_new
cv.loc[o, "B1t_gene_prior"] = (cv.gene[o].map(S) - cv.y[o] + p0) / cv.gene[o].map(N)
bl = substitution_matrices.load("BLOSUM62")
cv["wt"] = cv.wt3.map(seq1); cv["mt"] = cv.mt3.map(seq1)
cv["B3_blosum"] = -np.array([bl[a][b] for a, b in zip(cv.wt, cv.mt)])
X = pd.DataFrame({"neg_loeuf": -cv.loeuf, "mis_z": cv.mis_z}); X["miss"] = X.neg_loeuf.isna().astype(int)
X = X.fillna(X[~cv.is_new.values].median()); X["blosum"] = cv.B3_blosum
X = pd.concat([X, pd.get_dummies(cv.wt, prefix="wt"), pd.get_dummies(cv.mt, prefix="mt")], axis=1).astype(float)
for name, cols in [("B2_constraint", ["neg_loeuf", "mis_z", "miss"]), ("B4_constraint+subst", list(X.columns))]:
    m = LogisticRegression(max_iter=3000).fit(X[~cv.is_new.values][cols], cv.y[~cv.is_new])
    cv[name] = m.predict_proba(X[cols])[:, 1]
cv["AM+B1t"] = LogisticRegression().fit(cv.loc[o & cv.am.notna(), ["am", "B1t_gene_prior"]], cv.y[o & cv.am.notna()]) \
    .decision_function(cv[["am", "B1t_gene_prior"]].fillna(0.5))

def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

rows = []
SC = ["am", "AM+B1t", "B1t_gene_prior", "B2_constraint", "B3_blosum", "B4_constraint+subst"]
for split, sub in [("all_2026-12", cv), ("old_(labelled_by_2025-01)", cv[~cv.is_new]), ("new_since_2025-01", cv[cv.is_new]),
                   ("new_in_genes_with_no_old_labels", cv[cv.is_new & ~cv.gene.isin(old.gene)])]:
    sub = sub[sub.am.notna()]
    t = sub.y.values; gi = pd.factorize(sub.gene)[0]; ug = np.unique(gi)
    rows_of = [np.where(gi == k)[0] for k in ug]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(ug), len(ug))]) for _ in range(NBOOT)]
    for s_name in SC:
        s = sub[s_name].values
        ga = auc(s, t); bt = [auc(s[ix], t[ix]) for ix in boots]
        wg = [auc(s[r], t[r]) for r in rows_of if t[r].sum() >= 5 and (len(r) - t[r].sum()) >= 5]
        wb = [rng.choice(wg, len(wg)).mean() for _ in range(NBOOT)] if wg else [np.nan]
        rows.append(dict(split=split, score=s_name, n=len(t), n_path=int(t.sum()), genes=len(ug),
                         global_auc=ga, lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                         within_gene_auc=np.mean(wg) if wg else np.nan, w_lo=np.percentile(wb, 2.5),
                         w_hi=np.percentile(wb, 97.5), within_genes_n=len(wg)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).round(4).to_csv(f"{R}/results/e2_clinvar_am.csv", index=False)
print("AM coverage", cv.am.notna().mean())
