"""E2b: every available score on current ClinVar, all/old/new, with and without the gnomAD AF filter.

Scores: AlphaMissense, ESM-2 (35M, 150M; label-free, run here), popEVE (if data/popeve_clinvar.parquet exists),
baselines B1t (gene prior from 2025-01 labels), B2, B3, B4 (fit on old variants only).
Rare = gnomAD v2.1.1 AF <= 1e-4 in exomes and genomes (absent counts as 0).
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
cv = cv[~cv.flipped & ~cv.gene.str.contains(";", na=True)].copy(); cv["chrom"] = cv.chrom.astype(str)
am = pd.read_parquet(f"{R}/data/am_clinvar.parquet"); am["chrom"] = am.chrom.str.replace("chr", "")
cv = cv.merge(am.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
cv = cv.merge(pd.read_parquet(f"{R}/data/clinvar_af.parquet"), on="VariationID", how="left")
SC = ["am"]
for short in ["t12", "t30", "t33"]:
    f = f"{R}/data/esm_{short}.parquet"
    if os.path.exists(f):
        e = pd.read_parquet(f); col = e.columns[1]; cv = cv.merge(e, on="VariationID", how="left")
        cv[col] = -cv[col]; SC.append(col)          # low log-likelihood ratio = pathogenic
if os.path.exists(f"{R}/data/popeve_clinvar.parquet"):
    pe = pd.read_parquet(f"{R}/data/popeve_clinvar.parquet"); pe["chrom"] = pe.chrom.astype(str)
    cv = cv.merge(pe.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
    cv["popeve"] = -cv["popeve"]; SC.append("popeve")  # popEVE: more negative = more deleterious

g = pd.read_csv(f"{R}/data/raw/gnomad.v4.1.constraint_metrics.tsv", sep="\t", low_memory=False)
g = g[g.mane_select.astype(str).str.lower() == "true"].groupby("gene").first()
cv = cv.join(g[["lof.oe_ci.upper", "mis.z_score"]].rename(columns={"lof.oe_ci.upper": "loeuf", "mis.z_score": "mis_z"}), on="gene")
o = ~cv.is_new; old = cv[o]; p0 = old.y.mean()
S = old.groupby("gene").y.sum(); N = old.groupby("gene").y.size()
cv["B1t_gene_prior"] = (cv.gene.map(S).fillna(0) + p0) / (cv.gene.map(N).fillna(0) + 1)
cv.loc[o, "B1t_gene_prior"] = (cv.gene[o].map(S) - cv.y[o] + p0) / cv.gene[o].map(N)
bl = substitution_matrices.load("BLOSUM62")
cv["wt"] = cv.wt3.map(seq1); cv["mt"] = cv.mt3.map(seq1)
cv["B3_blosum"] = -np.array([bl[a][b] for a, b in zip(cv.wt, cv.mt)])
X = pd.DataFrame({"neg_loeuf": -cv.loeuf, "mis_z": cv.mis_z}); X["miss"] = X.neg_loeuf.isna().astype(int)
X = X.fillna(X[o.values].median()); X["blosum"] = cv.B3_blosum
X = pd.concat([X, pd.get_dummies(cv.wt, prefix="wt"), pd.get_dummies(cv.mt, prefix="mt")], axis=1).astype(float)
cv["B4_constraint+subst"] = LogisticRegression(max_iter=3000).fit(X[o.values], cv.y[o]).predict_proba(X)[:, 1]
BASE = ["B1t_gene_prior", "B3_blosum", "B4_constraint+subst"]
# each model + gene prior, fit on old variants (shows what the gene adds on top of the model)
for m in list(SC):
    k = o & cv[m].notna()
    cv[f"{m}+B1t"] = LogisticRegression().fit(cv.loc[k, [m, "B1t_gene_prior"]], cv.y[k]) \
        .decision_function(cv[[m, "B1t_gene_prior"]].fillna(cv.loc[k, m].median()))
ALL = SC + [f"{m}+B1t" for m in SC] + BASE

def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

rare = cv.gnomad_af.fillna(0) <= 1e-4
rows = []
for split, sub in [("all", cv), ("new", cv[cv.is_new]), ("all_rare", cv[rare]), ("new_rare", cv[cv.is_new & rare])]:
    sub = sub.dropna(subset=SC)                        # common subset: every model scored
    t = sub.y.values; gi = pd.factorize(sub.gene)[0]; ug = np.unique(gi)
    rows_of = [np.where(gi == k)[0] for k in ug]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(ug), len(ug))]) for _ in range(NBOOT)]
    for s_name in ALL:
        s = sub[s_name].values; bt = [auc(s[ix], t[ix]) for ix in boots]
        wg = [auc(s[r], t[r]) for r in rows_of if t[r].sum() >= 5 and (len(r) - t[r].sum()) >= 5]
        wb = [rng.choice(wg, len(wg)).mean() for _ in range(NBOOT)]
        rows.append(dict(split=split, score=s_name, n=len(t), n_path=int(t.sum()), genes=len(ug),
                         global_auc=auc(s, t), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                         within_gene_auc=np.mean(wg), w_lo=np.percentile(wb, 2.5), w_hi=np.percentile(wb, 97.5),
                         within_genes_n=len(wg)))
    print(split, len(t), int(t.sum()), flush=True)
out = pd.DataFrame(rows).round(4)
out.loc[out.score == "B1t_gene_prior", ["within_gene_auc", "w_lo", "w_hi"]] = np.nan   # constant / LOO artefact
out.to_csv(f"{R}/results/e2b_combined.csv", index=False)
print(out[["split", "score", "n", "global_auc", "lo", "hi", "within_gene_auc", "within_genes_n"]].to_string(index=False))
print("benign share with AF>1e-4:", round((cv[cv.y == 0].gnomad_af > 1e-4).mean(), 3),
      " pathogenic:", round((cv[cv.y == 1].gnomad_af > 1e-4).mean(), 3))
