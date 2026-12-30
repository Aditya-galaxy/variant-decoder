"""E2c: is the gene prior's ClinVar AUROC a property of predictors, or of how the benchmark weights genes?

E2b scores every variant once. Genes with many new variants are genes with many old labels, which is
exactly where the gene prior is most confident, so variant-weighting lets the prior's advantage be
bought by the same ascertainment that put those variants in the test set.

This script re-scores the same set two ways:
  - gene-weighted: one variant sampled per gene, repeated, so every gene counts once
  - capped: at most `cap` variants per gene, to trace the effect continuously

Same subset, same scores and same gene prior as e2b_combined.py, so the numbers are comparable.
Also reports the AM-minus-prior gap under submitter clustering, since one laboratory supplies over
half the test set and gene clustering does not capture that dependence.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0)
NDRAW, NBOOT = 200, 500

cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
cv = cv[~cv.flipped & ~cv.gene.str.contains(";", na=True)].copy(); cv["chrom"] = cv.chrom.astype(str)
am = pd.read_parquet(f"{R}/data/am_clinvar.parquet"); am["chrom"] = am.chrom.str.replace("chr", "")
cv = cv.merge(am.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
SC = ["am"]
for short in ["t12", "t30"]:
    f = f"{R}/data/esm_{short}.parquet"
    if os.path.exists(f):
        e = pd.read_parquet(f); col = e.columns[1]
        cv = cv.merge(e, on="VariationID", how="left"); cv[col] = -cv[col]; SC.append(col)
if os.path.exists(f"{R}/data/popeve_clinvar.parquet"):
    pe = pd.read_parquet(f"{R}/data/popeve_clinvar.parquet"); pe["chrom"] = pe.chrom.astype(str)
    cv = cv.merge(pe.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
    cv["popeve"] = -cv["popeve"]; SC.append("popeve")

o = ~cv.is_new; old = cv[o]; p0 = old.y.mean()
S = old.groupby("gene").y.sum(); N = old.groupby("gene").y.size()
cv["B1t_gene_prior"] = (cv.gene.map(S).fillna(0) + p0) / (cv.gene.map(N).fillna(0) + 1)
ev = pd.read_parquet(f"{R}/data/clinvar_evidence.parquet")
cv = cv.merge(ev[["VariationID", "top_submitter"]], on="VariationID", how="left")

sub = cv[cv.is_new].dropna(subset=SC)          # the same common subset e2b reports
SCORES = SC + ["B1t_gene_prior"]
y = sub.y.values


def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


gb = sub.groupby("gene").indices
genes = list(gb)
rows = []

# 1. variant-weighted, for reference
for m in SCORES:
    rows.append(dict(weighting="variant", score=m, n=len(sub), genes=len(genes),
                     auc=round(auc(sub[m].values, y), 4), lo="", hi=""))

# 2. gene-weighted: one variant per gene, NDRAW draws
draws = [np.array([gb[g][rng.integers(len(gb[g]))] for g in genes]) for _ in range(NDRAW)]
draws = [d for d in draws if 0 < y[d].sum() < len(d)]
per = {m: np.array([auc(sub[m].values[d], y[d]) for d in draws]) for m in SCORES}
for m in SCORES:
    a = per[m]
    rows.append(dict(weighting="gene", score=m, n=len(genes), genes=len(genes),
                     auc=round(a.mean(), 4), lo=round(np.percentile(a, 2.5), 4),
                     hi=round(np.percentile(a, 97.5), 4)))

# 3. cap per gene, to show the effect is continuous
for cap in [1, 2, 5, 10, 20]:
    idx = np.concatenate([gb[g][:cap] for g in genes]); t = y[idx]
    for m in SCORES:
        rows.append(dict(weighting=f"cap{cap}", score=m, n=len(idx), genes=len(genes),
                         auc=round(auc(sub[m].values[idx], t), 4), lo="", hi=""))

pd.DataFrame(rows).to_csv(f"{R}/results/e2c_gene_weighted.csv", index=False)

# 4. the AM-minus-prior gap, clustered by gene and by submitting laboratory
gaps = []
for unit, key in [("gene", "gene"), ("submitter", "top_submitter")]:
    cl = sub.groupby(key).indices; ks = list(cl)
    d = []
    for _ in range(NBOOT):
        ix = np.concatenate([cl[ks[i]] for i in rng.integers(len(ks), size=len(ks))])
        t = y[ix]
        if t.sum() < 5 or t.sum() == len(t):
            continue
        d.append(auc(sub.am.values[ix], t) - auc(sub.B1t_gene_prior.values[ix], t))
    d = np.array(d)
    gaps.append(dict(cluster=unit, n_clusters=len(ks), gap=round(d.mean(), 4),
                     lo=round(np.percentile(d, 2.5), 4), hi=round(np.percentile(d, 97.5), 4)))
pd.DataFrame(gaps).to_csv(f"{R}/results/e2c_gap_clustering.csv", index=False)

print(pd.DataFrame(rows).to_string(index=False))
print()
print(pd.DataFrame(gaps).to_string(index=False))
