"""E4: are labels that cite computational predictors easier for predictors?
Compare AlphaMissense / popEVE / ESM-2 35M (label-free, not used by labs) / gene prior across evidence groups,
overall and within single submitters. Gene-cluster bootstrap CIs; paired difference (cites - no-cite)."""
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0); NBOOT = 1000
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
cv = cv[~cv.flipped & ~cv.gene.str.contains(";", na=True)].copy(); cv["chrom"] = cv.chrom.astype(str)
am = pd.read_parquet(f"{R}/data/am_clinvar.parquet"); am["chrom"] = am.chrom.str.replace("chr", "")
cv = cv.merge(am.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
pe = pd.read_parquet(f"{R}/data/popeve_clinvar.parquet"); pe["chrom"] = pe.chrom.astype(str)
cv = cv.merge(pe.drop_duplicates(["chrom", "pos", "ref", "alt"])[["chrom", "pos", "ref", "alt", "popeve"]], on=["chrom", "pos", "ref", "alt"], how="left")
cv["popeve"] = -cv.popeve
cv = cv.merge(pd.read_parquet(f"{R}/data/esm_t12.parquet"), on="VariationID", how="left"); cv["esm2_t12"] = -cv.esm2_t12
cv = cv.merge(pd.read_parquet(f"{R}/data/clinvar_evidence.parquet"), on="VariationID", how="left")
old = cv[~cv.is_new]; p0 = old.y.mean(); S = old.groupby("gene").y.sum(); N = old.groupby("gene").y.size()
cv["gene_prior"] = (cv.gene.map(S).fillna(0) + p0) / (cv.gene.map(N).fillna(0) + 1)
SC = ["am", "popeve", "esm2_t12", "gene_prior"]
new = cv[cv.is_new].dropna(subset=["am", "popeve", "esm2_t12"])
new["group"] = np.where(~new.has_desc.fillna(False), "no_description",
                        np.where(new.cites_pred.fillna(False), "cites_predictor", "description_no_predictor"))

def auc(s, t):
    n1 = t.sum(); n0 = len(t) - n1
    if n1 == 0 or n0 == 0: return np.nan
    r = rankdata(s); return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def summarise(sub, label):
    out = []
    t = sub.y.values; gi = pd.factorize(sub.gene)[0]; rows_of = [np.where(gi == k)[0] for k in range(gi.max() + 1)]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(rows_of), len(rows_of))]) for _ in range(NBOOT)]
    for s_name in SC:
        s = sub[s_name].values; bt = [auc(s[ix], t[ix]) for ix in boots]
        out.append(dict(subset=label, score=s_name, n=len(t), n_path=int(t.sum()), auc=auc(s, t),
                        lo=np.nanpercentile(bt, 2.5), hi=np.nanpercentile(bt, 97.5)))
    return out

rows = []
for g, sub in new.groupby("group"): rows += summarise(sub, f"new|{g}")
for subm in ["Ambry Genetics", "Labcorp Genetics (formerly Invitae), Labcorp", "Blueprint Genetics", "CeGaT Center for Human Genetics Tuebingen"]:
    for g, sub in new[new.top_submitter == subm].groupby("group"):
        if sub.y.sum() >= 30 and (len(sub) - sub.y.sum()) >= 30: rows += summarise(sub, f"{subm.split(' (')[0].split(',')[0]}|{g}")
res = pd.DataFrame(rows).round(4)
res.to_csv(f"{R}/results/e4_circularity.csv", index=False)
print(res.pivot_table(index="subset", columns="score", values="auc").round(3).join(
      res.groupby("subset")[["n", "n_path"]].first()).to_string())
print("\nshare of new variants per group:\n", new.group.value_counts(normalize=True).round(3).to_string())

# paired gaps with gene-bootstrap CIs, new and old, by evidence group
allv = cv.dropna(subset=["am", "popeve", "esm2_t12"]).copy()
allv["group"] = np.where(~allv.has_desc.fillna(False), "no_description",
                         np.where(allv.cites_pred.fillna(False), "cites_predictor", "description_no_predictor"))
# for old variants the gene prior must be leave-one-out
o = ~allv.is_new
allv.loc[o, "gene_prior"] = (allv.gene[o].map(S) - allv.y[o] + p0) / allv.gene[o].map(N)
gap_rows = []
for (isnew, g), sub in allv.groupby(["is_new", "group"]):
    t = sub.y.values; gi = pd.factorize(sub.gene)[0]; rows_of = [np.where(gi == k)[0] for k in range(gi.max() + 1)]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(rows_of), len(rows_of))]) for _ in range(NBOOT)]
    r = dict(period="new" if isnew else "old", group=g, n=len(t), path_share=round(t.mean(), 3))
    for a in SC: r[a] = auc(sub[a].values, t)
    for a, b in [("am", "gene_prior"), ("am", "esm2_t12"), ("popeve", "gene_prior")]:
        d = [auc(sub[a].values[ix], t[ix]) - auc(sub[b].values[ix], t[ix]) for ix in boots]
        r[f"{a}-{b}"] = r[a] - r[b]; r[f"{a}-{b}_ci"] = f"{np.percentile(d, 2.5):.3f}..{np.percentile(d, 97.5):.3f}"
    gap_rows.append(r)
gaps = pd.DataFrame(gap_rows).round(3)
gaps.to_csv(f"{R}/results/e4_gaps.csv", index=False)
pd.set_option("display.width", 250); print("\n", gaps.to_string(index=False))
