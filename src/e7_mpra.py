"""E7 (Q2): Kircher 2019 saturation-mutagenesis MPRA (21 human promoters/enhancers, MaveDB CC0), zero-shot.
Target: |log2 fold change| (scores are unsigned effect sizes) and 'significant' = p < 1e-5 (Kircher's cut-off).
Per element: Spearman(score, |effect|) and AUROC for significant variants (elements with >= 10 significant).
Summary = mean over elements; 95% CI and paired differences vs phyloP-241m from 2,000 bootstrap resamples of
elements. Baselines: phyloP-241m (= the Atlas's Cactus 241-way input), distance to element centre, CADD.
AlphaGenome: AVI score, single track features, max-rank over tracks, fixed rank sum with phyloP (nothing fitted).
Only summary metrics are written; per-variant AlphaGenome and CADD scores stay in data/ (gitignored)."""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
from sklearn.metrics import roc_auc_score

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0); NBOOT = 2000
AG_ONLY = ["MERGED_SPLICING", "MAX_ABS_ATAC", "MAX_ABS_CONTACT_MAPS", "MAX_ABS_DNASE", "MAX_ABS_CHIP_TF",
           "MAX_ABS_CHIP_HISTONE", "MAX_ABS_CAGE", "MAX_ABS_PROCAP", "MAX_ABS_RNA_SEQ", "MAX_ABS_POLYADENYLATION"]
d = pd.read_parquet(f"{R}/data/mpra/mpra_snvs.parquet")
ag = pd.read_parquet(f"{R}/data/alphagenome/mpra_kircher2019.parquet").sort_index(); assert len(ag) == len(d)
cadd = pd.read_parquet(f"{R}/data/mpra/cadd.parquet"); assert (cadd.pos.values == d.pos.values).all()
d = pd.concat([d.reset_index(drop=True), ag.reset_index(drop=True)], axis=1); d["CADD"] = cadd.RawScore.values
d["absfx"] = d.score.abs(); d["sig"] = (d.pvalue < 1e-5).astype(int)
d["centre"] = -(d.elem_pos - d.groupby("element").elem_pos.transform(lambda x: (x.min() + x.max()) / 2)).abs()

S = {"phyloP-241m": "CACTUS_241_WAY", "distance to element centre (closer = higher)": "centre", "CADD": "CADD",
     "AVI_SCORE": "AVI_SCORE"}
for c in AG_ONLY + ["PHASTCONS_470_WAY"]: S[f"feature: {c}"] = c
def per_element(fn):
    out = {}
    for el, g in d.groupby("element"):
        s = fn(g)
        rho = spearmanr(s, g.absfx).statistic
        auc = roc_auc_score(g.sig, s) if g.sig.sum() >= 10 else np.nan
        out[el] = (rho, auc)
    return pd.DataFrame(out, index=["spearman", "auroc"]).T
def rank_in(g, c): return rankdata(g[c].fillna(g[c].min()))
fns = {k: (lambda g, c=c: g[c].fillna(g[c].min()).values) for k, c in S.items()}
fns["AG max-rank (AlphaGenome tracks only)"] = lambda g: np.max(np.column_stack([rank_in(g, c) for c in AG_ONLY]), axis=1)
fns["rank(phyloP) + rank(AG max-rank) (fixed sum)"] = lambda g: rank_in(g, "CACTUS_241_WAY") + rankdata(fns["AG max-rank (AlphaGenome tracks only)"](g))
E = {k: per_element(f) for k, f in fns.items()}
els = E["phyloP-241m"].index.values; boots = [rng.choice(len(els), len(els)) for _ in range(NBOOT)]
rows = []
for k, e in E.items():
    for m in ["spearman", "auroc"]:
        v, b = e[m].values, E["phyloP-241m"][m].values
        bt = [np.nanmean(v[ix]) for ix in boots]; bd = [np.nanmean(v[ix] - b[ix]) for ix in boots]
        rows.append(dict(model=k, metric=m, mean=np.nanmean(v), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                         diff_vs_phyloP=np.nanmean(v - b), d_lo=np.percentile(bd, 2.5), d_hi=np.percentile(bd, 97.5),
                         n_elements=int(np.isfinite(v).sum()), wins_vs_phyloP=int(np.nansum(v > b))))
a = pd.DataFrame(rows); a.to_csv(f"{R}/results/e7_mpra.csv", index=False)
pe = pd.DataFrame({k: E[k].spearman for k in ["phyloP-241m", "CADD", "AVI_SCORE", "AG max-rank (AlphaGenome tracks only)",
                                               "feature: MAX_ABS_CAGE", "feature: MAX_ABS_DNASE"]})
pe.to_csv(f"{R}/results/e7_mpra_by_element.csv")
pd.set_option("display.width", 250)
print(a.round(3).sort_values(["metric", "mean"], ascending=[True, False]).to_string(index=False))
print(pe.round(3).to_string())
