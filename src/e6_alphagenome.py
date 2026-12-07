"""E6 (Q2): AlphaGenome Atlas on TraitGym, zero-shot only (Output Terms: no training on outputs except AVI).
Scores: AVI_SCORE (supervised on allele-frequency proxy labels), each of its 18 input features alone, and
'AG max-rank' = max over AlphaGenome-only features of their within-dataset rank (fixed rule, nothing fitted).
Baselines: phyloP-241m, CADD, and 1 - gnomAD AF (frequency alone) to expose the Mendelian frequency shortcut.
Pooled AUPRC, 95% CI from 1,000 match-group bootstrap resamples, paired difference vs phyloP-241m.
Only summary metrics are written; per-variant AlphaGenome outputs stay in data/ (gitignored)."""
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score as ap

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0); NBOOT = 1000
AG_ONLY = ["MERGED_SPLICING", "MAX_ABS_ATAC", "MAX_ABS_CONTACT_MAPS", "MAX_ABS_DNASE", "MAX_ABS_CHIP_TF",
           "MAX_ABS_CHIP_HISTONE", "MAX_ABS_CAGE", "MAX_ABS_PROCAP", "MAX_ABS_RNA_SEQ", "MAX_ABS_POLYADENYLATION"]
out, cons_out = [], []
for ds in ["mendelian_traits_matched_9", "complex_traits_matched_9"]:
    D = f"{R}/data/traitgym/{ds}"
    t = pd.read_parquet(f"{D}/test.parquet"); y = t.label.values.astype(int)
    ag = pd.read_parquet(f"{R}/data/alphagenome/{ds}.parquet").sort_index()
    assert len(ag) == len(t)
    af = pd.read_parquet(f"{D}/gnomad_af.parquet").gnomad_af.values
    S = {"phyloP-241m": pd.read_parquet(f"{D}/features/phyloP-241m.parquet").score.values,
         "CADD": pd.read_parquet(f"{D}/features/CADD.parquet").RawScore.values,
         "1 - gnomAD AF (frequency only)": 1 - af,
         "AVI_SCORE": ag.AVI_SCORE.values,
         "AG max-rank (AlphaGenome tracks only)": np.max(np.column_stack([rankdata(ag[c].fillna(0)) for c in AG_ONLY]), axis=1)}
    S["rank(phyloP) + rank(AG max-rank) (fixed sum)"] = rankdata(np.nan_to_num(S["phyloP-241m"], nan=-99)) + rankdata(S["AG max-rank (AlphaGenome tracks only)"])
    for c in ag.columns:
        if c != "AVI_SCORE" and ag[c].nunique() > 1: S[f"feature: {c}"] = ag[c].values
    S = {k: np.nan_to_num(np.asarray(v, float), nan=np.nanmin(v)) for k, v in S.items()}
    mg = pd.factorize(t.match_group)[0]; rows_of = [np.where(mg == k)[0] for k in range(mg.max() + 1)]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(rows_of), len(rows_of))]) for _ in range(NBOOT)]
    base = S["phyloP-241m"]
    for other in ["CADD", "rank(phyloP) + rank(AG max-rank) (fixed sum)"]:
        bd = np.array([ap(y[ix], S["AVI_SCORE"][ix]) - ap(y[ix], S[other][ix]) for ix in boots])
        out.append(dict(dataset=ds.split("_")[0], model=f"AVI_SCORE minus {other}", auprc=np.nan, lo=np.nan, hi=np.nan,
                        diff_vs_phyloP=ap(y, S["AVI_SCORE"]) - ap(y, S[other]), d_lo=np.percentile(bd, 2.5), d_hi=np.percentile(bd, 97.5)))
    for name, s in S.items():
        bt = np.array([ap(y[ix], s[ix]) for ix in boots]); bd = np.array([ap(y[ix], s[ix]) - ap(y[ix], base[ix]) for ix in boots])
        out.append(dict(dataset=ds.split("_")[0], model=name, auprc=ap(y, s), lo=np.percentile(bt, 2.5),
                        hi=np.percentile(bt, 97.5), diff_vs_phyloP=ap(y, s) - ap(y, base),
                        d_lo=np.percentile(bd, 2.5), d_hi=np.percentile(bd, 97.5)))
    for cons, k in t.groupby("consequence").groups.items():
        k = np.asarray(k)
        if y[k].sum() >= 30:
            cons_out.append(dict(dataset=ds.split("_")[0], consequence=cons, n_pos=int(y[k].sum()),
                                 **{m: ap(y[k], S[m][k]) for m in ["phyloP-241m", "CADD", "AVI_SCORE",
                                                                    "AG max-rank (AlphaGenome tracks only)"]}))
a = pd.DataFrame(out); c = pd.DataFrame(cons_out)
a.to_csv(f"{R}/results/e6_alphagenome.csv", index=False); c.to_csv(f"{R}/results/e6_by_consequence.csv", index=False)
pd.set_option("display.width", 250)
print(a.round(3).to_string(index=False)); print(c.round(3).to_string(index=False))
