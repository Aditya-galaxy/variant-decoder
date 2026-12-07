"""E5 (Q2): TraitGym zero-shot. Do DNA models beat conservation and gene-constraint baselines?

Metric 1 (TraitGym's): AUPRC per chromosome, weighted by variants per chromosome -> reproduce their table.
Metric 2 (ours): pooled AUPRC with 95% CI from 1,000 bootstrap resamples of match groups (causal variant + its
9 matched controls), and paired difference vs phyloP-241m. Also by consequence class.
Sign of each score is TraitGym's (plus = higher means causal; minus = lower means causal).
"""
import os, glob
import numpy as np, pandas as pd
from sklearn.metrics import average_precision_score as ap

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0); NBOOT = 1000
SCORES = {  # name: (feature file, column, sign)
    "phyloP-241m": ("phyloP-241m", "score", 1), "phyloP-100v": ("phyloP-100v", "score", 1),
    "phastCons-43p": ("phastCons-43p", "score", 1), "s_het (gene constraint)": ("s_het", "s_het", 1),
    "CADD": ("CADD", "RawScore", 1), "GPN-MSA": ("GPN-MSA_absLLR", "score", 1),
    "Borzoi": ("Borzoi_L2_L2", "all", 1), "Enformer": ("Enformer_L2_L2", "all", 1),
    "Sei": ("Sei", "seqclass_max_absdiff", 1), "NucleotideTransformer": ("NucleotideTransformer_absLLR", "score", 1),
    "Evo2 1B": ("evo2_1b_base_absLLR", "score", 1), "Evo2 7B": ("evo2_7b_absLLR", "score", 1),
    "Evo2 40B": ("evo2_40b_absLLR", "score", 1), "Caduceus": ("Caduceus_absLLR", "score", 1),
    "HyenaDNA": ("HyenaDNA_absLLR", "score", 1), "SpeciesLM": ("SpeciesLM_absLLR", "score", 1),
    "AIDO.DNA": ("AIDO.DNA_absLLR", "score", 1),
}
REFNAME = {"phyloP-241m": "phyloP-241m.plus.score", "CADD": "CADD.plus.RawScore", "GPN-MSA": "GPN-MSA_absLLR.plus.score",
           "Borzoi": "Borzoi_L2_L2.plus.all", "Enformer": "Enformer_L2_L2.plus.all", "Evo2 40B": "evo2_40b_absLLR.plus.score",
           "NucleotideTransformer": "NucleotideTransformer_absLLR.plus.score"}

def weighted_by_chrom(s, y, chrom):
    tot, num = 0, 0
    for c in np.unique(chrom):
        k = chrom == c
        if y[k].sum() == 0: continue
        num += ap(y[k], s[k]) * k.sum(); tot += k.sum()
    return num / tot

out = []
for ds in ["mendelian_traits_matched_9", "complex_traits_matched_9"]:
    D = f"{R}/data/traitgym/{ds}"
    t = pd.read_parquet(f"{D}/test.parquet"); y = t.label.values.astype(int)
    S = {}
    for name, (f, col, sign) in SCORES.items():
        fn = f"{D}/features/{f}.parquet"
        if os.path.exists(fn):
            v = pd.read_parquet(fn)[col].values.astype(float) * sign
            S[name] = np.nan_to_num(v, nan=np.nanmin(v))
    mg = pd.factorize(t.match_group)[0]; rows_of = [np.where(mg == k)[0] for k in range(mg.max() + 1)]
    boots = [np.concatenate([rows_of[k] for k in rng.choice(len(rows_of), len(rows_of))]) for _ in range(NBOOT)]
    base = S["phyloP-241m"]
    for name, s in S.items():
        ref = np.nan
        if name in REFNAME and os.path.exists(f"{D}/ref/{REFNAME[name]}.csv"):
            ref = pd.read_csv(f"{D}/ref/{REFNAME[name]}.csv").score.iloc[0]
        bt = np.array([ap(y[ix], s[ix]) for ix in boots]); bd = np.array([ap(y[ix], s[ix]) - ap(y[ix], base[ix]) for ix in boots])
        out.append(dict(dataset=ds.split("_")[0], subset="all", model=name, n=len(y), n_pos=int(y.sum()),
                        auprc_by_chrom_wavg=weighted_by_chrom(s, y, t.chrom.values), traitgym_reported=ref,
                        auprc=ap(y, s), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                        diff_vs_phyloP=ap(y, s) - ap(y, base), d_lo=np.percentile(bd, 2.5), d_hi=np.percentile(bd, 97.5)))
    # by consequence class (pooled AUPRC only, classes with >= 30 causal variants)
    for cons, k in t.groupby("consequence").groups.items():
        k = np.array(list(k))
        if y[k].sum() < 30: continue
        for name, s in S.items():
            out.append(dict(dataset=ds.split("_")[0], subset=cons, model=name, n=len(k), n_pos=int(y[k].sum()),
                            auprc=ap(y[k], s[k]), diff_vs_phyloP=ap(y[k], s[k]) - ap(y[k], base[k])))
res = pd.DataFrame(out).round(4)
os.makedirs(f"{R}/results", exist_ok=True); res.to_csv(f"{R}/results/e5_traitgym.csv", index=False)
pd.set_option("display.width", 250)
a = res[res.subset == "all"].sort_values(["dataset", "auprc"], ascending=[True, False])
print(a[["dataset", "model", "auprc_by_chrom_wavg", "traitgym_reported", "auprc", "lo", "hi", "diff_vs_phyloP", "d_lo", "d_hi"]].to_string(index=False))
c = res[res.subset != "all"].pivot_table(index=["dataset", "subset"], columns="model", values="auprc")
print(c[["phyloP-241m", "s_het (gene constraint)", "CADD", "GPN-MSA", "Borzoi", "Evo2 40B"]].round(3).join(
      res[res.subset != "all"].groupby(["dataset", "subset"]).n_pos.first()).to_string())
