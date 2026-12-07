"""E3b: gene level, one model scored the same way on both sides.
For human genes with a ProteinGym DMS assay and >=5 pathogenic + >=5 benign current-ClinVar variants:
per-gene ESM-2 (35M) Spearman on the DMS (ProteinGym's published number) vs per-gene ESM-2 (35M) ClinVar AUROC (ours).
Also AlphaMissense ClinVar AUROC per gene against the same DMS numbers, as a model-free difficulty check."""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata

R = os.path.join(os.path.dirname(__file__), "..")
ref = pd.read_csv(f"{R}/data/pg/DMS_substitutions_ref.csv")
sp = pd.read_csv(f"{R}/data/pg/DMS_substitutions_Spearman_DMS_level.csv")
hum = ref[ref.UniProt_ID.str.endswith("_HUMAN")].assign(gene=lambda d: d.UniProt_ID.str.replace("_HUMAN", ""))
sp = sp.merge(hum[["DMS_id", "gene"]], left_on="DMS ID", right_on="DMS_id")
dms = sp.groupby("gene")[["ESM2 (35M)"]].mean()
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
cv = cv.merge(pd.read_parquet(f"{R}/data/esm_t12.parquet"), on="VariationID")
cv["chrom"] = cv.chrom.astype(str)
am = pd.read_parquet(f"{R}/data/am_clinvar.parquet"); am["chrom"] = am.chrom.str.replace("chr", "")
cv = cv.merge(am.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
rows = []
for gname, g in cv[cv.gene.isin(dms.index)].groupby("gene"):
    t = g.y.values
    if t.sum() < 5 or len(t) - t.sum() < 5: continue
    k = g.am.notna().values
    rows.append(dict(gene=gname, n=len(t), esm_clin_auc=auc(-g.esm2_t12.values, t),
                     am_clin_auc=auc(g.am.values[k], t[k]) if 0 < t[k].sum() < k.sum() else np.nan,
                     esm_dms_spearman=dms.loc[gname, "ESM2 (35M)"]))
d = pd.DataFrame(rows); rng = np.random.default_rng(0)
for col in ["esm_clin_auc", "am_clin_auc"]:
    x = d.dropna(subset=[col]); rho = spearmanr(x.esm_dms_spearman, x[col])[0]
    bs = [spearmanr(*x.sample(len(x), replace=True, random_state=int(rng.integers(1e9)))[["esm_dms_spearman", col]].T.values)[0] for _ in range(2000)]
    print(f"{col}: {len(x)} genes, Spearman with ESM-2 DMS rho = {rho:.2f}, 95% CI {np.nanpercentile(bs, [2.5, 97.5]).round(2)}")
d.round(4).to_csv(f"{R}/results/e3b_gene_level.csv", index=False)
