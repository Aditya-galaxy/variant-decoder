"""E3: does agreement with deep mutational scans track within-gene ClinVar performance?
(a) model level: mean Spearman on human DMS assays vs global and within-gene ClinVar AUROC (E1 set)
(b) gene level: for human genes with both a DMS assay and >=5/5 ClinVar variants, per-gene DMS Spearman
    vs per-gene ClinVar AUROC, pooled over the 5 shared models.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata

R = os.path.join(os.path.dirname(__file__), "..")
ref = pd.read_csv(f"{R}/data/pg/DMS_substitutions_ref.csv")
sp = pd.read_csv(f"{R}/data/pg/DMS_substitutions_Spearman_DMS_level.csv")
hum = ref[ref.UniProt_ID.str.endswith("_HUMAN")].copy()
hum["gene"] = hum.UniProt_ID.str.replace("_HUMAN", "")
sp = sp[sp["DMS ID"].isin(hum.DMS_id)].merge(hum[["DMS_id", "gene"]], left_on="DMS ID", right_on="DMS_id")
SHARED = {"EVE": "EVE (single)", "ESM1b": "ESM-1b", "GEMME": "GEMME", "TranceptEVE_L": "TranceptEVE L", "PoET": "PoET (200M)"}
e1 = pd.read_csv(f"{R}/results/e1_pg.csv").set_index("model")

# (a) model level
a = pd.DataFrame({m: dict(dms_mean_spearman=sp[c].mean(), clin_global=e1.loc[m, "global_auc"],
                          clin_within=e1.loc[m, "within_gene_auc"]) for m, c in SHARED.items()}).T
print("human DMS assays:", sp["DMS ID"].nunique(), "genes:", sp.gene.nunique()); print(a.round(3))

# (b) gene level
pg = pd.read_parquet(f"{R}/data/pg_clinical.parquet")
def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
# orient each model so higher = pathogenic, by its global direction over the whole clinical set
sign = {m: (1 if auc(pg[m].dropna().values, pg.loc[pg[m].notna(), "y"].values) > 0.5 else -1) for m in SHARED}
rows = []
for gname, g in pg[pg.gene.isin(sp.gene)].groupby("gene"):
    t = g.y.values
    if t.sum() < 5 or (len(t) - t.sum()) < 5: continue
    for m, c in SHARED.items():
        s = g[m].values; ok = ~np.isnan(s)
        a_ = auc(sign[m] * s[ok], t[ok])
        rows.append(dict(gene=gname, model=m, clin_auc=a_, dms_spearman=sp[sp.gene == gname][c].abs().mean()))
b = pd.DataFrame(rows)
gb = b.groupby("gene")[["clin_auc", "dms_spearman"]].mean()
rho, p = spearmanr(gb.clin_auc, gb.dms_spearman)
print(f"gene level: {len(gb)} genes, Spearman(DMS rho, ClinVar within-gene AUROC) = {rho:.2f} (p={p:.3f})")
rng = np.random.default_rng(0)
bs = [spearmanr(*gb.sample(len(gb), replace=True, random_state=int(rng.integers(1e9))).T.values)[0] for _ in range(2000)]
print("95% CI", np.nanpercentile(bs, [2.5, 97.5]).round(2))
os.makedirs(f"{R}/results", exist_ok=True)
a.round(4).to_csv(f"{R}/results/e3_model_level.csv"); gb.round(4).to_csv(f"{R}/results/e3_gene_level.csv")
print(gb.sort_values("clin_auc").round(3).to_string())
print("model-level Spearman, DMS vs within-gene:", round(spearmanr(a.dms_mean_spearman, a.clin_within)[0], 2),
      " DMS vs global:", round(spearmanr(a.dms_mean_spearman, a.clin_global)[0], 2), "(n=5 models)")
