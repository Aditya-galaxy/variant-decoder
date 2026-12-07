"""E1 on ProteinGym clinical: global vs within-gene AUROC, against gene-level baselines.

Unit of resampling = gene. Outputs results/e1_pg.csv and results/e1_pg_repro.csv.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from Bio.Align import substitution_matrices

R = os.path.join(os.path.dirname(__file__), "..")
rng = np.random.default_rng(0)
NBOOT = 1000
df = pd.read_parquet(f"{R}/data/pg_clinical.parquet")
df = df[df.gene.notna()].reset_index(drop=True)
MODELS = [c for c in df.columns[3:33] if c != "y"]
y = df.y.values
genes, gidx = np.unique(df.gene.values, return_inverse=True)

def auc(s, t):
    r = rankdata(s); n1 = t.sum(); n0 = len(t) - n1
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

# ---- baselines -------------------------------------------------------------
p0 = y.mean()
S = np.bincount(gidx, weights=y); N = np.bincount(gidx)
df["B1_gene_prior_LOO"] = (S[gidx] - y + p0) / (N[gidx] - 1 + 1)   # what a random-split ClinVar model can learn
bl = substitution_matrices.load("BLOSUM62")
df["B3_blosum"] = -np.array([bl[a][b] for a, b in zip(df.wt, df.mt)])
X = pd.DataFrame({"neg_loeuf": -df.loeuf, "mis_z": df.mis_z})
X["miss"] = X.neg_loeuf.isna().astype(int); X = X.fillna(X.median())
X["blosum"] = df.B3_blosum
X = pd.concat([X, pd.get_dummies(df.wt, prefix="wt"), pd.get_dummies(df.mt, prefix="mt")], axis=1).astype(float)
def cv_pred(cols):
    out = np.zeros(len(df))
    for tr, te in GroupKFold(5).split(X, y, df.gene):
        m = LogisticRegression(max_iter=2000).fit(X.iloc[tr][cols], y[tr])
        out[te] = m.predict_proba(X.iloc[te][cols])[:, 1]
    return out
df["B2_constraint"] = cv_pred(["neg_loeuf", "mis_z", "miss"])
df["B4_constraint+subst"] = cv_pred(list(X.columns))
BASE = ["B1_gene_prior_LOO", "B2_constraint", "B3_blosum", "B4_constraint+subst"]

# orient model scores so higher = pathogenic, using a random half of genes only
half = rng.random(len(genes)) < 0.5
for m in MODELS:
    ok = df[m].notna().values & half[gidx]
    if auc(df[m].values[ok], y[ok]) < 0.5:
        df[m] = -df[m]

# ---- metrics ---------------------------------------------------------------
def within_gene(s, t, g, min_n=5):
    out = {}
    for gg in np.unique(g):
        k = g == gg; tt = t[k]
        if tt.sum() >= min_n and (len(tt) - tt.sum()) >= min_n:
            out[gg] = auc(s[k], tt)
    return out

def per_protein_all(s, t, g):  # ProteinGym-style: every protein with both classes
    vals = [auc(s[g == gg], t[g == gg]) for gg in np.unique(g) if 0 < t[g == gg].sum() < (g == gg).sum()]
    return np.mean(vals)

rows, repro = [], []
for m in MODELS + BASE:
    ok = df[m].notna().values
    s, t, gi = df[m].values[ok], y[ok], gidx[ok]
    b1 = df["B1_gene_prior_LOO"].values[ok]
    ug = np.unique(gi); rows_of = {g: np.where(gi == g)[0] for g in ug}
    g_auc, b1_auc = auc(s, t), auc(b1, t)
    boot, bootd = [], []
    for _ in range(NBOOT):
        ix = np.concatenate([rows_of[g] for g in rng.choice(ug, len(ug))])
        a = auc(s[ix], t[ix]); boot.append(a); bootd.append(a - auc(b1[ix], t[ix]))
    wg = within_gene(s, t, gi); wv = np.array(list(wg.values()))
    wb = [rng.choice(wv, len(wv)).mean() for _ in range(NBOOT)]
    rows.append(dict(model=m, n=ok.sum(), genes=len(ug), global_auc=g_auc,
                     global_lo=np.percentile(boot, 2.5), global_hi=np.percentile(boot, 97.5),
                     gene_prior_auc_same_rows=b1_auc, diff_vs_gene_prior=g_auc - b1_auc,
                     diff_lo=np.percentile(bootd, 2.5), diff_hi=np.percentile(bootd, 97.5),
                     within_gene_auc=wv.mean(), within_lo=np.percentile(wb, 2.5), within_hi=np.percentile(wb, 97.5),
                     within_genes_n=len(wv)))
    repro.append(dict(model=m, per_protein_mean_auc=per_protein_all(df[m].values[ok], t, df.protein.values[ok])))
    print(m, round(g_auc, 3), round(wv.mean(), 3), flush=True)

os.makedirs(f"{R}/results", exist_ok=True)
pd.DataFrame(rows).round(4).sort_values("global_auc", ascending=False).to_csv(f"{R}/results/e1_pg.csv", index=False)
pd.DataFrame(repro).round(4).to_csv(f"{R}/results/e1_pg_repro.csv", index=False)
