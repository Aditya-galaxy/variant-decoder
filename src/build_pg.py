"""Build one ProteinGym clinical table: variant, label, gene, gnomAD constraint, all model scores."""
import glob, gzip, os
import pandas as pd

D = os.path.join(os.path.dirname(__file__), "..", "data")
frames = []
for f in sorted(glob.glob(f"{D}/pg/scores/*.csv")):
    df = pd.read_csv(f).drop(columns=["Unnamed: 0", "protein_sequence", "mutated_sequence"])
    frames.append(df)
pg = pd.concat(frames, ignore_index=True)
pg["y"] = (pg.pop("DMS_bin_score") == "Pathogenic").astype(int)
pg["np"] = pg["protein"].str.split(".").str[0]

# NP -> gene symbol (MANE first, then RefSeqGene)
mane = pd.read_csv(f"{D}/raw/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
m1 = dict(zip(mane["RefSeq_prot"].str.split(".").str[0], mane["symbol"]))
lrg = pd.read_csv(f"{D}/raw/LRG_RefSeqGene", sep="\t")
m2 = dict(zip(lrg["Protein"].str.split(".").str[0], lrg["Symbol"]))
pg["gene"] = pg["np"].map(m1).fillna(pg["np"].map(m2))

g = pd.read_csv(f"{D}/raw/gnomad.v4.1.constraint_metrics.tsv", sep="\t", low_memory=False)
g = g[g["mane_select"].astype(str).str.lower() == "true"]
g = g.groupby("gene").first()[["lof.oe_ci.upper", "mis.z_score", "mis.oe"]]
g.columns = ["loeuf", "mis_z", "mis_oe"]
pg = pg.join(g, on="gene")

pg["wt"] = pg["mutant"].str[0]; pg["mt"] = pg["mutant"].str[-1]
pg["pos"] = pg["mutant"].str[1:-1].astype(int)
pg.to_parquet(f"{D}/pg_clinical.parquet", index=False)
print(pg.shape, "pathogenic", pg.y.sum(), "proteins", pg.protein.nunique())
print("gene mapped", pg.gene.notna().mean().round(4), "constraint", pg.loeuf.notna().mean().round(4))
print("models missing fraction:\n", pg.iloc[:, 3:33].isna().mean().round(3).to_string())
