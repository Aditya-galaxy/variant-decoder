"""Filter popEVE GRCh38 per-chromosome files to ClinVar missense SNVs (MANE protein preferred)."""
import os, subprocess, io
import pandas as pd

R = os.path.join(os.path.dirname(__file__), "..")
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
keys = cv[["chrom", "pos", "ref", "alt"]].assign(chrom=cv.chrom.astype(str), pos=cv.pos.astype(int)).drop_duplicates()
mane = pd.read_csv(f"{R}/data/raw/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
mane_np = set(mane.RefSeq_prot)
Z = f"{R}/data/raw/popEVE_grch38.zip"
names = [n for n in subprocess.run(["unzip", "-Z1", Z], capture_output=True, text=True).stdout.split() if n.endswith(".tsv")]
parts = []
for n in names:
    p = subprocess.Popen(["unzip", "-p", Z, n], stdout=subprocess.PIPE)
    for ch in pd.read_csv(p.stdout, sep="\t", chunksize=2_000_000, dtype={"#CHROM": str},
                          usecols=["#CHROM", "POS", "REF", "ALT", "protein", "popEVE", "EVE", "ESM1v"]):
        ch = ch.rename(columns={"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt"})
        parts.append(ch.merge(keys, on=["chrom", "pos", "ref", "alt"]))
    p.wait(); print(n, sum(map(len, parts)), flush=True)
pe = pd.concat(parts)
pe["mane"] = pe.protein.isin(mane_np)
pe = pe.sort_values("mane", ascending=False).drop_duplicates(["chrom", "pos", "ref", "alt"])
pe.rename(columns={"popEVE": "popeve", "EVE": "eve_pe", "ESM1v": "esm1v_pe"}).drop(columns=["protein", "mane"]) \
  .to_parquet(f"{R}/data/popeve_clinvar.parquet", index=False)
print("rows", len(pe), "coverage of ClinVar keys", round(len(pe) / len(keys), 3), "MANE share", round(pe.mane.mean(), 3))
