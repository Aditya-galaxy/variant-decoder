"""ClinVar missense SNVs (GRCh38, >=1 star, no conflicts), with a temporal flag.

is_new = labelled P/LP or B/LB in the 2026-12 release but not labelled (absent or VUS etc.) in 2025-01.
"""
import os, re
import pandas as pd

D = os.path.join(os.path.dirname(__file__), "..", "data")
COLS = ["Type", "Name", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "Assembly",
        "Chromosome", "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF", "LastEvaluated"]
PATH = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BEN = {"Benign", "Likely benign", "Benign/Likely benign"}
STARS = {"criteria provided, single submitter", "criteria provided, multiple submitters, no conflicts",
         "reviewed by expert panel", "practice guideline"}
MIS = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$")

def load(fn):
    out = []
    for ch in pd.read_csv(f"{D}/raw/{fn}", sep="\t", usecols=COLS, chunksize=500_000, low_memory=False):
        ch = ch[(ch.Assembly == "GRCh38") & (ch.Type == "single nucleotide variant")]
        m = ch.Name.str.extract(MIS)
        ch = ch.assign(wt3=m[0], pos_aa=m[1], mt3=m[2]).dropna(subset=["wt3"])
        ch = ch[(ch.mt3 != "Ter") & (ch.wt3 != ch.mt3)]
        lab = ch.ClinicalSignificance.map(lambda s: 1 if s in PATH else (0 if s in BEN else None))
        ch = ch.assign(y=lab, starred=ch.ReviewStatus.isin(STARS))
        out.append(ch)
    df = pd.concat(out, ignore_index=True)
    return df.drop_duplicates("VariationID")

new = load("variant_summary_2026-12.txt.gz")
old = load("variant_summary_2025-01.txt.gz")
old_lab = old[old.y.notna() & old.starred].set_index("VariationID").y
cv = new[new.y.notna() & new.starred].copy()
cv["y"] = cv.y.astype(int)
cv["label_2025_01"] = cv.VariationID.map(old_lab)
cv["is_new"] = cv.label_2025_01.isna()
cv["flipped"] = cv.label_2025_01.notna() & (cv.label_2025_01 != cv.y)
cv = cv.rename(columns={"GeneSymbol": "gene", "Chromosome": "chrom", "PositionVCF": "pos",
                        "ReferenceAlleleVCF": "ref", "AlternateAlleleVCF": "alt"})
cv = cv[["VariationID", "gene", "chrom", "pos", "ref", "alt", "wt3", "pos_aa", "mt3", "Name",
         "y", "ReviewStatus", "LastEvaluated", "label_2025_01", "is_new", "flipped"]]
cv.to_parquet(f"{D}/clinvar_missense.parquet", index=False)
print("all", len(cv), "path", cv.y.sum(), "genes", cv.gene.nunique())
print("new since 2025-01:", cv.is_new.sum(), "path", cv[cv.is_new].y.sum(), "genes", cv[cv.is_new].gene.nunique())
print("flipped:", cv.flipped.sum())
