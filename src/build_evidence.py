"""Tag each ClinVar missense variant by what its contributing submissions say about computational evidence."""
import os, re
import pandas as pd

R = os.path.join(os.path.dirname(__file__), "..")
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
ids = set(cv.VariationID)
PRED = re.compile(r"\bPP3\b|\bBP4\b|REVEL|AlphaMissense|in[ -]?silico|computational|predict|SIFT|PolyPhen|"
                  r"\bCADD\b|MutationTaster|BayesDel|Align[ -]?GVGD|\bVEST|MetaRNN|PrimateAI|algorithm", re.I)
AM = re.compile(r"AlphaMissense", re.I)
REVEL = re.compile(r"REVEL", re.I)
FUNC = re.compile(r"\bPS3\b|\bBS3\b|functional (stud|assay|evidence)|in vitro|deep mutational|MAVE|saturation genome", re.I)
rows = []
cols = ["#VariationID", "ClinicalSignificance", "DateLastEvaluated", "Description", "Submitter", "ContributesToAggregateClassification"]
for ch in pd.read_csv(f"{R}/data/raw/submission_summary.txt.gz", sep="\t", comment=None, skiprows=18, usecols=cols,
                      chunksize=500_000, low_memory=False, quoting=3):
    ch = ch[ch["#VariationID"].isin(ids) & (ch.ContributesToAggregateClassification == "yes")]
    d = ch.Description.fillna("-").astype(str)
    rows.append(pd.DataFrame({"VariationID": ch["#VariationID"], "submitter": ch.Submitter,
                              "has_desc": d.str.len() > 3, "pred": d.str.contains(PRED), "am": d.str.contains(AM),
                              "revel": d.str.contains(REVEL), "func": d.str.contains(FUNC)}))
s = pd.concat(rows)
agg = s.groupby("VariationID").agg(n_scv=("submitter", "size"), has_desc=("has_desc", "any"), cites_pred=("pred", "any"),
                                   cites_am=("am", "any"), cites_revel=("revel", "any"), cites_func=("func", "any"),
                                   top_submitter=("submitter", "first")).reset_index()
agg.to_parquet(f"{R}/data/clinvar_evidence.parquet", index=False)
m = cv.merge(agg, on="VariationID", how="left")
for name, sub in [("old", m[~m.is_new]), ("new", m[m.is_new])]:
    print(name, len(sub), "| has description", round(sub.has_desc.mean(), 3), "| cites predictor", round(sub.cites_pred.mean(), 3),
          "| cites REVEL", round(sub.cites_revel.mean(), 3), "| cites AlphaMissense", round(sub.cites_am.mean(), 3),
          "| cites functional", round(sub.cites_func.mean(), 3))
print(m[m.is_new].top_submitter.value_counts().head(8))
