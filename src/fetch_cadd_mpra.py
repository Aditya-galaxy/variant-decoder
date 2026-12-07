"""CADD v1.7 (GRCh38) for the MPRA elements via the CADD range API (non-commercial use; scores kept local)."""
import os, json, time, requests
import pandas as pd
R = os.path.join(os.path.dirname(__file__), "..")
d = pd.read_parquet(f"{R}/data/mpra/mpra_snvs.parquet")
os.makedirs(f"{R}/data/mpra/cadd", exist_ok=True)
rows = []
for (el, ch), g in d.groupby(["element", "chrom"]):
    lo, hi = g.pos.min(), g.pos.max()
    for s in range(lo, hi + 1, 100):
        fn = f"{R}/data/mpra/cadd/{ch}_{s}.json"
        if not os.path.exists(fn):
            for a in range(6):
                try:
                    r = requests.get(f"https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{ch}:{s}-{min(s + 99, hi)}", timeout=120)
                    r.raise_for_status(); json.dump(r.json(), open(fn, "w")); break
                except Exception as e:
                    print("retry", el, s, e, flush=True); time.sleep(5 * (a + 1))
            time.sleep(0.3)
        js = json.load(open(fn)); rows += [dict(zip(js[0], x)) for x in js[1:]]
c = pd.DataFrame(rows).drop_duplicates(["Chrom", "Pos", "Alt"])
c = c.rename(columns={"Chrom": "chrom", "Pos": "pos", "Ref": "ref", "Alt": "alt"}).astype({"pos": int, "RawScore": float})
m = d.merge(c[["chrom", "pos", "ref", "alt", "RawScore"]], on=["chrom", "pos", "ref", "alt"], how="left")
m[["element", "chrom", "pos", "ref", "alt", "RawScore"]].to_parquet(f"{R}/data/mpra/cadd.parquet", index=False)
print("CADD coverage", m.RawScore.notna().mean().round(4), len(m))
