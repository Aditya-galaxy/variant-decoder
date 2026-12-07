"""Kircher et al. 2019 saturation-mutagenesis MPRA (MaveDB, CC0): one score set per element. Genomic location from
MaveDB extraMetadata (hg38 chr/start/end); strand by matching Ensembl reference sequence. Converts n.<pos><ref>><alt> SNVs to genomic chr/pos/ref/alt (plus strand).
Output data/mpra/mpra_snvs.parquet: element, urn, chrom, pos, ref, alt, score, pvalue, elem_pos."""
import os, re, json, time, requests, io
import pandas as pd
R = os.path.join(os.path.dirname(__file__), "..")
URNS = ["00000014-a-1", "00000015-a-1", "00000016-a-1", "00000017-a-1", "00000018-a-1", "00000019-a-1",
        "00000020-a-1", "00000021-a-1", "00000022-a-1", "00000023-a-1", "00000024-a-1", "00000025-a-1",
        "00000026-a-1", "00000027-a-1", "00000028-a-1", "00000029-a-1", "00000030-a-1", "00000031-a-1",
        "00000032-a-1", "00000033-a-1", "00000034-a-1"]
API = "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:"
COMP = str.maketrans("ACGT", "TGCA")
os.makedirs(f"{R}/data/mpra", exist_ok=True)

def get(url, **kw):
    for a in range(6):
        try:
            r = requests.get(url, timeout=120, **kw); r.raise_for_status(); return r
        except Exception as e:
            print("retry", url[:80], e, flush=True); time.sleep(5 * (a + 1))
    raise RuntimeError(url)

rows = []
for u in URNS:
    cache = f"{R}/data/mpra/{u}.json"
    if not os.path.exists(cache):
        meta = get(API + u).json(); tg = meta["targetGenes"][0]; seq = tg["targetSequence"]["sequence"].upper()
        em = meta["extraMetadata"]
        g = get(f"https://rest.ensembl.org/sequence/region/human/{em['chr']}:{em['start']}..{em['end']}:1",
                headers={"Content-Type": "text/plain"}).text.strip().upper()
        info = dict(urn=u, element=tg["name"], title=meta["title"], seq=seq, licence=meta["license"]["shortName"],
                    taxon=tg["targetSequence"]["taxonomy"]["code"], loc=em, genome_seq=g)
        info["scores_csv"] = get(API + u + "/scores").text
        json.dump(info, open(cache, "w")); time.sleep(1)
    info = json.load(open(cache)); L = len(info["seq"]); g = info["genome_seq"]; em = info["loc"]
    rc = info["seq"].translate(COMP)[::-1]
    off_p, off_m = g.find(info["seq"]), g.find(rc)
    def ident(a, b): return sum(x == y for x, y in zip(a, b)) / max(len(a), 1)
    if off_p < 0 and off_m < 0:                 # allow a few mismatches when lengths agree
        off_p, off_m = (0, -1) if ident(info["seq"], g) >= ident(rc, g) else (-1, 0)
        best = max(ident(info["seq"], g), ident(rc, g))
    else: best = 1.0
    plus = off_p >= 0; off = off_p if plus else off_m
    ok = best >= 0.95 and len(g) >= L
    print(info["element"], "| len", L, "genome len", len(g), "| chr", em["chr"], em["start"], "+" if plus else "-",
          "offset", off, "identity", round(best, 3), "| taxon", info["taxon"], info["licence"], "OK" if ok else "SKIP", flush=True)
    if not ok: continue
    s = pd.read_csv(io.StringIO(info["scores_csv"]))
    for h, sc, pv in zip(s.hgvs_nt, s.score, s["p-value"]):
        m = re.fullmatch(r"n\.(\d+)([ACGT])>([ACGT])", str(h))
        if not m or pd.isna(sc): continue
        p = int(m.group(1)); ref, alt = m.group(2), m.group(3)
        if info["seq"][p - 1] != ref: raise ValueError((u, h))
        qi = p - 1
        if plus: gi = off + qi; gref, galt = ref, alt
        else:    gi = off + (L - 1 - qi); gref, galt = ref.translate(COMP), alt.translate(COMP)
        if g[gi] != gref: continue                               # skip positions where element differs from hg38
        gpos = int(em["start"]) + gi                             # extraMetadata start is 1-based (checked on HBB)
        rows.append(dict(element=info["element"], urn=u, chrom=str(em["chr"]).replace("chr", ""), pos=gpos, ref=gref,
                         alt=galt, score=sc, pvalue=pv, elem_pos=p))
d = pd.DataFrame(rows)
d.to_parquet(f"{R}/data/mpra/mpra_snvs.parquet", index=False)
print(len(d), "SNVs,", d.element.nunique(), "elements")
