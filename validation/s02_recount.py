"""s02: independent recount of "VUS in hotspot" with the reviewer's own parser (rv/common.py), not the
project's. Hotspot residues come from the gene table of a given run. Two VUS definitions:
strict  = ClinicalSignificance == "Uncertain significance" (the project's definition)
broad   = starts with "Uncertain significance" (also catches "...; risk factor" etc.)"""
import sys
from lib import *
from common import label, parse_missense, structure

rel = sys.argv[1]                                  # 2026-10 | 2026-11
G = pd.read_csv(f"{RUN[rel]}/results/gene_level_clustering.tsv", sep="\t")
G = G[(G.status == "tested") & G.called_region.notna()]
man = manifest()
cols = ["Name", "GeneSymbol", "ClinicalSignificance", "Assembly", "VariationID", "ReviewStatus"]
cv = pd.read_csv(CV[rel], sep="\t", usecols=lambda c: c.lstrip("#") in cols, dtype=str, compression="gzip")
cv.columns = [c.lstrip("#") for c in cv.columns]
cv = cv[cv.Assembly == "GRCh38"]
rows = []
for _, g in G.iterrows():
    _, keep, seq, _ = structure(man.loc[g.gene, "pdb"], 70.0)
    core = {r.get_id()[1] for r in keep}
    hot = expand(g.called_region)
    m = parse_missense(cv[cv.GeneSymbol == g.gene]).drop_duplicates(["VariationID", "pos", "alt"])
    m = m[m.pos.isin(core) & (m.ref == m.pos.map(seq))]
    strict = m[m.ClinicalSignificance == "Uncertain significance"]
    broad = m[m.ClinicalSignificance.map(label) == "VUS"]
    rows.append({"gene": g.gene, "q_bh": g.q_bh, "sig": g.q_bh <= 0.05, "classA": g.gene in CLASS_A,
                 "hot_res": len(hot), "core_res": len(core),
                 "vus_core": len(strict), "vus_hot": int(strict.pos.isin(hot).sum()),
                 "vus_broad_hot": int(broad.pos.isin(hot).sum()),
                 "vus_hot_expert": int((strict.pos.isin(hot) & strict.ReviewStatus.str.contains("expert panel")).sum())})
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/s02_recount_{rel}.tsv", sep="\t", index=False)
print(R.to_string(index=False))
def tot(d, k): return int(d[k].sum())
for name, d in [("all genes with a called hotspot", R), ("BH q<=0.05 genes only", R[R.sig]),
                ("Class A (panel: no hotspot)", R[R.classA]), ("Class A, BH-significant", R[R.classA & R.sig])]:
    print(f"[{rel}] {name:34s} genes {len(d):2d}  VUS in hotspot {tot(d,'vus_hot'):4d} / {tot(d,'vus_core'):5d} in core"
          f"  (broad def {tot(d,'vus_broad_hot')}; expert-panel {tot(d,'vus_hot_expert')})")
