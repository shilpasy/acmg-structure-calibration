"""Reviewer check: do the spatial hotspots predict FUNCTIONAL damage measured by MAVE/DMS,
independently of ClinVar labels? And does hotspot membership add anything beyond AlphaMissense?

Genes with MAVE data: PTEN (phosphatase activity; VAMP-seq abundance), MSH2 (HAP1 6-TG LOF),
BRCA1 (SGE, RING+BRCT), MLH1 (abundance; PMS2 interaction; residues 487-756 only).
"""
import sys, re, json
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
import statsmodels.api as sm
from Bio.Seq import Seq
from common import *
from lib import DL, WORK, OUT

cv = pd.read_pickle(f"{WORK}/cv_targets.pkl")
cv = cv[cv.Assembly == "GRCh38"].assign(lab=lambda d: d.ClinicalSignificance.map(label))
G = gene_table().set_index("gene")
overlay = pd.read_csv(f"{PROJ}/results/vus_hotspot_overlay.tsv", sep="\t")

cds_brca1 = "".join(open(f"{DL}/refseq/NM_007294.3_cds.fa").read().split("\n")[1:])
A1 = {v: k for k, v in AA3.items()}

def brca1_pro(h):
    m = re.match(r"NM_007294\.3:c\.(\d+)([ACGT])>([ACGT])$", str(h))
    if not m: return None
    pos, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    if cds_brca1[pos - 1] != ref: return None
    ci = (pos - 1) // 3; codon = cds_brca1[ci*3:ci*3+3]
    mut = codon[:(pos-1) % 3] + alt + codon[(pos-1) % 3 + 1:]
    a, b = str(Seq(codon).translate()), str(Seq(mut).translate())
    if a == b or b == "*" or a == "*": return None
    return (ci + 1, a, b)

def load_mave(urn, offset=0, brca=False):
    d = pd.read_csv(f"{DL}/mave/scores_{urn}.csv", low_memory=False)
    d["score"] = pd.to_numeric(d.score, errors="coerce")
    d = d.dropna(subset=["score"])
    if brca:
        t = d.hgvs_nt.map(brca1_pro)
        d = d[t.notna()].assign(pos=t[t.notna()].map(lambda x: x[0]), ref=t[t.notna()].map(lambda x: x[1]),
                                 alt=t[t.notna()].map(lambda x: x[2]))
        # several nt changes can give the same aa change: average them
        d = d.groupby(["pos", "ref", "alt"], as_index=False).score.mean()
    else:
        m = d.hgvs_pro.astype(str).str.extract(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
        d = d.assign(ref=m[0].map(AA3), pos=pd.to_numeric(m[1]) + offset, alt=m[2].map(AA3)).dropna(subset=["ref", "alt", "pos"])
        d["pos"] = d.pos.astype(int)
        d = d[d.ref != d.alt].groupby(["pos", "ref", "alt"], as_index=False).score.mean()
    return d

def load_am(gene, acc):
    a = pd.read_csv(f"{DL}/am/{gene}_{acc}.csv")
    m = a.protein_variant.str.extract(r"^([A-Z])(\d+)([A-Z])$")
    return a.assign(ref=m[0], pos=m[1].astype(int), alt=m[2])[["pos", "ref", "alt", "am_pathogenicity"]]

ASSAYS = [  # gene, urn, label, lof_direction (+1 high=LOF, -1 low=LOF), offset
    ("PTEN", "00000054-a-1", "PTEN phosphatase (Mighell 2018)", -1, 0, False),
    ("PTEN", "00000102-0-1", "PTEN abundance VAMP-seq (Matreyek 2021)", -1, 0, False),
    ("MSH2", "00000050-a-1", "MSH2 LOF HAP1 (Jia 2021)", +1, 0, False),
    ("BRCA1", "00000097-0-2", "BRCA1 SGE (Findlay 2018)", -1, 0, True),
    ("MLH1", "00001218-a-1", "MLH1 abundance (487-756)", -1, 486, False),
    ("MLH1", "00001218-a-2", "MLH1 PMS2-interaction (487-756)", -1, 486, False),
]
# abnormal thresholds: published where known, else midpoint between WT-like mode and nonsense median
THRESH = {"00000097-0-2": -1.328, "00000050-a-1": 0.0}

def auc(pos_scores, neg_scores):
    """P(score_in > score_out), i.e. AUC; scores already oriented so higher = more damaging."""
    if len(pos_scores) == 0 or len(neg_scores) == 0: return np.nan, np.nan
    u, p = mannwhitneyu(pos_scores, neg_scores, alternative="greater")
    return u / (len(pos_scores) * len(neg_scores)), p

rows, pooled = [], []
for gene, urn, lab, direction, offset, brca in ASSAYS:
    g = G.loc[gene]
    res, keep, seq, pl = structure(g.pdb)
    core = {r.get_id()[1] for r in keep}
    hot = expand(g.called_region)
    mis = parse_missense(cv[cv.GeneSymbol == gene]).drop_duplicates(["VariationID", "pos", "alt"])
    p_res = set(mis[mis.lab == "P"].pos)
    d = load_mave(urn, offset, brca)
    # reference check against the structure sequence
    chk = d[d.pos.isin(seq)]
    ident = (chk.ref == chk.pos.map(seq)).mean()
    d = d[d.pos.isin(core) & (d.ref == d.pos.map(seq))].copy()
    d["dmg"] = d.score * direction                    # oriented: higher = more damaging
    thr = THRESH.get(urn)
    if thr is None:
        raw = pd.read_csv(f"{DL}/mave/scores_{urn}.csv", low_memory=False)
        raw["score"] = pd.to_numeric(raw.score, errors="coerce")
        non = raw[raw.hgvs_pro.astype(str).str.contains("Ter")].score.median()
        # WT-like mode of missense via histogram peak
        h, e = np.histogram(d.score, bins=60); wt = (e[h.argmax()] + e[h.argmax() + 1]) / 2
        thr = (non + wt) / 2
    d["abn"] = (d.score > thr) if direction > 0 else (d.score < thr)
    d["hot"] = d.pos.isin(hot)
    d["novel_res"] = ~d.pos.isin(p_res)
    am = load_am(gene, g.accession)
    d = d.merge(am, on=["pos", "ref", "alt"], how="left")
    covered_hot = len(set(d.pos) & hot)

    def block(sub, tag):
        a, p = auc(sub[sub.hot].dmg.values, sub[~sub.hot].dmg.values)
        t = [[int(sub[sub.hot].abn.sum()), int((~sub[sub.hot].abn).sum())],
             [int(sub[~sub.hot].abn.sum()), int((~sub[~sub.hot].abn).sum())]]
        orr, fp = fisher_exact(t) if min(map(sum, t)) > 0 else (np.nan, np.nan)
        return {f"{tag}_n_hot": len(sub[sub.hot]), f"{tag}_n_out": len(sub[~sub.hot]),
                f"{tag}_abn_hot": round(sub[sub.hot].abn.mean(), 3) if len(sub[sub.hot]) else np.nan,
                f"{tag}_abn_out": round(sub[~sub.hot].abn.mean(), 3) if len(sub[~sub.hot]) else np.nan,
                f"{tag}_AUC": round(a, 3) if a == a else np.nan, f"{tag}_p": p, f"{tag}_OR": round(orr, 2) if orr == orr else np.nan}

    r = {"assay": lab, "ref_identity": round(ident, 3), "thr": round(thr, 3), "hot_res_covered": covered_hot}
    r.update(block(d, "all"))
    r.update(block(d[d.novel_res], "novel"))
    # ClinVar VUS (current) with assay scores
    ov = overlay[(overlay.gene == gene) & (overlay.clinvar_label == "VUS")].copy()
    mm = ov.variant.str.extract(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})")
    ov = ov.assign(ref=mm[0].map(AA3), pos=mm[1].astype(int), alt=mm[2].map(AA3)).drop_duplicates(["pos", "alt"])
    vv = ov.merge(d[["pos", "ref", "alt", "dmg", "abn", "hot", "novel_res", "am_pathogenicity"]], on=["pos", "ref", "alt"])
    r.update(block(vv, "VUS"))
    # AlphaMissense redundancy: does hotspot predict damage after adjusting for AM?
    dd = d.dropna(subset=["am_pathogenicity"])
    X = sm.add_constant(pd.DataFrame({"am": dd.am_pathogenicity, "hot": dd.hot.astype(float)}))
    try:
        fit = sm.Logit(dd.abn.astype(float), X).fit(disp=0)
        fit0 = sm.Logit(dd.abn.astype(float), X[["const", "am"]]).fit(disp=0)
        r["hot_OR_adjAM"] = round(float(np.exp(fit.params["hot"])), 2)
        r["hot_p_adjAM"] = float(fit.pvalues["hot"])
        r["AM_AUC_abn"] = round(auc(dd[dd.abn].am_pathogenicity.values, dd[~dd.abn].am_pathogenicity.values)[0], 3)
        # AUC of AM alone vs AM+hot

    except Exception as e:
        r["hot_OR_adjAM"] = str(e)[:40]
    rows.append(r)
    dd2 = d.assign(gene=gene, assay=lab)
    pooled.append(dd2)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
R = pd.DataFrame(rows)
print(R[["assay", "ref_identity", "thr", "hot_res_covered", "all_n_hot", "all_n_out", "all_abn_hot", "all_abn_out", "all_AUC", "all_OR", "all_p"]].to_string(index=False))
print()
print(R[["assay", "novel_n_hot", "novel_n_out", "novel_abn_hot", "novel_abn_out", "novel_AUC", "novel_OR", "novel_p"]].to_string(index=False))
print()
print(R[["assay", "VUS_n_hot", "VUS_n_out", "VUS_abn_hot", "VUS_abn_out", "VUS_AUC", "VUS_OR", "VUS_p"]].to_string(index=False))
print()
print(R[["assay", "AM_AUC_abn", "hot_OR_adjAM", "hot_p_adjAM"]].to_string(index=False))
pd.concat(pooled).to_pickle(f"{WORK}/mave_merged.pkl")
R.to_csv(f"{OUT}/s05b_mave_summary.tsv", sep="\t", index=False)
