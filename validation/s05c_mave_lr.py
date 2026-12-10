"""Functional-assay likelihood ratio for hotspot membership: LR = P(hot | abnormal) / P(hot | normal),
with bootstrap CIs (resampling residues, since variants at one residue are correlated).
Populations: all assayed missense in ordered core / residues with no ClinVar P/LP / actual ClinVar VUS.
Also: hotspot effect adjusted for AlphaMissense, within those populations."""
import sys
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact
from common import *
from lib import WORK, OUT

d = pd.read_pickle(f"{WORK}/mave_merged.pkl")
overlay = pd.read_csv(f"{PROJ}/results/vus_hotspot_overlay.tsv", sep="\t")
ov = overlay[overlay.clinvar_label == "VUS"].copy()
mm = ov.variant.str.extract(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})")
ov = ov.assign(ref=mm[0].map(AA3), pos=mm[1].astype(int), alt=mm[2].map(AA3))[["gene", "pos", "ref", "alt"]].drop_duplicates()
ov["is_vus"] = True
d = d.merge(ov, on=["gene", "pos", "ref", "alt"], how="left").fillna({"is_vus": False})

rng = np.random.default_rng(1)
def lr(sub):
    a = sub[sub.abn]; n = sub[~sub.abn]
    if len(a) == 0 or len(n) == 0 or n.hot.mean() == 0: return np.nan
    return a.hot.mean() / n.hot.mean()
def boot_lr(sub, B=2000):
    res = sub.pos.unique()
    grp = {r: g for r, g in sub.groupby("pos")}
    out = []
    for _ in range(B):
        pick = rng.choice(res, size=len(res), replace=True)
        out.append(lr(pd.concat([grp[r] for r in pick])))
    out = np.array(out); out = out[np.isfinite(out)]
    return np.percentile(out, [2.5, 97.5]) if len(out) else (np.nan, np.nan)

rows = []
for assay, sub in d.groupby("assay", sort=False):
    for pop, s in [("all core", sub), ("no P/LP at residue", sub[sub.novel_res]), ("ClinVar VUS", sub[sub.is_vus])]:
        t = [[int((s.hot & s.abn).sum()), int((s.hot & ~s.abn).sum())], [int((~s.hot & s.abn).sum()), int((~s.hot & ~s.abn).sum())]]
        fp = fisher_exact(t, alternative="greater")[1] if min(map(sum, t)) > 0 else np.nan
        val = lr(s); lo, hi = boot_lr(s)
        # hotspot effect adjusted for AlphaMissense
        ss = s.dropna(subset=["am_pathogenicity"])
        try:
            X = sm.add_constant(pd.DataFrame({"am": ss.am_pathogenicity, "hot": ss.hot.astype(float)}))
            f = sm.Logit(ss.abn.astype(float), X).fit(disp=0)
            adj = f"{np.exp(f.params['hot']):.2f} (p={f.pvalues['hot']:.1e})"
        except Exception:
            adj = "n/a"
        rows.append({"assay": assay, "population": pop, "n": len(s), "n_hot": int(s.hot.sum()),
                     "abn_in_hot": f"{t[0][0]}/{t[0][0]+t[0][1]}", "abn_outside": f"{t[1][0]}/{t[1][0]+t[1][1]}",
                     "LR": round(val, 2), "LR_95CI": f"{lo:.2f}-{hi:.2f}", "fisher_p": f"{fp:.1e}", "OR_hot_adj_AM": adj})
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
R = pd.DataFrame(rows)
print(R.to_string(index=False))
R.to_csv(f"{OUT}/s05c_mave_lr.tsv", sep="\t", index=False)
print("\nACMG/Tavtigian LR thresholds: Supporting 2.08 | Moderate 4.33 | Strong 18.7  (ClinGen calibration uses the CI lower bound)")
