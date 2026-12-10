"""s04: ClinVar likelihood ratio for 'in hotspot' = P(hot | P/LP) / P(hot | B/LB), BH-significant genes.
'full' uses the hotspot as called (circular: those P variants defined it). 'loo' scores each P residue without
its own P variants (project's leave-one-out), the fairer within-data estimate. Crude pooled, Mantel-Haenszel
by gene (Greenland-Robins CI, one-sided 95% lower bound), and a residue-level bootstrap.
ClinGen/Pejaver convention: strength is assigned from the lower confidence bound."""
import sys
from lib import *

rel = sys.argv[1]
chdir_data()
s4, s7, s8 = project(CV[rel])
G = pd.read_csv(f"{RUN[rel]}/results/gene_level_clustering.tsv", sep="\t")
G = G[(G.status == "tested") & (G.q_bh <= 0.05)]
man = manifest()
res_rows, gene_rows = [], []
for _, g in G.iterrows():
    rs = s8.residue_stats(g.gene, man.loc[g.gene, "pdb"], 10.0, 70.0, 10)
    hot = expand(g.called_region)
    for r in rs["resnums"]:
        pr = rs["per_res"][r]
        if pr["P"] or pr["B"]:
            res_rows.append({"gene": g.gene, "pos": r, "P": pr["P"], "B": pr["B"], "hot": r in hot,
                             "hot_loo": bool(rs["eligible"][r] and rs["stat_loo"][r] >= g.null_95th)})
D = pd.DataFrame(res_rows)

def strata(d, col):
    out = []
    for gene, x in d.groupby("gene"):
        out.append((x.P[x[col]].sum() if col == "hot" else x.P[x.hot_loo].sum(), x.P.sum(), x.B[x.hot].sum(), x.B.sum()))
    return out
def crude(d, col):
    a = d.P[d[col]].sum() / d.P.sum(); c = d.B[d.hot].sum() / d.B.sum()
    return a / c if c else np.nan

rng = np.random.default_rng(seed("s04", rel))
lines = []
for name, d in [("BH-significant genes", D), ("Class A genes", D[D.gene.isin(CLASS_A)])]:
    for col in ["hot", "hot_loo"]:
        st = strata(d, col)
        rr, lo, hi, lo1 = mh_rr(st)
        bs = []
        groups = [x for _, x in d.groupby("gene")]
        for _ in range(2000):   # resample residues within gene
            bs.append(crude(pd.concat([x.sample(len(x), replace=True, random_state=rng.integers(2**31)) for x in groups]), col))
        bs = np.array(bs)
        lines.append(f"[{rel}] {name:21s} {('full' if col=='hot' else 'LOO'):4s}  crude LR {crude(d,col):5.2f} | "
                     f"MH LR {rr:5.2f} (95% CI {lo:4.2f}-{hi:5.2f}; one-sided lower {lo1:4.2f}) | "
                     f"residue bootstrap 95% {np.nanpercentile(bs,2.5):4.2f}-{np.nanpercentile(bs,97.5):5.2f}, 5th pct {np.nanpercentile(bs,5):4.2f}"
                     f" | P {int(d.P.sum())} B {int(d.B.sum())}")
for gene, x in D.groupby("gene"):
    gene_rows.append({"gene": gene, "P": int(x.P.sum()), "P_hot": int(x.P[x.hot].sum()), "P_hot_loo": int(x.P[x.hot_loo].sum()),
                      "B": int(x.B.sum()), "B_hot": int(x.B[x.hot].sum())})
GR = pd.DataFrame(gene_rows); GR.to_csv(f"{OUT}/s04_lr_genes_{rel}.tsv", sep="\t", index=False)
print(GR.to_string(index=False)); print("\n".join(lines))
print("Thresholds (Tavtigian 2018/Pejaver 2022): Supporting 2.08 | Moderate 4.33 | Strong 18.7")
