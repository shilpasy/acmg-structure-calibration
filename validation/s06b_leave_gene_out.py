"""s06b: leave-one-gene-out for the time-split (primary config, follow-up 2026-11)."""
from lib import *
from statsmodels.stats.contingency_tables import StratifiedTable
V = pd.read_csv(f"{OUT}/s06_followup_2026-11.tsv", sep="\t")
def summ(d):
    h, o = d[d.hot], d[~d.hot]
    tabs = [np.array([[(x.hot&x.plp).sum(), (x.hot&~x.plp).sum()], [(~x.hot&x.plp).sum(), (~x.hot&~x.plp).sum()]], float)
            for _, x in d.groupby("gene")]
    tabs = [t for t in tabs if t.sum(1).min() > 0 and t.sum(0).min() > 0]
    st = StratifiedTable(tabs); lo, hi = st.oddsratio_pooled_confint()
    return f"P/LP {int(h.plp.sum()):2d}/{len(h):3d} hot vs {int(o.plp.sum()):2d}/{len(o):4d} out | RR {h.plp.mean()/o.plp.mean():4.1f} | MH OR {st.oddsratio_pooled:4.2f} ({lo:4.2f}-{hi:5.2f}) p={st.test_null_odds().pvalue:.1e}"
print(f"{'all genes':18s} {summ(V)}")
for g in sorted(V.gene.unique()):
    print(f"{'drop '+g:18s} {summ(V[V.gene != g])}")
print(f"{'drop PTEN+BRCA1':18s} {summ(V[~V.gene.isin(['PTEN','BRCA1'])])}")
