"""s06: prospective-style time-split.
Hotspots are rebuilt from ClinVar 2023-01 P/LP+B/LB only (project statistics, same structures, same gnomAD
null, BH across genes). VUS present in 2023-01 inside the ordered core are followed by VariationID to
2026-10 (project release) and 2026-11-30 (latest).

Robustness: 3 permutation seeds x radius 10 A, plus radius 8 and 12 A.
Controls (primary config, latest follow-up):
  - residues with no 2023 P/LP missense (removes PM5-type information)
  - logistic model adjusting for AlphaMissense (is it more than PP3?)
  - spatial-patch null: same-size compact 3-D patches centred on random eligible residues
  - scattered null: same number of random eligible residues
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from lib import *
from scipy.stats import fisher_exact
import statsmodels.api as sm
from statsmodels.stats.contingency_tables import StratifiedTable

CONFIGS = {"primary s20261109 r10": (20261109, 10.0), "seed A r10": (11, 10.0), "seed B r10": (12, 10.0),
           "radius 8A": (20261109, 8.0), "radius 12A": (20261109, 12.0)}
FOLLOW = ["2026-10", "2026-11"]


def t0_gene(args):
    gene, pdb, sd, radius = args
    chdir_data()
    s4, s7, _ = project(CV["2023-01"])
    rng = np.random.default_rng(seed(sd, gene))
    r = s7.run_gene(gene, pdb, radius, 2000, rng, 70.0, 10)
    return r


def bucket(cs, s4):
    if cs in s4.PATHOGENIC: return "P/LP"
    if cs in s4.BENIGN: return "B/LB"
    if cs.startswith("Uncertain"): return "VUS"
    if cs.startswith("Conflicting"): return "conflicting"
    return "other/absent"


def lr_boot(V, rng, B=2000):
    """LR = P(hot | ->P/LP) / P(hot | ->B/LB); bootstrap over residues (variants at one residue are correlated)."""
    g = V.groupby(["gene", "pos"]).agg(hot=("hot", "first"), plp=("plp", "sum"), blb=("blb", "sum")).reset_index()
    def lr(w):
        a = (w * g.plp * g.hot).sum() / (w * g.plp).sum(); c = (w * g.blb * g.hot).sum() / (w * g.blb).sum()
        return a / c if c > 0 else np.inf
    pt = lr(np.ones(len(g)))
    bs = np.array([lr(np.bincount(rng.integers(0, len(g), len(g)), minlength=len(g))) for _ in range(B)])
    return pt, np.percentile(bs, 2.5), np.percentile(bs, 97.5), np.percentile(bs, 5), np.mean(~np.isfinite(bs))


def stats(V, rng, tag):
    h, o = V[V.hot], V[~V.hot]
    t = [[int(h.plp.sum()), int((~h.plp).sum())], [int(o.plp.sum()), int((~o.plp).sum())]]
    _, fp = fisher_exact(t, alternative="greater")
    tabs = []
    for _, x in V.groupby("gene"):
        tb = np.array([[(x.hot & x.plp).sum(), (x.hot & ~x.plp).sum()], [(~x.hot & x.plp).sum(), (~x.hot & ~x.plp).sum()]], float)
        if tb.sum(1).min() > 0 and tb.sum(0).min() > 0: tabs.append(tb)
    st = StratifiedTable(tabs) if tabs else None
    lr, lo, hi, lo1, frac_inf = lr_boot(V, rng)
    return {"subset": tag, "n_vus": len(V), "n_hot": len(h), "plp_hot": t[0][0], "plp_out": t[1][0],
            "blb_hot": int(h.blb.sum()), "blb_out": int(o.blb.sum()),
            "pct_plp_hot": 100 * h.plp.mean(), "pct_plp_out": 100 * o.plp.mean(),
            "pct_blb_hot": 100 * h.blb.mean(), "pct_blb_out": 100 * o.blb.mean(),
            "RR_plp": h.plp.mean() / o.plp.mean() if o.plp.mean() else np.nan, "fisher_p": fp,
            "MH_OR": st.oddsratio_pooled if st else np.nan,
            "MH_lo": st.oddsratio_pooled_confint()[0] if st else np.nan,
            "MH_hi": st.oddsratio_pooled_confint()[1] if st else np.nan,
            "MH_p": st.test_null_odds().pvalue if st else np.nan,
            "LR": lr, "LR_lo": lo, "LR_hi": hi, "LR_lo_1sided": lo1, "boot_inf_frac": frac_inf}


if __name__ == "__main__":
    man = manifest()
    chdir_data()
    s4, s7, s8 = project(CV["2023-01"])
    jobs = [(c, g, man.loc[g, "pdb"], sd, rad) for c, (sd, rad) in CONFIGS.items() for g in man.index]
    with ProcessPoolExecutor(8) as ex:
        res = list(ex.map(t0_gene, [j[1:] for j in jobs]))
    T = pd.DataFrame(res); T["config"] = [j[0] for j in jobs]
    for c in CONFIGS:
        m = (T.config == c) & (T.status == "tested")
        T.loc[m, "q_bh"] = s7.benjamini_hochberg(T.loc[m, "p"].values)
    T.to_csv(f"{OUT}/s06_t0_hotspots.tsv", sep="\t", index=False)
    print("T0 (2023-01) BH-significant genes per config:")
    for c in CONFIGS:
        sig = T[(T.config == c) & (T.q_bh <= 0.05)]
        print(f"  {c:22s} {len(sig):2d}: {','.join(sorted(sig.gene))}  | hotspot residues {int(sig.n_called.sum())}")

    # T0 VUS (project definition), ordered core, ref-matched; T0 P/LP residues; AlphaMissense
    am = {}
    for g in man.index:
        try:
            a = pd.read_csv(f"{DL}/am/{g}_{man.loc[g,'accession']}.csv")
            am[g] = dict(zip(a.protein_variant, a.am_pathogenicity))
        except Exception:
            am[g] = {}; print(f"  (no AlphaMissense table for {g})")
    status = {f: status_map(CV[f]) for f in FOLLOW}
    vus_cache, core_cache = {}, {}
    rows_stats, all_V = [], []
    for c, (sd, rad) in CONFIGS.items():
        sig = T[(T.config == c) & (T.q_bh <= 0.05)]
        parts = []
        for _, g in sig.iterrows():
            if g.gene not in vus_cache:
                residues, _, _ = s4.structure_residues(man.loc[g.gene, "pdb"], 70.0)
                aa = {r.get_id()[1]: s4.THREE_TO_ONE[r.get_resname()] for r in residues}
                p23 = {pos for pos, _, lab in s4.clinvar_missense(g.gene) if lab == "P"}
                v = [x for x in s8.clinvar_other_missense(g.gene) if x[3] == "VUS" and x[0] in aa and aa[x[0]] == x[1]]
                vus_cache[g.gene] = pd.DataFrame([(g.gene, x[5], x[0], x[1], x[2], x[0] in p23) for x in v],
                                                 columns=["gene", "vid", "pos", "ref", "alt", "pm5_2023"])
                core_cache[g.gene] = residues
            v = vus_cache[g.gene].copy()
            v["hot"] = v.pos.isin(expand(g.called_region))
            v["am"] = [am[g.gene].get(f"{r}{p}{a}", np.nan) for r, p, a in zip(v.ref, v.pos, v.alt)]
            parts.append(v)
        V0 = pd.concat(parts, ignore_index=True)
        V0["classA"] = V0.gene.isin(CLASS_A)
        for f in FOLLOW:
            V = V0.copy()
            V["out"] = V.vid.map(lambda x: bucket(status[f].get(x, ("absent", ""))[0], s4))
            V["plp"] = V.out == "P/LP"; V["blb"] = V.out == "B/LB"
            rng = np.random.default_rng(seed("s06", c, f))
            subsets = [("all", V)]
            if c.startswith("primary"):
                subsets += [("Class A", V[V.classA]), ("no 2023 P/LP at residue", V[~V.pm5_2023]),
                            ("Class A, no 2023 P/LP at residue", V[V.classA & ~V.pm5_2023])]
            for tag, sub in subsets:
                r = stats(sub, rng, tag); r.update({"config": c, "followup": f}); rows_stats.append(r)
            if c.startswith("primary"):
                V.assign(config=c, followup=f).to_csv(f"{OUT}/s06_followup_{f}.tsv", sep="\t", index=False)
                if f == "2026-11":
                    VP = V
    S = pd.DataFrame(rows_stats)
    S.to_csv(f"{OUT}/s06_stats.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40)
    show = ["config", "followup", "subset", "n_vus", "n_hot", "plp_hot", "plp_out", "blb_hot", "blb_out",
            "pct_plp_hot", "pct_plp_out", "RR_plp", "fisher_p", "MH_OR", "MH_lo", "MH_hi", "MH_p", "LR", "LR_lo", "LR_hi", "LR_lo_1sided"]
    print(S[show].round(4).to_string(index=False))

    # outcome breakdown (primary, latest)
    print("\nOutcome of 2023 VUS by 2026-11 (primary config):")
    print(pd.crosstab(VP.hot.map({True: "in hotspot", False: "outside"}), VP.out, margins=True).to_string())

    # AlphaMissense adjustment
    d = VP.dropna(subset=["am"])
    X = sm.add_constant(pd.DataFrame({"hot": d.hot.astype(float), "am": d.am}))
    fit = sm.Logit(d.plp.astype(float), X).fit(disp=0)
    X2 = X.assign(am_hi=(d.am > 0.564).astype(float))
    print(f"\nLogistic P/LP-by-2026-11 ~ hotspot + AlphaMissense (n={len(d)}, events={int(d.plp.sum())}): "
          f"hotspot OR {np.exp(fit.params['hot']):.2f} (95% {np.exp(fit.conf_int().loc['hot',0]):.2f}-{np.exp(fit.conf_int().loc['hot',1]):.2f}, p={fit.pvalues['hot']:.1e}); "
          f"AM per unit OR {np.exp(fit.params['am']):.1f}")
    for lab, m in [("AM likely pathogenic (>0.564)", d.am > 0.564), ("AM ambiguous/benign (<=0.564)", d.am <= 0.564)]:
        x = d[m]
        print(f"  within {lab:32s}: P/LP {100*x[x.hot].plp.mean():4.1f}% in hotspot (n={x.hot.sum()}) vs "
              f"{100*x[~x.hot].plp.mean():4.1f}% outside (n={(~x.hot).sum()})")

    # spatial-patch and scattered nulls
    sigP = T[(T.config == "primary s20261109 r10") & (T.q_bh <= 0.05)].set_index("gene")
    rng = np.random.default_rng(seed("s06-null"))
    per = {}
    for gene in sigP.index:
        residues = core_cache[gene]
        near = s4.neighbourhoods(residues, 10.0)
        resn = sorted(near)
        elig = np.array([r for r in resn if len(near[r]) >= 10])
        ca = {r.get_id()[1]: r["CA"].coord for r in residues if "CA" in r}
        E = np.array([ca[r] for r in elig])
        dist = np.linalg.norm(E[:, None, :] - E[None, :, :], axis=2)
        x = VP[VP.gene == gene]
        per[gene] = (elig, dist, len(expand(sigP.loc[gene, "called_region"])), x.pos.values, x.plp.values)
    def pooled_rr(sets):
        ih = ip = oh = op = 0
        for gene, s in sets.items():
            _, _, _, pos, plp = per[gene]; m = np.isin(pos, list(s))
            ih += m.sum(); ip += plp[m].sum(); oh += (~m).sum(); op += plp[~m].sum()
        return (ip / ih) / (op / oh) if ih and op else np.nan
    obs = pooled_rr({g: expand(sigP.loc[g, "called_region"]) for g in per})
    patch, scat = [], []
    for _ in range(2000):
        ps, ss = {}, {}
        for gene, (elig, dist, k, _, _) in per.items():
            c = rng.integers(len(elig)); ps[gene] = set(elig[np.argsort(dist[c])[:k]])
            ss[gene] = set(rng.choice(elig, size=k, replace=False))
        patch.append(pooled_rr(ps)); scat.append(pooled_rr(ss))
    patch, scat = np.array(patch), np.array(scat)
    print(f"\nNull control (primary, follow-up 2026-11): observed pooled RR(P/LP) {obs:.2f}\n"
          f"  random compact 3-D patches of same size: median RR {np.nanmedian(patch):.2f}, 95th pct {np.nanpercentile(patch,95):.2f}, "
          f"P(null>=obs) = {(1+np.sum(patch>=obs))/(1+len(patch)):.4f}\n"
          f"  random scattered eligible residues:       median RR {np.nanmedian(scat):.2f}, 95th pct {np.nanpercentile(scat,95):.2f}, "
          f"P(null>=obs) = {(1+np.sum(scat>=obs))/(1+len(scat)):.4f}")
