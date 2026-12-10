"""s03: is the VUS-in-hotspot count larger than chance?  Expected count if each gene's core VUS were placed
(a) in proportion to gnomAD missense density (the project's own null) or (b) uniformly over ordered residues.
Also the hotspot share of every other variant class, for context."""
import sys
from lib import *

rel = sys.argv[1]
chdir_data()
s4, s7, s8 = project(CV[rel])
G = pd.read_csv(f"{RUN[rel]}/results/gene_level_clustering.tsv", sep="\t")
G = G[(G.status == "tested") & G.called_region.notna()]
ov = pd.read_csv(f"{RUN[rel]}/results/vus_hotspot_overlay.tsv", sep="\t")
man = manifest()
rows = []
for _, g in G.iterrows():
    rs = s8.residue_stats(g.gene, man.loc[g.gene, "pdb"], 10.0, 70.0, 10)
    resn, elig = rs["resnums"], rs["eligible"]
    hot = expand(g.called_region)
    assert hot == {r for r in resn if elig[r] and rs["stat"][r] >= g.null_95th}, g.gene
    w = {r: rs["gnomad"][r] + s4.PSEUDOCOUNT for r in resn}
    v = ov[(ov.gene == g.gene) & (ov.clinvar_label == "VUS")]
    n, obs = len(v), int(v.in_hotspot.sum())
    fg = sum(w[r] for r in hot) / sum(w.values())
    fu = len(hot) / len(resn)
    P = sum(rs["per_res"][r]["P"] for r in resn); B = sum(rs["per_res"][r]["B"] for r in resn)
    p_hot = sum(rs["per_res"][r]["P"] for r in hot)
    p_loo = sum(rs["per_res"][r]["P"] for r in resn if elig[r] and rs["stat_loo"][r] >= g.null_95th)
    b_hot = sum(rs["per_res"][r]["B"] for r in hot)
    gn = sum(rs["gnomad"].values()); gn_hot = sum(rs["gnomad"][r] for r in hot)
    rows.append({"gene": g.gene, "sig": g.q_bh <= 0.05, "classA": g.gene in CLASS_A, "hot_res": len(hot),
                 "core_res": len(resn), "vus_core": n, "vus_hot": obs, "exp_gnomad": n * fg, "exp_uniform": n * fu,
                 "share_vus": obs / n if n else np.nan, "share_gnomad_alleles": gn_hot / gn if gn else np.nan,
                 "share_uniform": fu, "share_P": p_hot / P if P else np.nan, "share_P_loo": p_loo / P if P else np.nan,
                 "share_B": b_hot / B if B else np.nan, "P": P, "B": B, "fg": fg, "fu": fu})
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/s03_null_{rel}.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.drop(columns=["fg", "fu"]).round(3).to_string(index=False))
rng = np.random.default_rng(seed("s03", rel))
for name, d in [("all genes with a hotspot", R), ("BH-significant", R[R.sig]), ("Class A", R[R.classA])]:
    sims_g = sum(rng.binomial(int(n), f, 200000) for n, f in zip(d.vus_core, d.fg))
    sims_u = sum(rng.binomial(int(n), f, 200000) for n, f in zip(d.vus_core, d.fu))
    o = int(d.vus_hot.sum())
    print(f"[{rel}] {name:26s} observed {o:4d} | gnomAD-null expected {d.exp_gnomad.sum():6.0f} "
          f"(95% {np.percentile(sims_g,2.5):.0f}-{np.percentile(sims_g,97.5):.0f}, O/E {o/d.exp_gnomad.sum():.2f}, "
          f"P(sim>=obs)={np.mean(sims_g>=o):.3f}) | uniform expected {d.exp_uniform.sum():6.0f} (O/E {o/d.exp_uniform.sum():.2f})")
w = lambda d, a, b: (d[a] * d[b]).sum() / d[b].sum()
print(f"[{rel}] pooled hotspot share (BH-sig genes): VUS {R[R.sig].vus_hot.sum()/R[R.sig].vus_core.sum():.3f} | "
      f"gnomAD {w(R[R.sig],'share_gnomad_alleles','vus_core'):.3f} | P full {(R[R.sig].share_P*R[R.sig].P).sum()/R[R.sig].P.sum():.3f} | "
      f"P LOO {(R[R.sig].share_P_loo*R[R.sig].P).sum()/R[R.sig].P.sum():.3f} | B {(R[R.sig].share_B*R[R.sig].B).sum()/R[R.sig].B.sum():.3f}")
