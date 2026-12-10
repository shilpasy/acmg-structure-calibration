"""s07: how much do the headline numbers depend on choices fixed by hand?
For each setting: BH-significant genes, hotspot residues, VUS in hotspot (all / Class A), and the chance
expectation under the gnomAD null (O/E) -- so we see whether 'not enriched' is itself robust.
Deterministic seeds; ProcessPoolExecutor raises instead of hanging if a worker dies."""
import functools
from concurrent.futures import ProcessPoolExecutor
from lib import *

SETTINGS = {
    "baseline (seed 1)": {}, "seed 2": {"seed": 2}, "seed 3": {"seed": 3}, "seed 4": {"seed": 4}, "seed 5": {"seed": 5},
    "radius 6A": {"radius": 6.0}, "radius 8A": {"radius": 8.0}, "radius 12A": {"radius": 12.0},
    "pLDDT>=50": {"plddt": 50.0}, "pLDDT>=90": {"plddt": 90.0},
    "gnomAD weight = allele count": {"weight": "ac_sum"}, "pseudocount 0.1": {"pc": 0.1}, "pseudocount 2": {"pc": 2.0},
    "uniform null": {"uniform": True}, "10,000 permutations": {"perm": 10000},
}
REL = "2026-10"


def configure(s4, s):
    s4.PSEUDOCOUNT = s.get("pc", 0.5)
    orig = s4.load_background
    if s.get("uniform"):
        s4.load_background = lambda path, struct_aa, weight="n_missense": ({r: 1.0 for r in struct_aa}, 1.0)
        s4.PSEUDOCOUNT = 0.0
    elif s.get("weight"):
        s4.load_background = functools.partial(orig, weight=s["weight"])


def job(args):
    name, gene, pdb = args
    s = SETTINGS[name]
    chdir_data()
    _, s7, _ = project(CV[REL])
    configure(s7.step4, s)
    rng = np.random.default_rng(seed("s07", s.get("seed", 1), gene))
    try:
        r = s7.run_gene(gene, pdb, s.get("radius", 10.0), s.get("perm", 2000), rng, s.get("plddt", 70.0), 10)
    except SystemExit as e:          # project code exits when no residue passes the pLDDT cut
        r = {"gene": gene, "status": f"no_core: {e}"}
    r["setting"] = name
    return r


if __name__ == "__main__":
    man = manifest()
    jobs = [(n, g, man.loc[g, "pdb"]) for n in SETTINGS for g in man.index]
    with ProcessPoolExecutor(8) as ex:
        R = pd.DataFrame(list(ex.map(job, jobs, chunksize=1)))
    chdir_data()
    s4, s7, s8 = project(CV[REL])
    vus = {g: [(x[0], x[1]) for x in s8.clinvar_other_missense(g) if x[3] == "VUS"] for g in man.index}
    out = []
    for name in SETTINGS:
        t = R[(R.setting == name) & (R.status == "tested")].copy()
        t["q"] = s7.benjamini_hochberg(t.p.values)
        sig = t[t.q <= 0.05]
        plddt = SETTINGS[name].get("plddt", 70.0)
        obs = obsA = 0; exp = expA = 0.0; hres = 0
        for _, g in sig.iterrows():
            residues, _, _ = s4.structure_residues(man.loc[g.gene, "pdb"], plddt)
            aa = {r.get_id()[1]: s4.THREE_TO_ONE[r.get_resname()] for r in residues}
            w, _ = s4.load_background(f"data/gnomad/{g.gene}_missense.tsv", aa)
            w = {r: w[r] + 0.5 for r in aa}
            hot = expand(g.called_region); hres += len(hot)
            core = [p for p, ref in vus[g.gene] if p in aa and aa[p] == ref]
            k = sum(p in hot for p in core); e = len(core) * sum(w[r] for r in hot) / sum(w.values())
            obs += k; exp += e
            if g.gene in CLASS_A: obsA += k; expA += e
        out.append({"setting": name, "n_sig": len(sig), "classA_sig": len(set(sig.gene) & CLASS_A),
                    "hot_res": hres, "VUS_hot": obs, "exp_gnomad": round(exp), "O/E": round(obs / exp, 2) if exp else np.nan,
                    "VUS_hot_A": obsA, "exp_A": round(expA), "O/E_A": round(obsA / expA, 2) if expA else np.nan,
                    "sig_genes": ",".join(sorted(sig.gene))})
    O = pd.DataFrame(out)
    pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 140)
    print(O.to_string(index=False))
    O.to_csv(f"{OUT}/s07_sensitivity.tsv", sep="\t", index=False)
    R.to_csv(f"{OUT}/s07_sensitivity_genes.tsv", sep="\t", index=False)
    # per-gene stability of the significance call
    piv = R[R.status == "tested"].copy()
    piv["q"] = piv.groupby("setting").p.transform(lambda p: s7.benjamini_hochberg(p.values))
    stab = (piv.assign(sig=piv.q <= 0.05).groupby("gene").sig.agg(["sum", "count"]))
    print("\nper-gene: settings (of 15) in which the gene is BH-significant")
    print(stab.sort_values("sum", ascending=False).T.to_string())
