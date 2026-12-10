"""s08: are the 'panel was right' genes (SCN1B 8, MYL2 10, ACTC1 24 pathogenic in core) real negatives or
underpowered? Subsample pathogenic variants from clustered genes down to those sizes, re-run the test."""
from concurrent.futures import ProcessPoolExecutor
from lib import *

GENES = ["MSH2", "MLH1", "MSH6", "PMS2", "DNM2", "MTM1", "DCLRE1C", "GAMT"]
K = [8, 10, 24]; REPS = 100; PERM = 1000


def job(gene):
    chdir_data()
    s4, s7, _ = project(CV["2026-10"])
    pdb = manifest().loc[gene, "pdb"]
    residues, _, _ = s4.structure_residues(pdb, 70.0)
    aa = {r.get_id()[1]: s4.THREE_TO_ONE[r.get_resname()] for r in residues}
    resnums = sorted(aa); idx = {r: i for i, r in enumerate(resnums)}
    ppos = np.array([idx[p] for p, _, lab in s4.clinvar_missense(gene) if lab == "P" and p in aa])
    w, _ = s4.load_background(s7.BACKGROUND % gene, aa)
    near = s4.neighbourhoods(residues, 10.0)
    M = s7.shell_matrix(resnums, near)
    elig = np.array([len(near[r]) >= 10 for r in resnums])
    wv = np.array([w[r] + s4.PSEUDOCOUNT for r in resnums])
    rng = np.random.default_rng(seed("s08", gene))
    out = {"gene": gene, "n_path": len(ppos)}
    for k in K:
        if k > len(ppos): out[f"power_k{k}"] = np.nan; continue
        hits = 0
        for _ in range(REPS):
            c = np.bincount(rng.choice(ppos, size=k, replace=False), minlength=len(wv)).astype(np.float32)
            obs, nm = s7.permutation_test(M, wv, c, elig, PERM, rng)
            hits += ((1 + (nm >= obs).sum()) / (1 + PERM)) <= 0.05
        out[f"power_k{k}"] = hits / REPS
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as ex:
        R = pd.DataFrame(list(ex.map(job, GENES)))
    print(R.to_string(index=False))
    print("median power: " + ", ".join(f"k={k}: {R[f'power_k{k}'].median():.2f}" for k in K))
    R.to_csv(f"{OUT}/s08_power.tsv", sep="\t", index=False)
