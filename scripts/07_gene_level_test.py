"""Step 7: does the pathogenic burden cluster in 3-D? One verdict per gene.

Script 04 ranks residues within a gene. This asks the prior question -- whether
a gene shows any spatial clustering at all -- for every gene whose VCEP
specification switches PM1 off (data/pm1_disabled_genes.txt, from script 02).
Those are the genes where a panel looked for regional enrichment in *sequence*
and found none. If a gene clusters in 3-D, the panel's test was the wrong shape
for it.

The statistic is the maximum exact-binomial enrichment across eligible
residues, as -log(survival function). Taking a maximum over hundreds of
correlated shells has no closed-form null, so the null comes from permutation:
redistribute the same number of pathogenic variants over the ordered residues
in proportion to the gnomAD background weight, recompute the maximum, and
repeat. This handles the multiplicity across residues by construction -- it is
the distribution of the *maximum* being compared, not of any one residue.

Three guards exist because without them this test called 18 of 22 genes
"clustered", which is a broken test rather than a discovery:

  - pLDDT >= 70. Disordered residues have arbitrary predicted coordinates, so
    their neighbourhoods are arbitrary. PALB2 is 68% disorder and CEP290 66%.
  - shell >= 10 neighbours. Dangling termini had shells of 4-8 residues.
  - exact binomial, not the normal-approximation z. At expected counts far
    below 1 that z is invalid, and it was reaching 29 on eight variants.

Together these moved the headline from "nearly everything clusters" to a
result that distinguishes between genes, which is the whole point.

Why permute against the gnomAD background rather than uniformly. Permuting
uniformly asks "is the burden non-uniform", which is nearly always true and
mostly reflects mutability. Permuting in proportion to population missense
density asks "is the burden more concentrated than tolerated variation is",
which is the question PM1 encodes. See script 05 on what that background does
and does not control for.

Scope, stated plainly: this says where the *known* pathogenic burden sits. It
is not a pathogenicity predictor and cannot re-score the variants that defined
it. Outputs support expert curation; they do not make clinical calls.

Usage:
    .venv/bin/python scripts/07_gene_level_test.py
    .venv/bin/python scripts/07_gene_level_test.py --genes MYL2 TPM1 --perm 10000
"""

import argparse
import importlib.util
import os
import sys

import numpy as np
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = "data/structures/_manifest.tsv"
BACKGROUND = "data/gnomad/%s_missense.tsv"
OUT = "results/gene_level_clustering.tsv"
MIN_PATHOGENIC = 5     # below this a maximum-z statistic is meaningless
DEFAULT_PERM = 2000


def _load_step4():
    """Import 04_pm1_spatial, whose module name is not a valid identifier."""
    path = os.path.join(HERE, "04_pm1_spatial.py")
    spec = importlib.util.spec_from_file_location("step4", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


step4 = _load_step4()


def shell_matrix(resnums, near):
    """Dense 0/1 matrix M where M[i, j] = 1 if residue j is in i's shell.

    Dense because every permutation reduces to one matmul: shell counts for
    all residues and all permutations at once is M @ C. At the largest gene
    here (CEP290, 2479 residues) that is 24 MB and a few seconds for 2000
    permutations, where a Python loop would take hours.
    """
    index = {r: i for i, r in enumerate(resnums)}
    n = len(resnums)
    M = np.zeros((n, n), dtype=np.float32)
    for r in resnums:
        i = index[r]
        for j_res in near[r]:
            j = index.get(j_res)
            if j is not None:
                M[i, j] = 1.0
    return M


def enrichment(shell_counts, total_p, shell_frac, eligible):
    """-log P(X >= observed) per residue, exact binomial. Ineligible -> -inf.

    `logsf` rather than `log10(sf)` because sf underflows to 0.0 on dense genes
    like PTEN, which would turn the statistic into +inf for every permutation
    as well and destroy the comparison.
    """
    k = np.asarray(shell_counts)
    stat = -binom.logsf(k - 1, total_p, shell_frac[:, None] if k.ndim > 1
                        else shell_frac)
    stat = np.where(np.isfinite(stat), stat, 0.0)
    mask = eligible[:, None] if k.ndim > 1 else eligible
    return np.where(mask, stat, -np.inf)


def permutation_test(M, weights_vec, counts_vec, eligible, n_perm, rng,
                     batch=250):
    """(observed statistic, null maxima). Weights set the null placement odds."""
    probs = weights_vec / weights_vec.sum()
    shell_frac = np.clip(M @ probs, 1e-12, 1.0 - 1e-12)
    total_p = int(counts_vec.sum())

    observed = float(np.max(enrichment(M @ counts_vec, total_p, shell_frac,
                                       eligible)))

    # Batched so the (residues x permutations) float array stays small; one
    # matmul per batch is still orders of magnitude faster than a Python loop.
    null_max = np.empty(n_perm)
    done = 0
    while done < n_perm:
        size = min(batch, n_perm - done)
        draws = rng.multinomial(total_p, probs, size=size).T.astype(np.float32)
        stat = enrichment(M @ draws, total_p, shell_frac, eligible)
        null_max[done:done + size] = np.max(stat, axis=0)
        done += size
    return observed, null_max


def called_region(resnums, z_scores, threshold):
    """Residues whose z clears the permutation threshold, as compact ranges."""
    hits = sorted(r for r, z in zip(resnums, z_scores) if z >= threshold)
    if not hits:
        return "", 0
    ranges, start, prev = [], hits[0], hits[0]
    for r in hits[1:]:
        if r - prev > 1:
            ranges.append((start, prev))
            start = r
        prev = r
    ranges.append((start, prev))
    return ";".join(f"{a}-{b}" if a != b else str(a) for a, b in ranges), len(hits)


def benjamini_hochberg(pvals):
    order = np.argsort(pvals)
    n = len(pvals)
    adjusted = np.empty(n)
    running = 1.0
    for rank, i in reversed(list(enumerate(order, start=1))):
        running = min(running, pvals[i] * n / rank)
        adjusted[i] = running
    return adjusted


def run_gene(gene, pdb, radius, n_perm, rng, min_plddt, min_shell):
    variants = step4.clinvar_missense(gene)
    residues, n_total, n_dropped = step4.structure_residues(pdb, min_plddt)
    struct_aa = {r.get_id()[1]: step4.THREE_TO_ONE[r.get_resname()]
                 for r in residues}
    ordered_frac = len(residues) / n_total if n_total else 0.0

    checked = [(p, a) for p, a, _ in variants if p in struct_aa]
    if not checked:
        return {"gene": gene, "status": "no_variants_in_ordered_core"}
    identity = sum(1 for p, a in checked if struct_aa[p] == a) / len(checked)
    if identity < step4.MIN_IDENTITY:
        return {"gene": gene, "status": f"numbering_mismatch_{identity:.0%}",
                "identity": round(identity, 3)}

    per_res = {r: {"P": 0, "B": 0} for r in struct_aa}
    for pos, _, label in variants:
        if pos in struct_aa:
            per_res[pos][label] += 1
    total_p = sum(v["P"] for v in per_res.values())
    total_b = sum(v["B"] for v in per_res.values())
    off_core = sum(1 for pos, _, label in variants
                   if label == "P" and pos not in struct_aa)
    if total_p < MIN_PATHOGENIC:
        return {"gene": gene, "status": f"only_{total_p}_pathogenic_in_core",
                "n_pathogenic": total_p, "n_benign": total_b,
                "n_path_outside_core": off_core,
                "ordered_frac": round(ordered_frac, 3),
                "identity": round(identity, 3)}

    bg_path = BACKGROUND % gene
    if not os.path.exists(bg_path):
        return {"gene": gene, "status": "no_background"}
    weights, bg_identity = step4.load_background(bg_path, struct_aa)
    if bg_identity < step4.MIN_IDENTITY:
        return {"gene": gene, "status": f"gnomad_numbering_{bg_identity:.0%}"}

    near = step4.neighbourhoods(residues, radius)
    resnums = sorted(struct_aa)
    M = shell_matrix(resnums, near)
    eligible = np.array([len(near[r]) >= min_shell for r in resnums])
    if not eligible.any():
        return {"gene": gene, "status": "no_eligible_shells",
                "ordered_frac": round(ordered_frac, 3)}
    weights_vec = np.array([weights[r] + step4.PSEUDOCOUNT for r in resnums],
                           dtype=np.float64)
    counts_vec = np.array([per_res[r]["P"] for r in resnums], dtype=np.float32)

    observed, null_max = permutation_test(M, weights_vec, counts_vec, eligible,
                                          n_perm, rng)
    null95 = float(np.percentile(null_max, 95))
    # +1 in both terms: an empirical p of 0 is not a p of 0, it is "below the
    # resolution of n_perm draws".
    pval = (1 + int(np.sum(null_max >= observed))) / (1 + n_perm)

    probs = weights_vec / weights_vec.sum()
    shell_frac = np.clip(M @ probs, 1e-12, 1.0 - 1e-12)
    stat = enrichment(M @ counts_vec, total_p, shell_frac, eligible)
    # The threshold is the 95th percentile of the null *maximum*, so calling
    # residues against it controls the family-wise error across the protein
    # rather than the per-residue rate.
    region, n_hits = called_region(resnums, stat, null95)

    return {
        "gene": gene, "status": "tested", "n_residues": len(resnums),
        "ordered_frac": round(ordered_frac, 3),
        "n_eligible": int(eligible.sum()),
        "n_pathogenic": total_p, "n_benign": total_b,
        "n_path_outside_core": off_core,
        "identity": round(identity, 3), "gnomad_identity": round(bg_identity, 3),
        "max_stat": round(observed, 2), "null_95th": round(null95, 2),
        "p": round(pval, 5), "n_called": n_hits, "called_region": region,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", nargs="*", help="default: every gene in the manifest")
    ap.add_argument("--radius", type=float, default=step4.RADIUS)
    ap.add_argument("--perm", type=int, default=DEFAULT_PERM)
    ap.add_argument("--min-plddt", type=float, default=step4.MIN_PLDDT)
    ap.add_argument("--min-shell", type=int, default=step4.MIN_SHELL)
    ap.add_argument("--seed", type=int, default=20261109)
    args = ap.parse_args()

    manifest = {}
    with open(MANIFEST) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            manifest[parts[idx["gene"]]] = (parts[idx["pdb"]],
                                            parts[idx["status"]])

    genes = args.genes or sorted(manifest)
    rng = np.random.default_rng(args.seed)
    print(f"{args.perm} permutations per gene, radius {args.radius} A, "
          f"pLDDT >= {args.min_plddt:.0f}, shell >= {args.min_shell}, "
          f"seed {args.seed}")

    results = []
    for gene in genes:
        pdb, status = manifest.get(gene, ("", "absent"))
        if not pdb or status not in ("ok", "cached"):
            print(f"{gene:8s} skipped: {status}")
            results.append({"gene": gene, "status": f"no_structure_{status}"})
            continue
        row = run_gene(gene, pdb, args.radius, args.perm, rng,
                       args.min_plddt, args.min_shell)
        if row["status"] != "tested":
            print(f"{gene:8s} skipped: {row['status']}")
        else:
            verdict = "CLUSTERED" if row["p"] <= 0.05 else "not significant"
            print(f"{gene:8s} {row['n_pathogenic']:4d} path "
                  f"{row['ordered_frac']:5.0%} ord  "
                  f"stat {row['max_stat']:6.2f}  null95 {row['null_95th']:5.2f}  "
                  f"p {row['p']:.4f}  {verdict:16s} {row['called_region'][:34]}")
        results.append(row)

    tested = [r for r in results if r["status"] == "tested"]
    if tested:
        q = benjamini_hochberg(np.array([r["p"] for r in tested]))
        for r, qv in zip(tested, q):
            r["q_bh"] = round(float(qv), 5)

    cols = ["gene", "status", "n_residues", "ordered_frac", "n_eligible",
            "n_pathogenic", "n_benign", "n_path_outside_core", "identity",
            "gnomad_identity", "max_stat", "null_95th", "p", "q_bh",
            "n_called", "called_region"]
    os.makedirs("results", exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in results:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    sig = [r for r in tested if r.get("q_bh", 1) <= 0.05]
    print(f"\ntested {len(tested)}/{len(genes)} genes; "
          f"{len(sig)} clustered at BH q<=0.05: "
          f"{', '.join(r['gene'] for r in sig)}")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
