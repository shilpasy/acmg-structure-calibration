"""Regression tests for the three guards that the gene-level test depends on.

These exist because without them the test called 18 of 22 genes "clustered",
and the cause was not obvious from the output: the top hits were N-terminal
residues with 4-8 neighbour shells in disordered tails, scored with a normal
approximation at expected counts near 0.1. Each guard below is pinned so that
removing one fails loudly rather than quietly inflating every p-value.

    .venv/bin/python scripts/test_guards.py
"""

import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name,
                                                  os.path.join(HERE, filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


step4 = load("step4", "04_pm1_spatial.py")
step7 = load("step7", "07_gene_level_test.py")

FAILURES = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok    {label}")
    else:
        print(f"  FAIL  {label}  {detail}")
        FAILURES.append(label)


def test_plddt_filter():
    """Disordered residues must leave the structure, not merely be skipped."""
    pdb = "data/structures/P10916.pdb"          # MYL2, 166 residues
    if not os.path.exists(pdb):
        print("  skip  pLDDT filter (MYL2 structure absent)")
        return
    kept, total, dropped = step4.structure_residues(pdb, 70.0)
    check("pLDDT filter removes MYL2's disordered tail",
          dropped == 25 and total == 166, f"dropped={dropped} total={total}")
    nums = {r.get_id()[1] for r in kept}
    check("MYL2 164-166 (pLDDT 55/47/38) are excluded",
          not ({164, 165, 166} & nums), f"present: {sorted({164,165,166} & nums)}")
    check("MYL2 ordered core is retained",
          {100, 150, 155} <= nums)
    unfiltered, _, zero = step4.structure_residues(pdb, 0.0)
    check("min_plddt=0 disables the filter",
          zero == 0 and len(unfiltered) == 166)


def test_min_shell_excludes_dangling_residues():
    """A residue with almost no neighbours must not be scorable."""
    struct_aa = {i: "A" for i in range(1, 31)}
    # Residue 1 sits alone with two neighbours; the rest form a tight cluster.
    near = {1: {1, 2, 3}}
    for i in range(2, 31):
        near[i] = set(range(2, 31))
    per_res = {i: {"P": 0, "B": 0} for i in struct_aa}
    per_res[1]["P"] = 4                 # every variant in the tiny shell
    rows = step4.score_residues(struct_aa, near, per_res, total_p=4, total_b=0,
                                weights=None, loo=False, min_shell=10)
    by_res = {r["resnum"]: r for r in rows}
    check("a 3-neighbour shell is marked ineligible",
          by_res[1]["eligible"] == 0)
    check("a 29-neighbour shell is eligible",
          by_res[5]["eligible"] == 1)
    check("the tiny shell would otherwise have won",
          by_res[1]["score"] > by_res[5]["score"],
          "guard is pointless if it would not have ranked first")


def test_uniform_null_unsmoothed():
    """The pseudocount must not touch the uniform null.

    Smoothing a flat background multiplies every expected share by 1 + pc,
    which deflates every score. This silently changed all 403 PTEN values the
    first time and was only caught by diffing against the previous output.
    """
    struct_aa = {i: "A" for i in range(1, 21)}
    near = {i: set(range(1, 11)) for i in range(1, 21)}
    per_res = {i: {"P": 1, "B": 0} for i in struct_aa}
    rows = step4.score_residues(struct_aa, near, per_res, total_p=20, total_b=0,
                                weights=None, loo=False, min_shell=1)
    # Half the residues in each shell, so the expected count is exactly 10.
    check("uniform null expects shell_size/n_res with no smoothing",
          abs(rows[0]["expected"] - 10.0) < 1e-6,
          f"expected={rows[0]['expected']}, should be 10.0")


def test_exact_binomial_beats_normal_z():
    """At tiny expected counts the z blows up where the exact p does not."""
    struct_aa = {i: "A" for i in range(1, 201)}
    near = {i: set(range(1, 6)) for i in range(1, 201)}
    per_res = {i: {"P": 0, "B": 0} for i in struct_aa}
    per_res[1]["P"] = 6
    rows = step4.score_residues(struct_aa, near, per_res, total_p=6, total_b=0,
                                weights=None, loo=False, min_shell=1)
    row = rows[0]
    check("normal-approx z is inflated at expected << 1",
          row["z"] > 10.0, f"z={row['z']}")
    check("exact binomial is far more conservative than that z",
          row["score"] < row["z"], f"score={row['score']} z={row['z']}")


def test_permutation_calibration():
    """Under the null the test must reject at roughly its nominal rate.

    Variants are placed by the same background the permutation uses, so any
    systematic excess of small p-values means the statistic and its null
    disagree -- which is what a broken eligibility mask or a mismatched
    expectation looks like.
    """
    rng = np.random.default_rng(7)
    n = 120
    M = np.zeros((n, n), dtype=np.float32)
    for i in range(n):
        for j in range(max(0, i - 7), min(n, i + 8)):
            M[i, j] = 1.0
    eligible = M.sum(axis=1) >= 10
    weights = rng.gamma(2.0, 1.0, size=n) + step4.PSEUDOCOUNT
    probs = weights / weights.sum()

    pvals = []
    for _ in range(60):
        counts = rng.multinomial(40, probs).astype(np.float32)
        observed, null_max = step7.permutation_test(M, weights, counts,
                                                    eligible, 200, rng)
        pvals.append((1 + int(np.sum(null_max >= observed))) / 201)
    rate = float(np.mean(np.array(pvals) <= 0.05))
    check("null rejection rate near 5%", rate <= 0.20,
          f"rejected {rate:.0%} of 60 null genes; a broken null shows up here")


def main() -> int:
    print("guard regression tests")
    for fn in (test_plddt_filter, test_min_shell_excludes_dangling_residues,
               test_uniform_null_unsmoothed, test_exact_binomial_beats_normal_z,
               test_permutation_calibration):
        print(f"\n{fn.__name__}")
        fn()
    print("")
    if FAILURES:
        print(f"{len(FAILURES)} FAILED: {', '.join(FAILURES)}")
        return 1
    print("all guards hold")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
