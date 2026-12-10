"""Step 4: a spatial PM1 score -- pathogenic enrichment in 3-D neighbourhoods.

The idea. PM1 asks whether a residue lies in a "mutational hot spot and/or
critical and well-established functional domain". Panels assess that in
*sequence* space: the Cardiomyopathy VCEP uses regional missense enrichment in
referral cohorts, and switches PM1 off for genes where no contiguous enriched
region is found (notes/02). But a functional site is a spatial object. The
residues lining a catalytic pocket are neighbours in 3-D while often being
scattered in sequence, so a sequence-window test is the wrong shape for the
question and will miss sites that are perfectly real.

This asks the same question in 3-D. For each residue, take the set of residues
whose heavy atoms come within RADIUS, and ask whether pathogenic missense
variants fall in that neighbourhood more often than a uniform spread over the
structured residues would give. The test is binomial, one-sided, with
expectation `n_pathogenic * shell_size / n_residues`; the score is -log10(p).

Why not contrast pathogenic against benign missense, which would be the
obvious design: **benign missense barely exists in constrained disease genes.**
ACTC1's 422 benign ClinVar variants are 215 synonymous, 207 intronic or UTR,
and exactly 1 missense; PTEN yields 10. A pathogenic-vs-benign test collapses
on precisely the genes PM1 matters for. It is still computed where the data
allows (`fisher` column) but it is not the score.

The uniform null is wrong in a known direction, so prefer `--background`.
Variants are not uniformly distributed even absent functional constraint:
mutation rate varies along a gene (CpG dinucleotides above all) and
ascertainment follows clinical testing. With `--background` the expected
distribution comes from gnomAD missense density instead (script 05), which
absorbs both mutability and tolerance. Without it the test still runs on the
uniform null, but it overstates significance and only the *ranking* is usable.

What this is not. It is not a pathogenicity predictor: it is scored *from*
known pathogenic variants, so it describes where the known burden sits in
space. That is exactly what PM1 is supposed to encode, but it means the score
is only as good as the variant set, and it cannot be used to re-score the
variants that defined it. Circularity is handled for validation by leave-one-out
(`--loo`), which drops each variant before scoring its own residue.

Numbering. ClinVar protein positions follow the RefSeq protein; the structure
follows UniProt. For most genes these agree, but nothing checks it for you, so
this verifies that the amino acid ClinVar names at each position is the amino
acid present in the structure, and refuses to score if agreement is poor.

Usage:
    .venv/bin/python scripts/04_pm1_spatial.py PTEN data/structures/AF-P60484-F1-v6.pdb \
        --background data/gnomad/PTEN_missense.tsv --loo
"""

import argparse
import gzip
import os
import re
import sys
import warnings
from collections import defaultdict

import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial import cKDTree
from scipy.stats import binomtest, fisher_exact

CLINVAR = "data/clinvar/variant_summary.txt.gz"
RADIUS = 10.0          # angstroms, heavy-atom to heavy-atom
MIN_IDENTITY = 0.90    # fraction of positions where ClinVar AA must match structure
# AlphaFold's own confidence cutoff. Below 70 the residue's position is not
# predicted reliably, so its 10 A neighbourhood is arbitrary and a spatial test
# on it is meaningless. This is not fussiness: PALB2 is 68% disordered and
# CEP290 66%, and before this filter existed the top hits for both were
# residues 1-5 -- N-terminal tails at pLDDT 31-56, dangling into empty space.
MIN_PLDDT = 70.0
# A residue needs a real neighbourhood for the test to mean anything. CDH1's
# Met1 had a shell of 4 residues out of 882 and an expected count of 0.12, so
# six pathogenic variants in it scored z = 16.9. Ordered residues have shells
# of roughly 15-40, so this only removes the degenerate cases.
MIN_SHELL = 10
# Laplace pseudocount on the gnomAD background. Without it a residue with no
# observed population missense gets zero expected weight, and any pathogenic
# variant near it yields p = 0 and an unbounded score. 0.5 is the Jeffreys
# prior; the ranking is insensitive to it because shells hold ~30 residues.
PSEUDOCOUNT = 0.5

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E",
    "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
# p.Arg130Gly -> (Arg, 130, Gly). Deliberately excludes Ter/fs/del/dup/ins:
# only simple missense substitutions carry a single interpretable residue.
MISSENSE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

PATHOGENIC = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGN = {"Benign", "Likely benign", "Benign/Likely benign"}


def clinvar_missense(gene: str):
    """Missense variants for one gene: [(resnum, ref_aa, label)]."""
    out, seen = [], set()
    with gzip.open(CLINVAR, "rt", errors="replace") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= idx["GeneSymbol"] or parts[idx["GeneSymbol"]] != gene:
                continue
            # GRCh37 and GRCh38 rows duplicate each variant; keep one.
            if parts[idx["Assembly"]] not in ("GRCh38", ""):
                continue
            sig = parts[idx["ClinicalSignificance"]]
            label = "P" if sig in PATHOGENIC else "B" if sig in BENIGN else None
            if label is None:
                continue
            m = MISSENSE.search(parts[idx["Name"]])
            if not m:
                continue
            ref3, pos, alt3 = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
            if ref3 not in THREE_TO_ONE or alt3 not in THREE_TO_ONE:
                continue
            key = (parts[idx["VariationID"]] if "VariationID" in idx
                   else parts[idx["#AlleleID"]], pos, alt3)
            if key in seen:
                continue
            seen.add(key)
            out.append((pos, THREE_TO_ONE[ref3], label))
    return out


def is_alphafold(path: str) -> bool:
    """AlphaFold models carry pLDDT in the B-factor column; crystal structures
    carry genuine temperature factors, which must not be filtered on."""
    with open(path) as fh:
        for _ in range(60):
            line = fh.readline()
            if not line:
                break
            if "ALPHAFOLD" in line.upper():
                return True
    return "AF-" in path.upper()


def structure_residues(path: str, min_plddt: float = MIN_PLDDT):
    """Ordered standard residues of the first real chain.

    Returns (residues, n_total, n_dropped). Low-confidence residues are removed
    from the structure entirely, not merely skipped when scoring, so they do
    not contribute neighbours to anyone else's shell either.
    """
    parser = PDBParser(QUIET=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = parser.get_structure("s", path)
    model = next(structure.get_models())
    af = is_alphafold(path)
    for chain in model:
        residues = [r for r in chain if r.get_resname() in THREE_TO_ONE]
        if not residues:
            continue
        total = len(residues)
        if af and min_plddt > 0:
            keep = [r for r in residues
                    if np.mean([a.get_bfactor() for a in r]) >= min_plddt]
        else:
            keep = residues
        if not keep:
            raise SystemExit(
                f"{path}: no residue reaches pLDDT {min_plddt:.0f}; "
                f"this protein has no confidently modelled core")
        return keep, total, total - len(keep)
    raise SystemExit(f"no standard residues in {path}")


def neighbourhoods(residues, radius: float):
    """resnum -> set of resnums within `radius` (heavy atom to heavy atom)."""
    coords, owner = [], []
    for i, res in enumerate(residues):
        for atom in res:
            if atom.element != "H":
                coords.append(atom.coord)
                owner.append(i)
    tree = cKDTree(np.asarray(coords, dtype=float))
    owner = np.asarray(owner)
    near = defaultdict(set)
    for i, res in enumerate(residues):
        near[res.get_id()[1]].add(res.get_id()[1])
    for a, b in tree.query_pairs(radius):
        ra, rb = owner[a], owner[b]
        if ra != rb:
            na, nb = residues[ra].get_id()[1], residues[rb].get_id()[1]
            near[na].add(nb)
            near[nb].add(na)
    return near


def load_background(path: str, struct_aa: dict, weight: str = "n_missense"):
    """resnum -> gnomAD missense weight, with the same numbering check as ClinVar.

    Returns (weights, identity). `weights` covers every structured residue, so
    residues gnomAD never saw get 0 here and PSEUDOCOUNT later. The identity
    check matters as much as it does for ClinVar: gnomAD positions follow the
    MANE Select transcript and the structure follows UniProt, and nothing
    guarantees they agree.
    """
    weights = {r: 0.0 for r in struct_aa}
    checked = agree = 0
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            pos = int(parts[idx["resnum"]])
            if pos not in struct_aa:
                continue
            checked += 1
            if struct_aa[pos] == parts[idx["aa"]]:
                agree += 1
            weights[pos] = float(parts[idx[weight]])
    return weights, (agree / checked if checked else 0.0)


def score_residues(struct_aa, near, per_res, total_p, total_b,
                   weights=None, loo=False, min_shell=MIN_SHELL):
    """One row per residue: spatial pathogenic enrichment against the background.

    `weights` None means the uniform null (every residue weight 1). Otherwise
    the expected share of pathogenic variants in a shell is that shell's share
    of the total background weight.
    """
    n_res = len(struct_aa)
    rows = []
    if weights is None:
        # Uniform null: every residue weight 1 and NO pseudocount. Smoothing a
        # flat background does nothing but scale every expectation by 1 + pc,
        # which inflates each shell's expected share and silently deflates the
        # scores. Only the empirical background needs smoothing.
        weights = {r: 1.0 for r in struct_aa}
        pc = 0.0
    else:
        pc = PSEUDOCOUNT
    total_w = sum(weights[r] + pc for r in struct_aa)

    for resnum in sorted(struct_aa):
        shell = near[resnum]
        p = sum(per_res[r]["P"] for r in shell)
        b = sum(per_res[r]["B"] for r in shell)
        tp, tb = total_p, total_b
        if loo:
            own = per_res[resnum]
            p -= own["P"]
            b -= own["B"]
            tp -= own["P"]
            tb -= own["B"]

        shell_w = sum(weights[r] + pc for r in shell if r in weights)
        expected_frac = min(shell_w / total_w, 1.0) if total_w else 0.0
        pval = (binomtest(p, tp, expected_frac, alternative="greater").pvalue
                if tp and 0.0 < expected_frac < 1.0 else 1.0)

        # Binomial z, reported for interpretability only. It must not be the
        # ranking statistic: at expected counts well below 1 the normal
        # approximation is invalid and z blows up on a couple of variants,
        # which is exactly how Met1 shells came to top the tables. The exact
        # binomial p (`score`) is what is ranked and permuted on.
        mu = tp * expected_frac
        sd = (tp * expected_frac * (1.0 - expected_frac)) ** 0.5
        z = (p - mu) / sd if sd > 0 else 0.0

        # Secondary: the pathogenic-vs-benign contrast, where benign data
        # allows it. Reported, never ranked on -- see the module docstring.
        if min(tp - p, tb - b) >= 0 and tb > 0:
            _, fisher_p = fisher_exact([[p, b], [tp - p, tb - b]],
                                       alternative="greater")
            fisher = round(float(-np.log10(fisher_p)) if fisher_p > 0 else 320.0, 3)
        else:
            fisher = ""

        rows.append({
            "resnum": resnum, "aa": struct_aa[resnum], "shell": len(shell),
            "eligible": int(len(shell) >= min_shell),
            "path_in_shell": p, "benign_in_shell": b,
            "gnomad_in_shell": round(shell_w - len(shell) * pc, 1),
            "expected": round(mu, 2),
            "expected_uniform": round(tp * len(shell) / n_res, 2),
            "z": round(float(z), 3),
            "score": round(float(-np.log10(pval)) if pval > 0 else 320.0, 3),
            "fisher": fisher,
        })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("gene")
    ap.add_argument("structure")
    ap.add_argument("--radius", type=float, default=RADIUS)
    ap.add_argument("--background",
                    help="gnomAD per-residue missense TSV from script 05. "
                         "Without it the null is uniform, which overstates "
                         "significance -- see the module docstring.")
    ap.add_argument("--weight", default="n_missense",
                    choices=["n_missense", "ac_sum"],
                    help="background weight: distinct missense alleles "
                         "(default) or summed allele count, which a handful of "
                         "common variants dominates")
    ap.add_argument("--min-plddt", type=float, default=MIN_PLDDT,
                    help="drop residues below this AlphaFold confidence; 0 "
                         "disables. Ignored for experimental structures, whose "
                         "B-factors are not pLDDT.")
    ap.add_argument("--min-shell", type=int, default=MIN_SHELL,
                    help="a residue needs this many neighbours to be scorable")
    ap.add_argument("--loo", action="store_true",
                    help="leave-one-out: exclude a residue's own variants when "
                         "scoring it, so the score is not self-confirming")
    args = ap.parse_args()

    variants = clinvar_missense(args.gene)
    if not variants:
        print(f"no missense variants found for {args.gene}", file=sys.stderr)
        return 1
    residues, n_total, n_dropped = structure_residues(args.structure,
                                                      args.min_plddt)
    struct_aa = {r.get_id()[1]: THREE_TO_ONE[r.get_resname()] for r in residues}

    # Numbering check: does ClinVar's reference AA match the structure's?
    checked = [(p, a) for p, a, _ in variants if p in struct_aa]
    agree = sum(1 for p, a in checked if struct_aa[p] == a)
    identity = agree / len(checked) if checked else 0.0
    print(f"{args.gene}: {len(variants)} missense variants, "
          f"{len(residues)}/{n_total} residues confidently modelled "
          f"({n_dropped} below pLDDT {args.min_plddt:.0f})")
    if n_total and n_dropped / n_total > 0.5:
        print(f"  NOTE: {n_dropped / n_total:.0%} of this protein is "
              f"disordered. Only its ordered core can be tested, and variants "
              f"outside it are dropped below.")
    print(f"  numbering check: {agree}/{len(checked)} reference AAs match "
          f"({identity:.1%})")
    if identity < MIN_IDENTITY:
        print(f"  REFUSING: identity below {MIN_IDENTITY:.0%}. ClinVar and the "
              f"structure are not on the same numbering.", file=sys.stderr)
        return 1

    per_res = defaultdict(lambda: {"P": 0, "B": 0})
    for pos, _, label in variants:
        if pos in struct_aa:
            per_res[pos][label] += 1
    total_p = sum(v["P"] for v in per_res.values())
    total_b = sum(v["B"] for v in per_res.values())
    off = sum(1 for pos, _, label in variants
              if pos not in struct_aa and label == "P")
    print(f"  mapped to ordered core: {total_p} pathogenic, {total_b} benign "
          f"({off} pathogenic fell outside it and are not tested)")
    if total_p < 15:
        print(f"  WARNING: only {total_p} pathogenic variants; ranking will be "
              f"dominated by a handful of positions.")
    if total_b < 10:
        print(f"  note: {total_b} benign missense -- expected for a constrained "
              f"gene; the fisher column is uninformative here, score is not.")

    weights = None
    if args.background:
        weights, bg_identity = load_background(args.background, struct_aa,
                                               args.weight)
        seen = sum(1 for w in weights.values() if w > 0)
        print(f"  background: {args.background.rsplit('/', 1)[-1]} "
              f"({args.weight}), {seen}/{len(struct_aa)} structured residues "
              f"carry population missense")
        print(f"  background numbering check: {bg_identity:.1%}")
        if bg_identity < MIN_IDENTITY:
            print(f"  REFUSING: gnomAD and the structure are not on the same "
                  f"numbering.", file=sys.stderr)
            return 1
    else:
        print("  background: UNIFORM -- p-values overstate significance, "
              "use the ranking only")

    near = neighbourhoods(residues, args.radius)
    rows = score_residues(struct_aa, near, per_res, total_p, total_b,
                          weights=weights, loo=args.loo,
                          min_shell=args.min_shell)
    n_elig = sum(r["eligible"] for r in rows)
    print(f"  eligible residues: {n_elig}/{len(rows)} "
          f"(shell >= {args.min_shell} neighbours)")

    suffix = "_loo" if args.loo else ""
    suffix += "_uniform" if weights is None else "_gnomad"
    dest = f"results/{args.gene}_pm1_spatial{suffix}.tsv"
    cols = ["resnum", "aa", "shell", "eligible", "path_in_shell",
            "benign_in_shell", "gnomad_in_shell", "expected",
            "expected_uniform", "z", "score", "fisher"]
    os.makedirs("results", exist_ok=True)
    with open(dest, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    top = sorted((r for r in rows if r["eligible"]),
                 key=lambda r: -r["score"])[:15]
    print(f"\n  top 15 eligible residues by spatial pathogenic enrichment:")
    print("   " + " ".join(f"{r['aa']}{r['resnum']}" for r in top))
    print(f"  wrote {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
