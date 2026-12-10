"""Step 8: where do ClinVar VUS fall relative to the 3-D hotspots?

Scripts 04 and 07 never look at variants of uncertain significance: the score
is built from Pathogenic/Likely pathogenic missense against the gnomAD
background, and everything else is dropped. That is deliberate -- a VUS cannot
help define a hotspot -- but it also means the score has never been *used* on
the variants curators actually struggle with.

This step uses it. For every gene that script 07 tested, it rebuilds the same
per-residue statistic and the same family-wise hotspot call (residue stat >=
the 95th percentile of the permutation null maximum, read from
results/gene_level_clustering.tsv), then places each ClinVar missense VUS on
the structure. A VUS inside a called hotspot is a **PM1 candidate**: a variant
for which a structure-derived PM1 would be applicable, if a panel adopted it.

Not circular: no VUS, benign or conflicting variant contributes to the score,
so their placement is an out-of-sample use of it.

Sanity check, because a hotspot call means nothing if everything lands in it.
For each gene the script also reports the share of
  - benign/likely benign missense in the hotspot (never used in the score;
    the closest thing to a negative control, though there are very few), and
  - gnomAD population missense alleles in the hotspot (the background itself;
    a baseline for "how much of the protein is hotspot").
The pathogenic share is reported too but is circular by construction -- the
hotspot was called from those variants -- so it is an upper reference, not
evidence.

What this is not. It does not reclassify anything. PM1 is one Moderate
criterion; on its own it never moves a VUS to Likely pathogenic, and for the
genes where a VCEP switched PM1 off, a lab following that specification would
not apply it at all. The output says how many VUS that decision touches.

Usage:
    .venv/bin/python scripts/08_vus_overlay.py
    .venv/bin/python scripts/08_vus_overlay.py --genes MSH2 MLH1 PTEN
"""

import argparse
import gzip
import importlib.util
import os
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GENE_RESULTS = "results/gene_level_clustering.tsv"
OUT_VARIANTS = "results/vus_hotspot_overlay.tsv"
OUT_SUMMARY = "results/vus_hotspot_summary.tsv"

VUS = {"Uncertain significance"}
CONFLICTING = {"Conflicting classifications of pathogenicity",
               "Conflicting interpretations of pathogenicity"}

# The panel's stated basis for switching PM1 off, from notes/04.
PANEL_CLASS = {
    **{g: "A_no_hotspot_claimed" for g in
       ["MSH2", "MLH1", "MSH6", "PMS2", "DNM2", "MTM1", "DCLRE1C",
        "SCN1B", "ACTC1", "MYL2"]},
    **{g: "B_routed_elsewhere" for g in ["BRCA1", "TPM1"]},
    **{g: "C_no_reason" for g in
       ["CAPN3", "GAMT", "GATM", "CDH1", "SLC6A8", "CEP290", "PPP1CB"]},
    "PTEN": "control_PM1_enabled",
}


def _load(name, filename):
    path = os.path.join(HERE, filename)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


step4 = _load("step4", "04_pm1_spatial.py")
step7 = _load("step7", "07_gene_level_test.py")


def clinvar_other_missense(gene):
    """VUS and conflicting missense for one gene: [(resnum, ref, alt, label, name, vid, review)].

    Same parsing and deduplication rules as step4.clinvar_missense, so the
    numbering check means the same thing here.
    """
    out, seen = [], set()
    with gzip.open(step4.CLINVAR, "rt", errors="replace") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= idx["GeneSymbol"] or parts[idx["GeneSymbol"]] != gene:
                continue
            if parts[idx["Assembly"]] not in ("GRCh38", ""):
                continue
            sig = parts[idx["ClinicalSignificance"]]
            label = "VUS" if sig in VUS else "conflicting" if sig in CONFLICTING else None
            if label is None:
                continue
            m = step4.MISSENSE.search(parts[idx["Name"]])
            if not m:
                continue
            ref3, pos, alt3 = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
            if ref3 not in step4.THREE_TO_ONE or alt3 not in step4.THREE_TO_ONE:
                continue
            vid = parts[idx["VariationID"]]
            key = (vid, pos, alt3)
            if key in seen:
                continue
            seen.add(key)
            out.append((pos, step4.THREE_TO_ONE[ref3], step4.THREE_TO_ONE[alt3],
                        label, f"p.{m.group(1)}{pos}{m.group(3)}", vid,
                        parts[idx["ReviewStatus"]]))
    return out


def gene_thresholds():
    """gene -> null_95th for every gene script 07 tested."""
    out = {}
    with open(GENE_RESULTS) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[idx["status"]] == "tested":
                out[parts[idx["gene"]]] = (float(parts[idx["null_95th"]]),
                                           float(parts[idx["q_bh"]]),
                                           parts[idx["called_region"]])
    return out


def residue_stats(gene, pdb, radius, min_plddt, min_shell):
    """Rebuild script 07's per-residue statistic. Returns a dict of everything needed."""
    known = step4.clinvar_missense(gene)
    residues, _, _ = step4.structure_residues(pdb, min_plddt)
    struct_aa = {r.get_id()[1]: step4.THREE_TO_ONE[r.get_resname()] for r in residues}
    per_res = {r: {"P": 0, "B": 0} for r in struct_aa}
    for pos, _, label in known:
        if pos in struct_aa:
            per_res[pos][label] += 1
    weights, _ = step4.load_background(step7.BACKGROUND % gene, struct_aa)
    near = step4.neighbourhoods(residues, radius)
    resnums = sorted(struct_aa)
    M = step7.shell_matrix(resnums, near)
    eligible = np.array([len(near[r]) >= min_shell for r in resnums])
    w = np.array([weights[r] + step4.PSEUDOCOUNT for r in resnums], dtype=np.float64)
    counts = np.array([per_res[r]["P"] for r in resnums], dtype=np.float32)
    probs = w / w.sum()
    shell_frac = np.clip(M @ probs, 1e-12, 1.0 - 1e-12)
    shell_counts = M @ counts
    stat = step7.enrichment(shell_counts, int(counts.sum()), shell_frac, eligible)
    # Leave-one-out: score each residue without its own pathogenic variants
    # (they sit in its own shell and in the total). This is the fair version of
    # "is a pathogenic variant in the hotspot", since the full-data call was
    # made from those very variants.
    total = counts.sum()
    from scipy.stats import binom
    loo = -binom.logsf(shell_counts - counts - 1, (total - counts).astype(int), shell_frac)
    loo = np.where(np.isfinite(loo), loo, 0.0)
    loo = np.where(eligible, loo, -np.inf)
    return {
        "struct_aa": struct_aa, "resnums": resnums, "stat": dict(zip(resnums, stat)),
        "stat_loo": dict(zip(resnums, loo)),
        "eligible": dict(zip(resnums, eligible)), "per_res": per_res,
        "gnomad": weights,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", nargs="*", help="default: every gene script 07 tested")
    ap.add_argument("--radius", type=float, default=step4.RADIUS)
    ap.add_argument("--min-plddt", type=float, default=step4.MIN_PLDDT)
    ap.add_argument("--min-shell", type=int, default=step4.MIN_SHELL)
    args = ap.parse_args()

    manifest = {}
    with open(step7.MANIFEST) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            manifest[parts[idx["gene"]]] = parts[idx["pdb"]]

    thresholds = gene_thresholds()
    genes = args.genes or sorted(thresholds)

    variant_rows, summary_rows = [], []
    for gene in genes:
        if gene not in thresholds:
            print(f"{gene:8s} skipped: not tested by script 07")
            continue
        null95, q, region = thresholds[gene]
        rs = residue_stats(gene, manifest[gene], args.radius, args.min_plddt,
                           args.min_shell)
        struct_aa, stat, elig = rs["struct_aa"], rs["stat"], rs["eligible"]
        hot = {r for r in rs["resnums"] if elig[r] and stat[r] >= null95}

        # Percentile of each eligible residue's score within the gene (1.0 = top).
        elig_scores = np.array(sorted(stat[r] for r in rs["resnums"] if elig[r]))

        def pct(r):
            if not elig[r]:
                return ""
            return round(float(np.searchsorted(elig_scores, stat[r], side="right")
                               / len(elig_scores)), 3)

        others = clinvar_other_missense(gene)
        checked = [(p, a) for p, a, *_ in others if p in struct_aa]
        identity = (sum(1 for p, a in checked if struct_aa[p] == a) / len(checked)
                    if checked else 0.0)
        if checked and identity < step4.MIN_IDENTITY:
            print(f"{gene:8s} skipped: VUS numbering identity {identity:.0%}")
            continue

        counts = defaultdict(lambda: {"total": 0, "core": 0, "hot": 0})
        for pos, ref, alt, label, name, vid, review in others:
            c = counts[label]
            c["total"] += 1
            if pos not in struct_aa or struct_aa[pos] != ref:
                continue
            c["core"] += 1
            in_hot = pos in hot
            c["hot"] += int(in_hot)
            variant_rows.append({
                "gene": gene, "panel_class": PANEL_CLASS.get(gene, ""),
                "variant": name, "variation_id": vid, "clinvar_label": label,
                "review_status": review, "resnum": pos,
                "eligible": int(elig[pos]),
                "residue_stat": round(float(stat[pos]), 2) if elig[pos] else "",
                "gene_threshold": null95, "residue_percentile": pct(pos),
                "in_hotspot": int(in_hot),
            })

        # Reference shares in the hotspot.
        p_tot = sum(v["P"] for v in rs["per_res"].values())
        b_tot = sum(v["B"] for v in rs["per_res"].values())
        p_hot = sum(rs["per_res"][r]["P"] for r in hot)
        p_hot_loo = sum(rs["per_res"][r]["P"] for r in rs["resnums"]
                        if elig[r] and rs["stat_loo"][r] >= null95)
        b_hot = sum(rs["per_res"][r]["B"] for r in hot)
        g_tot = sum(rs["gnomad"].values())
        g_hot = sum(rs["gnomad"][r] for r in hot)
        n_elig = int(sum(elig.values()))

        def share(a, b):
            return round(a / b, 3) if b else ""

        row = {
            "gene": gene, "panel_class": PANEL_CLASS.get(gene, ""), "q_bh": q,
            "ordered_residues": len(struct_aa), "hotspot_residues": len(hot),
            "hotspot_frac_of_eligible": share(len(hot), n_elig),
            "vus_total": counts["VUS"]["total"], "vus_in_core": counts["VUS"]["core"],
            "vus_in_hotspot": counts["VUS"]["hot"],
            "vus_hot_share": share(counts["VUS"]["hot"], counts["VUS"]["core"]),
            "conflicting_in_core": counts["conflicting"]["core"],
            "conflicting_in_hotspot": counts["conflicting"]["hot"],
            "conflicting_hot_share": share(counts["conflicting"]["hot"],
                                           counts["conflicting"]["core"]),
            "pathogenic_hot_share": share(p_hot, p_tot),
            "pathogenic_in_core": p_tot, "pathogenic_in_hotspot_loo": p_hot_loo,
            "pathogenic_hot_share_loo": share(p_hot_loo, p_tot),
            "benign_in_core": b_tot, "benign_in_hotspot": b_hot,
            "benign_hot_share": share(b_hot, b_tot),
            "gnomad_hot_share": share(g_hot, g_tot),
            "vus_identity": round(identity, 3),
        }
        summary_rows.append(row)
        print(f"{gene:8s} hotspot {len(hot):3d} res | VUS {row['vus_in_hotspot']:4d}/"
              f"{row['vus_in_core']:<4d} in hotspot ({row['vus_hot_share'] or 0:.0%}) | "
              f"conflicting {row['conflicting_in_hotspot']}/{row['conflicting_in_core']} | "
              f"path {row['pathogenic_hot_share'] or 0:.0%}  "
              f"benign {b_hot}/{b_tot}  gnomAD {row['gnomad_hot_share'] or 0:.0%}")

    os.makedirs("results", exist_ok=True)
    for dest, rows in ((OUT_VARIANTS, variant_rows), (OUT_SUMMARY, summary_rows)):
        if not rows:
            continue
        cols = list(rows[0])
        with open(dest, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {dest} ({len(rows)} rows)")

    # Pooled sanity check across genes that have a hotspot.
    with_hot = [r for r in summary_rows if r["hotspot_residues"]]
    if with_hot:
        tot = lambda k: sum(r[k] for r in with_hot)
        print(f"\npooled over {len(with_hot)} genes with a called hotspot:")
        print(f"  VUS in hotspot:          {tot('vus_in_hotspot')}/{tot('vus_in_core')}"
              f" ({tot('vus_in_hotspot') / max(tot('vus_in_core'), 1):.1%})")
        print(f"  conflicting in hotspot:  {tot('conflicting_in_hotspot')}/"
              f"{tot('conflicting_in_core')}"
              f" ({tot('conflicting_in_hotspot') / max(tot('conflicting_in_core'), 1):.1%})")
        print(f"  benign in hotspot:       {tot('benign_in_hotspot')}/{tot('benign_in_core')}"
              f" ({tot('benign_in_hotspot') / max(tot('benign_in_core'), 1):.1%})"
              f"  <- never used in the score")
        p_loo = tot('pathogenic_in_hotspot_loo') / max(tot('pathogenic_in_core'), 1)
        b_rate = tot('benign_in_hotspot') / max(tot('benign_in_core'), 1)
        print(f"  pathogenic in hotspot, leave-one-out: "
              f"{tot('pathogenic_in_hotspot_loo')}/{tot('pathogenic_in_core')} ({p_loo:.1%})")
        if b_rate:
            print(f"  crude likelihood ratio (pathogenic LOO / benign): {p_loo / b_rate:.1f}"
                  f"  -- pooled, unweighted; a first look, not a calibration")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
