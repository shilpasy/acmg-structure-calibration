"""Step 5: per-residue population missense background from gnomAD.

Why this exists. Script 04 scores a residue by asking whether pathogenic
missense concentrates in its 10 A neighbourhood *beyond a uniform spread*. That
null is wrong in a known direction. Missense variants are not uniform along a
gene even without functional constraint: mutation rate varies, CpG
dinucleotides most of all, and clinical ascertainment follows which exons get
sequenced. A uniform null therefore overstates significance everywhere the
underlying mutability is high.

The fix is an empirical background. gnomAD missense variation is what the
population tolerates, and its density along the protein already absorbs both
mutational opportunity and tolerance. Using it as the expected distribution
turns the test from "is this shell denser than chance" into "is the pathogenic
burden here denser than the *tolerated* burden here", which is much closer to
the question PM1 actually asks.

State the conflation plainly: gnomAD density mixes mutability with selective
tolerance and cannot separate them. A critical domain is depleted of population
variation, so using gnomAD as the denominator *amplifies* the signal there
rather than merely correcting mutation rate. For PM1 that is defensible --
depletion of tolerated variation in a domain is itself evidence of criticality,
which is what regional-constraint scores are built on -- but it means a
significant result cannot be read as "mutation-rate corrected" alone.

Transcript numbering is the trap here. A gene-level gnomAD query returns each
variant annotated against whichever transcript gave the most severe consequence,
so one response mixes several numbering systems: MYL2's 293 missense records
span three transcripts (198 / 79 / 16). Protein positions from the alternate
transcripts refer to different residues and would quietly corrupt the
background. So this resolves the MANE Select transcript and queries *that
transcript*, which returns only variants annotated against it.

Usage:
    .venv/bin/python scripts/05_gnomad_background.py MYL2 ACTC1 TPM1
    .venv/bin/python scripts/05_gnomad_background.py --genes data/pm1_disabled_genes.txt
"""

import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

API = "https://gnomad.broadinstitute.org/api"
DATASET = "gnomad_r4"
CACHE_DIR = "data/gnomad_cache"
OUT_DIR = "data/gnomad"
PAUSE = 7.0  # the public API allows ~10 requests/minute; stay under it
UA = "Mozilla/5.0 (acmg-structure-calibration; research)"

HGVSP = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E",
    "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

GENE_QUERY = """
  %(alias)s: gene(gene_symbol: "%(gene)s", reference_genome: GRCh38) {
    gene_id
    canonical_transcript_id
    mane_select_transcript { ensembl_id refseq_id }
  }"""

TRANSCRIPT_QUERY = """{
  transcript(transcript_id: "%(tid)s", reference_genome: GRCh38) {
    transcript_id
    variants(dataset: %(dataset)s) {
      variant_id
      hgvsp
      consequence
      flags
      exome { ac an filters }
      genome { ac an filters }
    }
  }
}"""


def post(query: str, attempts: int = 4):
    body = json.dumps({"query": query}).encode()
    req = urllib.request.Request(
        API, data=body,
        headers={"Content-Type": "application/json", "User-Agent": UA},
    )
    for i in range(attempts):
        try:
            with urllib.request.urlopen(req, timeout=180) as fh:
                payload = json.loads(fh.read().decode())
            break
        except (urllib.error.URLError, TimeoutError) as exc:
            if i == attempts - 1:
                raise SystemExit(f"gnomAD API failed after {attempts} tries: {exc}")
            time.sleep(PAUSE * (i + 2))
    # GraphQL answers 200 with an `errors` block, so this must be checked
    # explicitly rather than relying on the HTTP status.
    if payload.get("errors"):
        msgs = "; ".join(e.get("message", "?") for e in payload["errors"])
        if not payload.get("data"):
            raise SystemExit(f"gnomAD API error: {msgs}")
        print(f"  partial response: {msgs}", file=sys.stderr)
    return payload.get("data") or {}


def resolve_transcripts(genes):
    """gene symbol -> (transcript_id, refseq_id). MANE Select where it exists.

    Batched with GraphQL aliases: one request covers ten genes, which keeps
    this inside the rate limit instead of spending a request per gene.
    """
    out = {}
    for start in range(0, len(genes), 10):
        batch = genes[start:start + 10]
        query = "{" + "".join(
            GENE_QUERY % {"alias": f"g{i}", "gene": g}
            for i, g in enumerate(batch)
        ) + "\n}"
        data = post(query)
        for i, gene in enumerate(batch):
            rec = data.get(f"g{i}")
            if not rec:
                print(f"  {gene}: not found in gnomAD", file=sys.stderr)
                continue
            mane = rec.get("mane_select_transcript") or {}
            tid = mane.get("ensembl_id") or rec.get("canonical_transcript_id")
            if not tid:
                print(f"  {gene}: no transcript", file=sys.stderr)
                continue
            if not mane.get("ensembl_id"):
                # Worth knowing: without MANE, the transcript may not be the
                # one ClinVar's protein HGVS or the UniProt structure follow.
                print(f"  {gene}: no MANE Select, using canonical {tid}")
            out[gene] = (tid, mane.get("refseq_id") or "")
        if start + 10 < len(genes):
            time.sleep(PAUSE)
    return out


def fetch_transcript(gene: str, tid: str):
    path = os.path.join(CACHE_DIR, f"{gene}_{tid}.json")
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh), True
    data = post(TRANSCRIPT_QUERY % {"tid": tid, "dataset": DATASET})
    rec = data.get("transcript")
    if rec is None:
        raise SystemExit(f"{gene}: transcript {tid} returned no data")
    with open(path, "w") as fh:
        json.dump(rec, fh)
    return rec, False


def observed_ac(variant):
    """Allele count across exome and genome, PASS calls only.

    A variant present in gnomAD's table with ac 0 was called in some samples
    and seen in none; it carries no information about tolerated variation, so
    it must not count towards the background. Likewise non-PASS calls.
    """
    total = 0
    for key in ("exome", "genome"):
        sub = variant.get(key)
        if not sub:
            continue
        if sub.get("filters"):
            continue
        total += sub.get("ac") or 0
    return total


def per_residue(gene: str, record):
    """(rows, stats) -- one row per residue with at least one missense allele."""
    counts = defaultdict(lambda: {"n": 0, "ac": 0, "aa": ""})
    stats = {"missense": 0, "unparsed": 0, "zero_ac": 0, "kept": 0}
    for v in record["variants"]:
        if v.get("consequence") != "missense_variant":
            continue
        stats["missense"] += 1
        m = HGVSP.match(v.get("hgvsp") or "")
        if not m:
            stats["unparsed"] += 1
            continue
        ref3, pos, alt3 = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
        if ref3 not in THREE_TO_ONE or alt3 not in THREE_TO_ONE:
            stats["unparsed"] += 1
            continue
        ac = observed_ac(v)
        if ac <= 0:
            stats["zero_ac"] += 1
            continue
        stats["kept"] += 1
        slot = counts[pos]
        slot["n"] += 1
        slot["ac"] += ac
        slot["aa"] = THREE_TO_ONE[ref3]
    rows = [{"resnum": p, "aa": c["aa"], "n_missense": c["n"], "ac_sum": c["ac"]}
            for p, c in sorted(counts.items())]
    return rows, stats


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--genes", dest="gene_file",
                    help="file with one gene symbol per line")
    args = ap.parse_args()

    genes = list(args.genes)
    if args.gene_file:
        with open(args.gene_file) as fh:
            for line in fh:
                # Lines carry a trailing "\t# panel name"; keep the symbol only.
                symbol = line.split("#", 1)[0].strip()
                if symbol:
                    genes.append(symbol)
    genes = sorted(dict.fromkeys(genes))
    if not genes:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 1

    os.makedirs(CACHE_DIR, exist_ok=True)
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"resolving transcripts for {len(genes)} genes")
    transcripts = resolve_transcripts(genes)

    summary = []
    for gene in genes:
        if gene not in transcripts:
            continue
        tid, refseq = transcripts[gene]
        record, cached = fetch_transcript(gene, tid)
        rows, stats = per_residue(gene, record)
        dest = os.path.join(OUT_DIR, f"{gene}_missense.tsv")
        cols = ["resnum", "aa", "n_missense", "ac_sum"]
        with open(dest, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"{gene:8s} {tid} {refseq:14s} "
              f"{stats['kept']:5d} missense alleles over {len(rows):4d} residues "
              f"(dropped {stats['zero_ac']} ac=0, {stats['unparsed']} unparsed)"
              f"{'  [cached]' if cached else ''}")
        summary.append((gene, tid, refseq, stats["kept"], len(rows)))
        if not cached:
            time.sleep(PAUSE)

    with open(os.path.join(OUT_DIR, "_summary.tsv"), "w") as fh:
        fh.write("gene\ttranscript\trefseq\tmissense_alleles\tresidues\n")
        for row in summary:
            fh.write("\t".join(str(x) for x in row) + "\n")
    print(f"\nwrote {len(summary)} backgrounds to {OUT_DIR}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
