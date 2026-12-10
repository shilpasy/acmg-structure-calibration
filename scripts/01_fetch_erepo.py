"""Step 1: pull ClinGen Evidence Repository expert classifications, gene by gene.

Why this exists. ERepo is the only public source of *per-criterion* ACMG calls
made by expert panels: each variant carries its evidence codes with a Met /
Not Met status, including strength modifiers like PP4_Moderate. ClinVar gives
the final classification but not the reasoning, so ERepo is the ground truth
for any question about how a criterion is actually applied.

TRAP, found the hard way: the API **substring-matches** the `gene` parameter
and says nothing about it. ?gene=NF1 returns HNF1A, ?gene=CP returns MECP2,
?gene=PC returns APC, ?gene=CTC1 returns ACTC1. Filing results under the
queried symbol therefore both mislabels them and double-counts the true gene,
which is fetched under its own query as well. Every record is checked against
its own `gene.label` and dropped if it does not match.

KNOWN LIMITATION, stated up front: the API hard-caps every response at 25
records. limit, size, rows, per_page, max and pageSize are all ignored above
25, and offset / start / skip / from / page are ignored entirely -- each
returns the same first record. So there is no global pagination. Querying one
gene at a time partitions the data correctly, but any gene with more than 25
curated variants is SILENTLY TRUNCATED. Every such gene is flagged in the
output as `maybe_truncated`, and totals must not be read as complete counts
until that is resolved.

Usage:
    python3 scripts/01_fetch_erepo.py
"""

import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://erepo.clinicalgenome.org/evrepo/api/classifications"
GENE_LIST = "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
CACHE_DIR = "data/erepo_cache"
OUT = "data/erepo_criteria.tsv"
PAGE_CAP = 25  # the API's hard ceiling; see module docstring
PAUSE = 0.34   # be a polite client; ClinGen publishes no documented rate limit


def fetch(url: str, tries: int = 3) -> bytes:
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as fh:
                return fh.read()
        except (urllib.error.URLError, TimeoutError) as e:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
            print(f"    retry {attempt + 1} after {type(e).__name__}")
    raise RuntimeError("unreachable")


def gene_symbols() -> list[str]:
    """ClinGen's curated gene list, cached locally."""
    path = os.path.join(CACHE_DIR, "_gene_list.tsv")
    if not os.path.exists(path):
        print("Downloading ClinGen gene curation list")
        with open(path, "wb") as fh:
            fh.write(fetch(GENE_LIST))
    genes = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            genes.append(line.split("\t")[0].strip())
    return sorted(set(genes))


def gene_records(gene: str) -> list[dict]:
    """ERepo interpretations for one gene, cached as raw JSON."""
    path = os.path.join(CACHE_DIR, f"{gene}.json")
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh).get("variantInterpretations", [])
    raw = fetch(f"{API}?gene={urllib.parse.quote(gene)}&limit={PAGE_CAP}")
    with open(path, "wb") as fh:
        fh.write(raw)
    time.sleep(PAUSE)
    return json.loads(raw).get("variantInterpretations", [])


def rows_for(rec: dict, gene: str, truncated: bool):
    """One row per (variant, evidence code). Variants with no codes are kept.

    Callers must pass the gene they queried; records whose own label differs
    are skipped. See `gene_records` for why.
    """
    # The API substring-matches `gene`, so ?gene=NF1 also returns HNF1A,
    # ?gene=CP returns MECP2 and ?gene=PC returns APC. Trusting the queried
    # symbol would file those under the wrong gene AND double-count them,
    # since the true gene is fetched under its own query too. Drop them here.
    if (rec.get("gene") or {}).get("label") != gene:
        return
    condition = (rec.get("condition") or {}).get("label", "")
    caid = rec.get("caid", "")
    variation_id = rec.get("variationId", "")
    # The first HGVS entry is the submitted transcript-level description.
    hgvs = (rec.get("hgvs") or [""])[0]
    for guideline in rec.get("guidelines") or []:
        # The gene-specific rule specification, which is what redefines PM1
        # (and others) per gene. Central to this project, so keep it.
        cspec = guideline.get("cspecId", "")
        for agent in guideline.get("agents") or []:
            panel = agent.get("affiliation", "")
            # Panels differ in where they put the classification: PAH records
            # carry agent.outcome, TP53 records carry only guideline.outcome.
            # Reading the agent level alone silently drops the label for whole
            # panels, so fall back rather than trusting one location.
            outcome = (
                (agent.get("outcome") or {}).get("label")
                or (guideline.get("outcome") or {}).get("label")
                or ""
            )
            codes = agent.get("evidenceCodes") or []
            if not codes:
                yield [gene, caid, variation_id, hgvs, condition, panel, cspec,
                       outcome, "", "", "", str(truncated).lower()]
                continue
            for code in codes:
                label = code.get("label", "")
                # PM1_Supporting -> base PM1, so criteria can be grouped by rule.
                base = label.split("_")[0]
                yield [gene, caid, variation_id, hgvs, condition, panel, cspec,
                       outcome, base, label, code.get("status", ""),
                       str(truncated).lower()]


def main() -> int:
    os.makedirs(CACHE_DIR, exist_ok=True)
    genes = gene_symbols()
    print(f"{len(genes)} genes in the ClinGen curation list\n")

    header = ["gene", "caid", "variation_id", "hgvs", "condition", "panel",
              "cspec_id", "outcome", "criterion", "criterion_full", "status",
              "maybe_truncated"]
    n_rows = n_with_data = n_truncated = n_spill = 0

    with open(OUT, "w") as out:
        out.write("\t".join(header) + "\n")
        for i, gene in enumerate(genes, 1):
            try:
                recs = gene_records(gene)
            except Exception as e:  # noqa: BLE001 - report and keep going
                print(f"[{i}/{len(genes)}] {gene}: FAILED {type(e).__name__}: {e}")
                continue
            if not recs:
                continue
            # Substring matches belong to other genes; count only our own.
            matched = [r for r in recs
                       if (r.get("gene") or {}).get("label") == gene]
            spill = len(recs) - len(matched)
            if spill:
                n_spill += spill
            if not matched:
                print(f"[{i}/{len(genes)}] {gene}: 0 own records "
                      f"({spill} substring matches for other genes)")
                continue
            # Truncation is a property of the raw response, not the match set.
            truncated = len(recs) >= PAGE_CAP
            n_with_data += 1
            n_truncated += truncated
            for rec in matched:
                for row in rows_for(rec, gene, truncated):
                    out.write("\t".join(row) + "\n")
                    n_rows += 1
            flag = "  TRUNCATED" if truncated else ""
            note = f"  (+{spill} dropped)" if spill else ""
            print(f"[{i}/{len(genes)}] {gene}: {len(matched)} variants{flag}{note}")

    print(f"\nWrote {OUT}")
    print(f"  {n_rows} rows over {n_with_data} genes with expert curations")
    print(f"  {n_spill} records dropped as substring matches for other genes")
    print(f"  {n_truncated} genes hit the {PAGE_CAP}-record cap and are incomplete")
    if n_truncated:
        print("  Totals are LOWER BOUNDS until the cap is worked around.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
