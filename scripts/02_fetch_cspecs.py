"""Step 2: pull the gene-specific rule specifications and extract their criteria.

Why this exists. `01_fetch_erepo.py` showed that 37% of genes never have a
structural criterion applied. That could mean two very different things: the
panel considered PM1 and judged it unmet for every variant, or the panel
switched PM1 off for the gene entirely. Only the rule specification
distinguishes them, and it is the difference between "the evidence was absent"
and "the question was never asked".

Each ERepo interpretation carries a `cspecId` pointing at
cspec.genome.network. That document's `data.ld.CriteriaCode` holds one entry
per ACMG code *as that panel redefined it for that gene*, with:

    applicability        "Not applicable" when the panel disabled the rule
    defaultStrength      the strength the panel assigns, e.g. Pathogenic Moderate
    additionalComments   the panel's stated justification
    originalACMGSummary  the generic 2015 ACMG wording, for comparison

Worked example, ACTC1 / Cardiomyopathy VCEP: PM1 applicability is
"Not applicable", justified as "there is insufficient evidence for regional
enrichment of rare missense variants." That is a *cohort-frequency* reason for
disabling a *structural* criterion, which is the gap this project targets.

Usage:
    python3 scripts/02_fetch_cspecs.py
"""

import csv
import json
import os
import time
import urllib.error
import urllib.request

IN = "data/erepo_criteria.tsv"
CACHE_DIR = "data/cspec_cache"
OUT = "data/cspec_criteria.tsv"
PAUSE = 0.34

# The criteria this project is about. PM1 is the structural one; PP2 and BP1
# are the other two that depend on where in the protein a variant falls.
STRUCTURAL = {"PM1", "PP2", "BP1"}


def fetch(url: str, tries: int = 3) -> bytes:
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as fh:
                return fh.read()
        except (urllib.error.URLError, TimeoutError):
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def spec_ids() -> dict[str, set[str]]:
    """cspec URL -> the genes seen using it, from the ERepo corpus."""
    out: dict[str, set[str]] = {}
    with open(IN) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            url = row.get("cspec_id") or ""
            if url:
                out.setdefault(url, set()).add(row["gene"])
    return out


def spec_doc(url: str) -> dict:
    """Fetch one specification, cached by its numeric id."""
    ident = url.rstrip("/").rsplit("/", 1)[-1]
    path = os.path.join(CACHE_DIR, f"{ident}.json")
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    raw = fetch(url)
    with open(path, "wb") as fh:
        fh.write(raw)
    time.sleep(PAUSE)
    return json.loads(raw)


def clean(value) -> str:
    """Flatten to a single TSV-safe cell."""
    if isinstance(value, (list, dict)):
        value = json.dumps(value, separators=(",", ":"))
    return str(value or "").replace("\t", " ").replace("\n", " ").strip()


def main() -> int:
    os.makedirs(CACHE_DIR, exist_ok=True)
    specs = spec_ids()
    print(f"{len(specs)} distinct rule specifications referenced by the corpus\n")

    header = ["spec_id", "panel_title", "spec_version", "criterion", "gene",
              "applicability", "base_strength", "default_strength",
              "evidence_category", "additional_comments", "original_acmg"]
    n_rows = 0
    disabled = applicable = 0

    with open(OUT, "w") as out:
        out.write("\t".join(header) + "\n")
        for i, (url, genes) in enumerate(sorted(specs.items()), 1):
            try:
                doc = spec_doc(url)
            except Exception as e:  # noqa: BLE001 - report and keep going
                print(f"[{i}/{len(specs)}] FAILED {url}: {type(e).__name__}: {e}")
                continue
            data = doc.get("data", {})
            content = data.get("entContent", {})
            title = content.get("title") or content.get("shortTitle") or ""
            version = content.get("version", "")
            spec_id = data.get("entId", "")

            codes = (data.get("ld") or {}).get("CriteriaCode") or []
            hits = 0
            for code in codes:
                ec = code.get("entContent") or {}
                label = ec.get("label", "")
                if label not in STRUCTURAL:
                    continue
                hits += 1
                applic = clean(ec.get("applicability"))
                if applic.lower().startswith("not applicable"):
                    disabled += 1
                else:
                    applicable += 1
                out.write("\t".join([
                    clean(spec_id), clean(title), clean(version), clean(label),
                    clean(ec.get("gene")), applic,
                    clean(ec.get("baseStrength")), clean(ec.get("defaultStrength")),
                    clean(ec.get("evidenceCategory")),
                    clean(ec.get("additionalComments")),
                    clean(ec.get("originalACMGSummary")),
                ]) + "\n")
                n_rows += 1
            print(f"[{i}/{len(specs)}] {spec_id or '?':8s} {title[:52]:52s} "
                  f"{hits} structural codes  genes={sorted(genes)[:3]}")

    print(f"\nWrote {OUT}")
    print(f"  {n_rows} structural criterion definitions")
    print(f"  applicable: {applicable}   explicitly disabled: {disabled}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
