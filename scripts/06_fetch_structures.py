"""Step 6: resolve genes to UniProt accessions and pull AlphaFold models.

The spatial PM1 test needs one structure per gene, on numbering that matches
ClinVar's and gnomAD's protein positions. Two things make that less automatic
than it sounds.

First, AlphaFold DB does not model everything. Human entries longer than ~2700
residues are absent: ATM (3056 aa) and BRCA2 (3418 aa) return zero predictions,
not an error. Those genes cannot be scored from AFDB at all, and pretending
otherwise would quietly shrink the test set without saying so, so this writes
them to the manifest with `status=no_model` and they stay visible.

Second, the AlphaFold model follows the UniProt canonical isoform while ClinVar
and gnomAD follow MANE Select RefSeq. These usually agree and sometimes do not.
Nothing here can fix a disagreement; script 04 checks reference amino acids
against the structure and refuses to score below 90% agreement, which is where
such a mismatch surfaces.

Output: data/structures/<ACC>.pdb plus data/structures/_manifest.tsv, which is
what the batch test (script 07) iterates over.

Usage:
    .venv/bin/python scripts/06_fetch_structures.py --genes data/pm1_disabled_genes.txt PTEN
"""

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/%s"
OUT_DIR = "data/structures"
MANIFEST = os.path.join(OUT_DIR, "_manifest.tsv")
# The AlphaFold file host rejects the default urllib/curl agent with 403.
UA = "Mozilla/5.0 (acmg-structure-calibration; research)"
PAUSE = 0.5


def get(url: str, attempts: int = 3, binary: bool = False):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for i in range(attempts):
        try:
            with urllib.request.urlopen(req, timeout=120) as fh:
                raw = fh.read()
            return raw if binary else raw.decode()
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            if i == attempts - 1:
                raise
        except (urllib.error.URLError, TimeoutError):
            if i == attempts - 1:
                raise
        time.sleep(1.5 * (i + 1))
    return None


def uniprot_accession(gene: str):
    """(accession, length) for the reviewed human entry, or (None, None).

    `gene_exact` matters: a plain gene query matches synonyms and would return
    the wrong protein for symbols that are another gene's alias. Where several
    reviewed entries match, the first is taken and the rest are reported --
    silently picking one is how the wrong isoform gets into a result table.
    """
    query = f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true"
    url = (f"{UNIPROT}?query={urllib.parse.quote(query)}"
           f"&fields=accession,length,gene_primary&format=tsv&size=10")
    text = get(url)
    if not text:
        return None, None
    lines = [ln for ln in text.strip().split("\n")[1:] if ln.strip()]
    if not lines:
        return None, None
    if len(lines) > 1:
        others = ", ".join(ln.split("\t")[0] for ln in lines[1:])
        print(f"  {gene}: {len(lines)} reviewed entries, using the first "
              f"(also: {others})", file=sys.stderr)
    parts = lines[0].split("\t")
    return parts[0], int(parts[1])


def alphafold_pdb(acc: str):
    """(pdb_url, version) for the accession, or (None, None) if unmodelled."""
    text = get(AFDB_API % acc)
    if not text:
        return None, None
    entries = json.loads(text)
    if not entries:
        return None, None
    entry = entries[0]
    return entry.get("pdbUrl"), entry.get("latestVersion")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--genes", dest="gene_file")
    args = ap.parse_args()

    genes = list(args.genes)
    if args.gene_file:
        with open(args.gene_file) as fh:
            for line in fh:
                symbol = line.split("#", 1)[0].strip()
                if symbol:
                    genes.append(symbol)
    genes = sorted(dict.fromkeys(genes))
    if not genes:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 1

    os.makedirs(OUT_DIR, exist_ok=True)
    rows, missing = [], []
    for gene in genes:
        acc, length = uniprot_accession(gene)
        if not acc:
            print(f"{gene:8s} no reviewed human UniProt entry")
            rows.append([gene, "", "", "", "no_uniprot", ""])
            missing.append(gene)
            continue
        dest = os.path.join(OUT_DIR, f"{acc}.pdb")
        if os.path.exists(dest):
            rows.append([gene, acc, str(length), dest, "cached", ""])
            print(f"{gene:8s} {acc} {length:5d} aa  [cached]")
            continue
        url, version = alphafold_pdb(acc)
        if not url:
            # Expected for very long chains; AFDB answers 200 with an empty list.
            print(f"{gene:8s} {acc} {length:5d} aa  NO AlphaFold model "
                  f"({'too long for AFDB' if length > 2700 else 'absent'})")
            rows.append([gene, acc, str(length), "", "no_model", ""])
            missing.append(gene)
            time.sleep(PAUSE)
            continue
        body = get(url, binary=True)
        if not body:
            print(f"{gene:8s} {acc} download failed: {url}", file=sys.stderr)
            rows.append([gene, acc, str(length), "", "download_failed", str(version)])
            missing.append(gene)
            continue
        with open(dest, "wb") as fh:
            fh.write(body)
        rows.append([gene, acc, str(length), dest, "ok", str(version)])
        print(f"{gene:8s} {acc} {length:5d} aa  v{version}  -> {dest}")
        time.sleep(PAUSE)

    with open(MANIFEST, "w") as fh:
        fh.write("gene\taccession\tlength\tpdb\tstatus\taf_version\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    usable = sum(1 for r in rows if r[4] in ("ok", "cached"))
    print(f"\n{usable}/{len(genes)} genes have a structure; wrote {MANIFEST}")
    if missing:
        print(f"no structure: {', '.join(missing)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
