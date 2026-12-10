"""s00: gene-filtered ClinVar extracts (rows kept byte-identical, header kept).
Keeps any row whose GeneSymbol contains a target gene as a token -- a superset of the project's
exact-match filter, so the project's parser sees exactly the rows it would see in the full file.
Then verifies that claim on two genes by parsing the full file with the project's own reader."""
import gzip, os, re, sys
from lib import *

src, dst, tag = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
genes = set(manifest().index) | {l.split("#")[0].strip() for l in open(f"{PROJ}/data/pm1_disabled_genes.txt")
                                 if l.split("#")[0].strip()} | {"PTEN"}
n_all = n_keep = 0
with gzip.open(src, "rt", errors="replace") as fi, gzip.open(dst, "wt") as fo:
    header = fi.readline(); fo.write(header)
    ix = {n: i for i, n in enumerate(header.lstrip("#").rstrip("\n").split("\t"))}
    for line in fi:
        n_all += 1
        p = line.split("\t")
        if set(re.split(r"[;|,]", p[ix["GeneSymbol"]])) & genes:
            fo.write(line); n_keep += 1
print(f"[{tag}] {src}\n  rows {n_all:,}; kept {n_keep:,} for {len(genes)} genes -> {dst}")

chdir_data()
for g in ["PTEN", "MSH2"]:
    s4full, _, _ = project(src)
    s4ext, _, _ = project(dst)
    a, b = s4full.clinvar_missense(g), s4ext.clinvar_missense(g)
    assert a == b, (tag, g)
    print(f"  {g}: project parser gives identical {len(a)} P/B missense from full file and extract")
