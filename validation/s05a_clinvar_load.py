"""Independent ClinVar load for the 25 PM1-disabled genes + PTEN (independent re-implementation).
Reads ALL rows whose GeneSymbol contains any target gene (any separator), both assemblies,
so we can see what the project's exact-match/GRCh38 filter keeps and drops."""
import gzip, re, sys, pandas as pd
from lib import PROJ, WORK
OUT = f"{WORK}/cv_targets.pkl"
genes = [l.split("#")[0].strip() for l in open(f"{PROJ}/data/pm1_disabled_genes.txt") if l.split("#")[0].strip()] + ["PTEN"]
gset = set(genes)
rows = []
with gzip.open(f"{PROJ}/data/clinvar/variant_summary.txt.gz", "rt", errors="replace") as fh:
    header = fh.readline().lstrip("#").rstrip("\n").split("\t")
    ix = {n: i for i, n in enumerate(header)}
    keep = ["AlleleID","Type","Name","GeneSymbol","ClinicalSignificance","LastEvaluated","ReviewStatus",
            "NumberSubmitters","Assembly","Chromosome","Start","ReferenceAlleleVCF","AlternateAlleleVCF",
            "PositionVCF","VariationID","OriginSimple","SubmitterCategories"]
    for line in fh:
        p = line.rstrip("\n").split("\t")
        gs = p[ix["GeneSymbol"]]
        toks = set(re.split(r"[;|,]", gs))
        if toks & gset:
            rows.append([p[ix[k]] for k in keep])
df = pd.DataFrame(rows, columns=keep)
df.to_pickle(OUT)
print(len(df), "rows for", len(gset), "genes")
