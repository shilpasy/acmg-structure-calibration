"""Independent helpers (deliberately NOT imported from the project's scripts)."""
import os, re, warnings, numpy as np, pandas as pd
from Bio.PDB import PDBParser
PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # project root
AA3 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Glu":"E","Gln":"Q","Gly":"G","His":"H","Ile":"I",
       "Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V"}
R3 = {k.upper(): v for k, v in AA3.items()}
# permissive: capture the protein change anywhere in Name, then require a plain substitution
PCHG = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*|=|fs\S*|del\S*|dup\S*|ins\S*)\)")
TXN = re.compile(r"^(N[MRC]_\d+\.\d+)")
def label(cs):
    if cs in ("Pathogenic","Likely pathogenic","Pathogenic/Likely pathogenic"): return "P"
    if cs in ("Benign","Likely benign","Benign/Likely benign"): return "B"
    if cs.startswith("Uncertain significance"): return "VUS"
    if cs.startswith("Conflicting classifications"): return "conflicting"
    return None
def parse_missense(df):
    m = df.Name.str.extract(PCHG)
    df = df.assign(ref3=m[0], pos=pd.to_numeric(m[1], errors="coerce"), alt3=m[2],
                   txn=df.Name.str.extract(TXN)[0])
    ok = df.ref3.isin(AA3) & df.alt3.isin(AA3) & (df.ref3 != df.alt3)
    out = df[ok].copy()
    out["ref"] = out.ref3.map(AA3); out["alt"] = out.alt3.map(AA3); out["pos"] = out.pos.astype(int)
    return out
def structure(pdb, min_plddt=70.0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = PDBParser(QUIET=True).get_structure("s", f"{PROJ}/{pdb}" if not pdb.startswith("/") else pdb)
    ch = next(iter(next(s.get_models())))
    res = [r for r in ch if r.get_resname() in R3]
    plddt = {r.get_id()[1]: float(np.mean([a.get_bfactor() for a in r])) for r in res}
    seq = {r.get_id()[1]: R3[r.get_resname()] for r in res}
    keep = [r for r in res if plddt[r.get_id()[1]] >= min_plddt]
    return res, keep, seq, plddt
def expand(region):
    out = set()
    if not isinstance(region, str) or not region: return out
    for part in region.split(";"):
        if "-" in part:
            a, b = part.split("-"); out |= set(range(int(a), int(b) + 1))
        else: out.add(int(part))
    return out
def gene_table():
    g = pd.read_csv(f"{PROJ}/results/gene_level_clustering.tsv", sep="\t")
    m = pd.read_csv(f"{PROJ}/data/structures/_manifest.tsv", sep="\t")
    return g.merge(m[["gene","accession","pdb"]], on="gene", how="left")
