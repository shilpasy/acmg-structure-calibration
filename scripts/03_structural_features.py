"""Step 3: per-residue structural features from a protein structure.

Why this exists. PM1 asks whether a residue sits in a "mutational hot spot
and/or critical and well-established functional domain". Panels answer it today
with sequence-space regional enrichment, with cohort frequency statistics, or
not at all (see notes/02). All three ignore that a functional site is a
*spatial* object: residues lining a catalytic pocket are neighbours in 3-D
while often being far apart in sequence.

This computes the substrate for a spatial answer. Nothing here is PM1 yet --
these are the per-residue descriptors that a PM1 score is built from:

    rsa        relative solvent accessibility (Shrake-Rupley / Tien 2013 maxima)
               low = buried. Catalytic residues are usually partly buried but
               reachable, so neither extreme alone identifies them.
    contacts   heavy-atom neighbours within 8 A, excluding +-2 in sequence.
               A packing-density measure; excluding sequence neighbours stops
               it merely counting chain connectivity.
    plddt      AlphaFold per-residue confidence, read from the B-factor column.
               Meaningless for experimental structures, where B-factors are
               genuine temperature factors -- flagged in the output.

Usage:
    .venv/bin/python scripts/03_structural_features.py data/structures/AF-P60484-F1-v6.pdb
"""

import sys
import warnings

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

# Theoretical maximum accessible surface area per residue, Tien et al. 2013
# (PLoS ONE 8:e80635). Used to turn absolute SASA into a 0-1 relative value.
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLU": 223.0, "GLN": 225.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
CONTACT_CUTOFF = 8.0
SEQ_EXCLUDE = 2  # ignore i+-1, i+-2 so contacts measure packing, not the chain


def load_chain(path: str):
    parser = PDBParser(QUIET=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = parser.get_structure("s", path)
    model = next(structure.get_models())
    # First chain with standard residues; AlphaFold models have exactly one.
    for chain in model:
        residues = [r for r in chain if r.get_resname() in MAX_ASA]
        if residues:
            return structure, chain, residues
    raise SystemExit(f"no standard protein residues found in {path}")


def is_alphafold(path: str) -> bool:
    with open(path) as fh:
        for _ in range(60):
            line = fh.readline()
            if not line:
                break
            if "ALPHAFOLD" in line.upper():
                return True
    return "AF-" in path.upper()


def compute(path: str):
    structure, chain, residues = load_chain(path)

    # SASA is computed on the whole structure so neighbouring chains, if any,
    # correctly occlude surface. ShrakeRupley writes .sasa onto each entity.
    ShrakeRupley().compute(structure[0], level="R")

    coords, index = [], []
    for i, res in enumerate(residues):
        for atom in res:
            if atom.element != "H":
                coords.append(atom.coord)
                index.append(i)
    coords = np.asarray(coords, dtype=float)
    index = np.asarray(index)

    # Pairwise heavy-atom distances, then collapse to residue-residue contacts.
    n = len(residues)
    from scipy.spatial import cKDTree
    tree = cKDTree(coords)
    # Collapse atom-level pairs to a residue-neighbour set: a residue pair in
    # contact counts once however many atom pairs are within the cutoff.
    neighbour_sets = [set() for _ in range(n)]
    for a, b in tree.query_pairs(CONTACT_CUTOFF):
        ra, rb = index[a], index[b]
        if ra != rb:
            neighbour_sets[ra].add(rb)
            neighbour_sets[rb].add(ra)

    af = is_alphafold(path)
    rows = []
    for i, res in enumerate(residues):
        num = res.get_id()[1]
        name = res.get_resname()
        rsa = res.sasa / MAX_ASA[name]
        near = {j for j in neighbour_sets[i]
                if abs(residues[j].get_id()[1] - num) > SEQ_EXCLUDE}
        bfac = np.mean([a.get_bfactor() for a in res])
        rows.append({
            "resnum": num, "resname": name,
            "rsa": round(float(rsa), 4),
            "contacts": len(near),
            "plddt": round(float(bfac), 2) if af else None,
        })
    return rows, af


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 1
    path = sys.argv[1]
    rows, af = compute(path)
    rsa = np.array([r["rsa"] for r in rows])
    con = np.array([r["contacts"] for r in rows])
    print(f"{path}: {len(rows)} residues  "
          f"({'AlphaFold, B-factor is pLDDT' if af else 'experimental, B-factor is NOT pLDDT'})")
    print(f"  RSA      mean {rsa.mean():.3f}  buried (<0.25): {(rsa < 0.25).sum()}")
    print(f"  contacts mean {con.mean():.1f}  max {con.max()}")

    out = path.rsplit("/", 1)[-1].rsplit(".", 1)[0] + "_features.tsv"
    dest = f"results/{out}"
    cols = ["resnum", "resname", "rsa", "contacts", "plddt"]
    with open(dest, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    print(f"  wrote {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
