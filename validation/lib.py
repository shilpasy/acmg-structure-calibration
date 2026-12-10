"""Shared helpers for the validation pipeline (see README.md).

All paths are relative to this folder. Project code in ../scripts is imported read-only by file path.
Every random stream is seeded from a stable string (crc32), never Python's per-process hash().
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"          # one BLAS thread per worker: no oversubscription under multiprocessing
import gzip, importlib.util, sys, zlib
sys.dont_write_bytecode = True
import numpy as np, pandas as pd

V = os.path.dirname(os.path.abspath(__file__))       # validation/
PROJ = os.path.dirname(V)                            # project root
OUT = os.path.join(V, "results")                     # logs + tables (kept)
DATA = os.path.join(V, "data")                       # gene-filtered ClinVar extracts (kept)
DL = os.path.join(V, "downloads")                    # fetch_data.sh output (not kept)
WORK = os.path.join(V, "work")                       # scratch: re-runs of project steps 07/08 (not kept)
RUN = {"2026-10": os.path.join(WORK, "run_oct"), "2026-11": os.path.join(WORK, "run_nov")}
CV = {
    "2023-01": os.path.join(DATA, "cv_2023-01.txt.gz"),   # time-split baseline (frozen)
    "2026-10": os.path.join(DATA, "cv_2026-10.txt.gz"),   # project release (regenerated from ../data/clinvar)
    "2026-11": os.path.join(DATA, "cv_2026-11.txt.gz"),   # 2026-11-30 weekly release (frozen)
}
CLASS_A = {"MSH2", "MLH1", "MSH6", "PMS2", "DNM2", "MTM1", "DCLRE1C", "SCN1B", "ACTC1", "MYL2"}
CLASS_A_HOT = {"MSH2", "MLH1", "MSH6", "PMS2", "DNM2", "MTM1", "DCLRE1C"}

sys.path.insert(0, V)


def seed(*parts):
    return zlib.crc32("|".join(map(str, parts)).encode())


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(PROJ, "scripts", fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def project(cvfile):
    """Fresh copies of project steps 04/07/08, ALL pointed at `cvfile` (each holds its own step4)."""
    s4 = _load("step4", "04_pm1_spatial.py")
    s7 = _load("step7", "07_gene_level_test.py")
    s8 = _load("step8", "08_vus_overlay.py")
    for m in (s4, s7.step4, s8.step4, s8.step7.step4):
        m.CLINVAR = cvfile
    return s4, s7, s8


def chdir_data():
    """Project code reads data/... relative to cwd; the project root has it."""
    os.chdir(PROJ)


def manifest():
    m = pd.read_csv(os.path.join(PROJ, "data/structures/_manifest.tsv"), sep="\t")
    return m[m.status.isin(["ok", "cached"])].set_index("gene")


def expand(region):
    out = set()
    if not isinstance(region, str) or not region or region == "nan":
        return out
    for part in region.split(";"):
        a, _, b = part.partition("-")
        out |= set(range(int(a), int(b or a) + 1))
    return out


def status_map(cvfile):
    st = {}
    with gzip.open(cvfile, "rt", errors="replace") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[ix["Assembly"]] not in ("GRCh38", ""):
                continue
            st[p[ix["VariationID"]]] = (p[ix["ClinicalSignificance"]], p[ix["ReviewStatus"]])
    return st


def mh_rr(strata):
    """Mantel-Haenszel risk ratio with Greenland-Robins variance.
    strata: iterable of (a, n1, c, n0) = (exposed events, exposed total, unexposed events, unexposed total)."""
    num = den = var_num = 0.0
    for a, n1, c, n0 in strata:
        N = n1 + n0
        if N == 0 or n1 == 0 or n0 == 0:
            continue
        num += a * n0 / N
        den += c * n1 / N
        var_num += (n1 * n0 * (a + c) - a * c * N) / N ** 2
    if num == 0 or den == 0:
        return np.nan, np.nan, np.nan, np.nan
    rr = num / den
    se = np.sqrt(var_num / (num * den))
    return rr, rr * np.exp(-1.96 * se), rr * np.exp(1.96 * se), rr * np.exp(-1.645 * se)
