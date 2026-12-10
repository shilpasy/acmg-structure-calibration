#!/bin/bash
# Full validation, end to end (~25 min on 10 cores). Tables and logs go to results/.
#   PYTHON=/path/to/python bash run_all.sh      (default: validation/.venv/bin/python)
set -euo pipefail
V="$(cd "$(dirname "$0")" && pwd)"; cd "$V"; PROJ="$(dirname "$V")"
PY="${PYTHON:-$V/.venv/bin/python} -E -s -B"; export PYTHON="${PYTHON:-$V/.venv/bin/python}"
mkdir -p results work
[ -d downloads/am ] || { echo "run fetch_data.sh first"; exit 1; }
step() { echo "[$(date +%H:%M:%S)] $1"; }

step "s00 ClinVar extracts"
$PY s00_extract.py "$PROJ/data/clinvar/variant_summary.txt.gz" data/cv_2026-10.txt.gz 2026-10 > results/s00_2026-10.log
if [ -f downloads/clinvar2023/variant_summary_2023-01.txt.gz ]; then
  $PY s00_extract.py downloads/clinvar2023/variant_summary_2023-01.txt.gz data/cv_2023-01.txt.gz 2023-01 > results/s00_2023-01.log
fi
step "s01 re-run project steps 07/08";       bash s01_reproduce.sh > results/s01.log
for rel in 2026-10 2026-11; do
  step "s02-s04 recount / chance baseline / ClinVar LR ($rel)"
  for s in s02_recount s03_null s04_lr_clinvar; do $PY $s.py $rel > results/${s}_$rel.log 2>&1; done
done
step "s05 functional assays (MAVE)"
$PY s05a_clinvar_load.py > results/s05a.log 2>&1
$PY s05b_mave_merge.py   > results/s05b.log 2>&1
$PY s05c_mave_lr.py      > results/s05c.log 2>&1
step "s06 time-split";                         $PY s06_timesplit.py > results/s06.log 2>&1
$PY s06b_leave_gene_out.py > results/s06b.log 2>&1
step "s07 sensitivity grid";                   $PY s07_sensitivity.py > results/s07.log 2>&1
step "s08 power";                              $PY s08_power.py > results/s08.log 2>&1
step "s09 live ClinGen CSpecs"
C="results/cspec_$(date +%Y-%m-%d)"; mkdir -p "$C"
for id in GN137 GN115 GN138 GN139 GN148 GN149 GN116 GN003; do
  curl -fsS --max-time 60 -H "Accept: application/json" \
    "https://cspec.genome.network/cspec/api/SequenceVariantInterpretation/id/$id?detail=high" -o "$C/$id.json" || echo "  $id fetch failed"
done
$PY s09_cspec_parse.py "$C" > results/s09_cspec.log
step "done: see results/SUMMARY.md and the logs"
