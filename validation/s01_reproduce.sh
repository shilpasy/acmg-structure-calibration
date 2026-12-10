#!/bin/bash
# s01: re-run the project's own steps 07 + 08 from scratch in work/ (the project's results/ is never touched),
#   run_oct: on the project's ClinVar (../data/clinvar, Oct 2026)  -> must match ../results byte-for-byte
#   run_nov: on the frozen 2026-11-30 extract (data/cv_2026-11.txt.gz; same rows for these genes as the full file)
set -euo pipefail
V="$(cd "$(dirname "$0")" && pwd)"; PROJ="$(dirname "$V")"; PY="${PYTHON:-$V/.venv/bin/python} -E -s -B"
for rel in oct nov; do
  W="$V/work/run_$rel"; rm -rf "$W"; mkdir -p "$W/results" "$W/data"
  ln -s "$PROJ/scripts" "$W/scripts"
  for d in "$PROJ"/data/*; do b=$(basename "$d"); [ "$b" = clinvar ] || ln -s "$d" "$W/data/$b"; done
  mkdir -p "$W/data/clinvar"
  if [ $rel = oct ]; then src="$PROJ/data/clinvar/variant_summary.txt.gz"; else src="$V/data/cv_2026-11.txt.gz"; fi
  ln -s "$src" "$W/data/clinvar/variant_summary.txt.gz"
  cd "$W"
  $PY scripts/07_gene_level_test.py > "$V/results/s01_07_$rel.log"
  $PY scripts/08_vus_overlay.py     > "$V/results/s01_08_$rel.log"
done
echo "== reproduction of project results (Oct-2026 ClinVar) =="
for f in gene_level_clustering.tsv vus_hotspot_summary.tsv vus_hotspot_overlay.tsv; do
  if cmp -s "$V/work/run_oct/results/$f" "$PROJ/results/$f"; then echo "IDENTICAL  $f"; else echo "DIFFERENT  $f"; fi
done
echo "== project guard tests =="
cd "$V/work/run_oct" && $PY scripts/test_guards.py 2>&1 | tail -3
echo "== headline pooled lines =="
for rel in oct nov; do echo "-- $rel"; grep -A6 "pooled over" "$V/results/s01_08_$rel.log"; grep "clustered at BH" "$V/results/s01_07_$rel.log"; done
