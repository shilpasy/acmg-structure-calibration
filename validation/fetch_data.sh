#!/bin/bash
# Download the external inputs the validation needs into downloads/ (~20 MB; not kept in the repo).
# The two ClinVar extracts in data/ are frozen copies, so the big ClinVar files are optional (see --full).
set -uo pipefail
V="$(cd "$(dirname "$0")" && pwd)"; PROJ="$(dirname "$V")"; D="$V/downloads"
mkdir -p "$D/am" "$D/mave" "$D/refseq"

echo "AlphaMissense per protein (AlphaFold DB; needs a browser user-agent)"
tail -n +2 "$PROJ/data/structures/_manifest.tsv" | while IFS=$'\t' read -r gene acc len pdb status ver; do
  [ "$status" = ok ] || continue
  curl -fsS --max-time 120 -A "Mozilla/5.0" -o "$D/am/${gene}_${acc}.csv" \
    "https://alphafold.ebi.ac.uk/files/AF-${acc}-F1-aa-substitutions.csv" || { echo "  no AlphaMissense table for $gene"; rm -f "$D/am/${gene}_${acc}.csv"; }
done

echo "MaveDB score sets"
for urn in 00000054-a-1 00000102-0-1 00000050-a-1 00000097-0-2 00001218-a-1 00001218-a-2; do
  curl -fsS --max-time 180 -o "$D/mave/scores_$urn.csv" "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:$urn/scores" \
    && echo "  $urn ok" || echo "  $urn FAILED"
done

echo "RefSeq BRCA1 CDS (to translate the BRCA1 SGE nucleotide variants)"
curl -fsS --max-time 60 -o "$D/refseq/NM_007294.3_cds.fa" \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_007294.3&rettype=fasta_cds_na&retmode=text"

if [ "${1:-}" = "--full" ]; then
  echo "Full ClinVar 2023-01 archive (~150 MB), to regenerate data/cv_2023-01.txt.gz"
  mkdir -p "$D/clinvar2023"
  curl -fsS -o "$D/clinvar2023/variant_summary_2023-01.txt.gz" \
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/2023/variant_summary_2023-01.txt.gz"
  # The 2026-11-30 weekly release (MD5 0df8dab38e3446f6ca6c5a2457778bb4) is not archived by NCBI as a weekly
  # file; data/cv_2026-11.txt.gz is the frozen extract of it. A newer 'latest' file will give slightly different numbers.
fi
echo "done"
