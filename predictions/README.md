# A dated prediction

`hotspot_vus_clinvar_2026-11-30.tsv` lists every ClinVar missense variant of uncertain significance (VUS) that sat inside a 3-D hotspot in the ClinVar release of **30 November 2026**: 952 variants in 13 genes, 646 of them in the seven genes where ClinGen panels switch PM1 off (MLH1, MSH2, MSH6, PMS2, DNM2, MTM1, DCLRE1C).

**The prediction:** in later ClinVar releases, these variants will be reclassified as pathogenic or likely pathogenic more often than the other VUS in the same genes.

The basis is the 2023 → 2026 test in `../validation/` (`s06_timesplit.py`). Hotspots built from ClinVar 2023-01 alone were followed to 2026-11:

- 5.7% of hotspot VUS (28 of 495) were reclassified pathogenic or likely pathogenic.
- 0.9% of the other VUS (68 of 7,581) were.
- Stratified by gene, the odds ratio is 3.7 (95% CI 2.3–6.1). After adjusting for AlphaMissense it is 3.5 (2.2–5.5).

## Columns

| Column | Meaning |
|---|---|
| `gene`, `variant` | HGNC symbol and protein change (MANE Select) |
| `variation_id`, `clinvar_url` | ClinVar Variation ID and its page |
| `review_status_2026_11_30` | ClinVar review status on the release date |
| `residue` | position in the AlphaFold model |
| `residue_stat`, `gene_threshold` | the residue's 3-D enrichment score, and the gene's family-wise hotspot threshold (95th percentile of the permutation maximum) |
| `residue_percentile` | the residue's rank within the gene |

## How to check it

1. Download a later `variant_summary.txt.gz` from the [ClinVar FTP](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/).
2. For each gene in the list, take every variant that was a missense VUS on 2026-11-30. The frozen extract `../validation/data/cv_2026-11.txt.gz` has them.
3. Compare the share reclassified pathogenic or likely pathogenic in this list against the share among the other VUS in the same genes. Stratify by gene (Mantel–Haenszel), as `s06_timesplit.py` does.

## What it is not

The list holds candidates for expert review. It does not reclassify anything. In ACMG terms, a hotspot is worth Supporting evidence: one point, where likely pathogenic needs six. Most variants on this list will stay uncertain or turn out benign.
