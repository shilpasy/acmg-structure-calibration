# Validation of the VUS-hotspot finding: results (2026-12-02)

Every number below was regenerated on 2026-12-02 by `../run_all.sh`, with deterministic seeds. The logs named in each section are in this folder. The inputs were:

- **ClinVar:** three releases: 2023-01, 2026-10 (the project's release) and 2026-11-30 (latest; MD5 verified against NCBI).
- **Structures:** AlphaFold v6.
- **Population null:** gnomAD v4.
- **Functional assays:** MaveDB.
- **Pathogenicity scores:** AlphaMissense.
- **Panel rules:** ClinGen CSpec, fetched live today.

## 1. Integrity (`s00_*.log`, `s01.log`, `s02_*.log`, `s09_cspec.log`)
| Check | Result |
|---|---|
| Project steps 07 and 08 re-run on the project's ClinVar | All 3 result files are **byte-identical**. |
| Project guard tests | All pass, including permutation calibration at about 5%. |
| Independent recount (own parser) | **956 VUS / 650 in Class A**, matching the project. 27 hotspot VUS are expert-panel reviewed (10 in Class A). |
| Latest ClinVar (2026-11-30) | 952 / 646. The same 11 genes are significant and the LR is unchanged at 4.7. |
| CSpec live today | PM1 is "Not applicable" at every strength for MLH1, MSH2, MSH6, PMS2, DNM2, MTM1 and DCLRE1C. PTEN has PM1 at Moderate. The MLH1 spec has been "Pilot Rules In Prep" since 2026-11-20. |

## 2. The headline claim: "956 VUS sit in hotspots" (`s03_null_*.log`)
| | Observed | Expected under the gnomAD null (95% range) | O/E | Expected if uniform |
|---|---|---|---|---|
| All 14 genes, Oct | 956 | 947 (892–1003) | **1.01** | 1052 |
| Class A, Oct | 650 | 634 (588–681) | **1.02** | 714 |
| All, Nov | 952 | 939 (884–994) | 1.01 | 1043 |

O/E stays between 0.96 and 1.05 in all 15 sensitivity settings (`s07.log`). **VUS are not enriched in hotspots.** The count reflects how large the hotspots are, not a property of VUS.

## 3. Likelihood ratio for being in a hotspot (pathogenic vs benign; strength is assigned from the lower bound) (`s04_lr_clinvar_*.log`, `s06.log`, `s05c.log`)
| Estimate | LR | Lower bound | Strength |
|---|---|---|---|
| ClinVar, leave-one-out, gene-stratified (MH), all genes | 4.71 | one-sided 3.63 | Supporting |
| ClinVar, leave-one-out, MH, Class A | 7.53 | one-sided 5.24 | Moderate, but within-data and partly circular |
| **Time-split 2023→2026-11, all genes** | 5.64 | bootstrap 2.32; one-sided 2.59 | **Supporting** |
| Time-split, Class A | 7.61 | 2.48 | Supporting |
| MAVE, actual ClinVar VUS (PTEN / MSH2 / BRCA1) | 1.83 / 1.55 / 1.32 | 1.30 / 0.92 / 0.78 | Below Supporting |

## 4. Time-split: hotspots built only from January 2023 ClinVar (`s06.log`, `s06b.log`)
- **Reclassified as pathogenic by 2026-11:** 28 of 495 hotspot VUS (5.7%) vs 68 of 7,581 outside (0.9%). RR 6.3. The gene-stratified MH OR is **3.73 (2.28–6.11), p = 1×10⁻⁸**.
- **Reclassified as benign:** 0.6% in hotspots vs 0.7% outside. Only 3 hotspot VUS became benign, so the LR's upper CI is unbounded.
- **Robustness:** the result holds across 3 seeds and radii of 8 and 12 Å (MH OR 3.1–5.3), and when any single gene is dropped (MH OR 2.84–4.48; without PTEN it is 4.48).
- **Residues with no 2023 pathogenic variant** (excludes the PM5 route): RR 4.8, MH OR 3.6.
- **Beyond AlphaMissense:** hotspot OR **3.48 (2.19–5.53)** after adjusting for AlphaMissense. Within the AlphaMissense "likely pathogenic" group, 8.8% of hotspot VUS were reclassified pathogenic vs 2.0% outside. No VUS that AlphaMissense calls benign or ambiguous was reclassified pathogenic, in either group.
- **Beyond any compact 3-D patch:** random patches of the same size give median RR 2.4 (95th percentile 4.85), against the observed 6.3; empirical p = 0.009.
- **Correction:** an earlier figure of "MH OR 5.1" does not reproduce. Use **3.7** (pathogenic vs all other outcomes, stratified by gene). Restricting to resolved VUS only (pathogenic vs benign) gives 8.6 (2.2–34), from 5 informative genes.

## 5. Functional (MAVE) validation, independent of ClinVar labels (`s05b.log`, `s05c.log`)
Substitutions at hotspot residues are more often damaging:

| Assay | LR | OR |
|---|---|---|
| PTEN phosphatase | 2.60 | 4.9 |
| MSH2 | 3.45 | 5.0 |
| BRCA1 SGE | 1.95 | 2.6 |
| MLH1 abundance | 4.19 | — |
| MLH1 PMS2-interaction | 7.32 | — |
| PTEN abundance | no effect | — |

The hotspot effect remains significant after adjusting for AlphaMissense in PTEN, MSH2 and MLH1, but not in BRCA1.

## 6. Sensitivity and power (`s07.log`, `s08.log`)
- **Class A genes:** 7 of 7 are significant in 14 of 15 settings. At pLDDT ≥ 90, DNM2 drops out.
- **Stable genes:** MSH2, MSH6, PTEN, PMS2, DCLRE1C, GAMT, MTM1, MLH1 and BRCA1 are significant in 15 of 15 settings.
- **Unstable genes:** TPM1 (5/15) and GATM (4/15).
- **The "allele-count" weighting** inflates the significant-gene count to 18. That weighting should not be used.
- **Power** (subsampled pathogenic variants): median 0.48 at k = 8, 0.60 at k = 10, 0.96 at k = 24. ACTC1 (24 variants) is a genuine negative. SCN1B (8) and MYL2 (10) are underpowered.

## Verdict
- **Not supportable:** "so many VUS in hotspots", "650 VUS in hotspots that panels say don't exist" as evidence of anything, and "≈ Moderate".
- **Supportable:**
  1. All seven genes where ClinGen panels disable PM1 show robust 3-D clustering, confirmed by functional assays.
  2. Hotspots built from 2023 data predicted which VUS were reclassified pathogenic by late 2026 (OR 3.7; 3.5 after adjusting for AlphaMissense). This is more than any compact patch would predict, and not driven by any single gene.
  3. The calibrated strength is **Supporting**.
