# Finding 5: 956 ClinVar VUS sit in 3-D hotspots, and hotspot membership is worth roughly Moderate evidence

Date: 2026-11-29. Script: `08_vus_overlay.py`.
Data: `results/vus_hotspot_overlay.tsv` (one row per VUS/conflicting variant),
`results/vus_hotspot_summary.tsv` (one row per gene).

## What was done

Scripts 04 and 07 build the score from Pathogenic/Likely pathogenic missense
only. This step places every ClinVar missense **VUS** and **conflicting**
variant on the same structures, using the same hotspot call as script 07
(residue stat >= the gene's null-maximum 95th percentile, family-wise). No VUS,
benign or conflicting variant contributes to the score, so this is an
out-of-sample use.

## Result

Across the 14 genes with a called hotspot:

| | In hotspot | Share |
|---|---|---|
| VUS | 956 / 10,582 | 9.0% |
| Conflicting | 350 / 2,697 | 13.0% |
| Benign (never used in score) | 43 / 525 | 8.2% |
| Pathogenic, leave-one-out | 473 / 1,240 | 38.1% |

**In the seven Class A genes, where the panel claimed no hotspot exists and the
data contradicted it** (MSH2, MLH1, MSH6, PMS2, DNM2, MTM1, DCLRE1C): **650 VUS
and 223 conflicting variants** sit in a called hotspot, across 312 residues.
These are variants for which a structure-derived PM1 would apply and the
current specification forbids it.

Per gene, VUS in hotspot: MSH2 207, PTEN 182, MSH6 167, MLH1 141, BRCA1 100,
PMS2 89, DNM2 21, DCLRE1C 16, CAPN3 10, GAMT 10, MTM1 9.

## First look at evidence strength

Pathogenic (LOO) 38.1% vs benign 8.2% gives a crude likelihood ratio of **4.7**
(approx. 95% CI 3.5–6.3, log method). In the Tavtigian Bayesian adaptation of
ACMG, Supporting ≈ 2.1, **Moderate ≈ 4.3**, Strong ≈ 18.7. So binary hotspot
membership lands at about Moderate, which is PM1's default. It is clearly above
Supporting and clearly below Strong.

That is the first quantitative support for the graded-PM1 idea: the binary
call alone is Moderate. The continuous score is what could separate Supporting
from Strong within it.

**Caveats, all serious:**
- 40 of the 43 benign hotspot hits come from MSH2 (22) and BRCA1 (18). Pooling
  is unweighted, so two genes dominate the denominator.
- LOO here removes a residue's own variants from its statistic but keeps the
  gene threshold computed on full data. A full re-call per variant would be
  stricter.
- ClinVar benign missense is scarce and biased toward common, easy calls.
- This is a pooled ratio, not the local-posterior calibration of
  Pejaver 2022 / Bergquist 2025. It says where to look, not what to adopt.

## Sanity check that came out right

VUS fall in hotspots at almost exactly the gnomAD rate, gene by gene
(BRCA1 22% vs 22%, MSH2 14% vs 13%, PTEN 28% vs 25%, MLH1 11% vs 14%). VUS are
spatially distributed like population variation, which is what you'd expect if
most VUS are benign. Conflicting variants sit slightly higher (13%), as you'd
expect if they include more pathogenic ones.

## What this does not say

- It reclassifies nothing. PM1 is one Moderate criterion and cannot move a VUS
  to Likely pathogenic on its own.
- A VUS outside a hotspot is not evidence of benignity. PM1 has no benign
  counterpart, and the score only covers the ordered core.
- Hotspot status is about the residue, not the substitution. p.Ile685Val and
  p.Ile685Met get the same answer.

## Next

1. Proper calibration (local posterior, per Bergquist 2025) using the
   continuous residue score, not just the binary call.
2. Stricter LOO: re-run the permutation threshold without each variant.
3. Check whether any hotspot VUS have since been reclassified (needs an older
   ClinVar release for a time split).
