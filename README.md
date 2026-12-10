# Protein structure as evidence for variants of uncertain significance

**Project page:** https://shilpasy.github.io/acmg-structure-calibration/

When a lab classifies a genetic variant, ACMG criterion PM1 gives credit if the variant sits in a mutation hotspot. ClinGen expert panels switch PM1 off for several genes, including the four Lynch syndrome genes (MLH1, MSH2, MSH6, PMS2), on the grounds that no hotspot is recognized. This project maps known disease variants onto AlphaFold structures, tests each panel's stated reason, and tests whether hotspots built from 2023 data predicted which uncertain variants were reclassified by 2026.

## Findings

| | Result |
|---|---|
| Panels' "no hotspot" claims | **7 of 10** testable genes show significant 3-D clustering, including all four Lynch genes. ACTC1 is a real negative. SCN1B and MYL2 have too few variants to tell. |
| VUS sitting in hotspots today | 952 (ClinVar 2026-11-30), against **939 expected by chance**. The count alone is not evidence. |
| 2023 hotspots → 2026 reclassification | **5.7% vs 0.9%** of VUS reclassified pathogenic/likely pathogenic (28/495 vs 68/7,581). Gene-stratified OR 3.7 (2.3–6.1). |
| Beyond AlphaMissense | OR **3.5** (2.2–5.5) after adjustment. It also beats random compact 3-D patches of the same size (p = 0.009). |
| Calibrated strength | **Supporting**: the lower bound of the likelihood ratio falls between 2.08 and 4.33. |
| Functional assays (MaveDB) | Substitutions at hotspot residues are more often damaging in MSH2, MLH1 and PTEN, beyond AlphaMissense. |

Outputs support expert curation. They make no clinical calls.

## Layout

| Path | What it holds |
|---|---|
| `docs/` | the project page (GitHub Pages) |
| `scripts/` | the original pipeline, 01–08: rule audit → structures and gnomAD background → residue score → gene-level test → VUS overlay. `test_guards.py` pins each rule. |
| `validation/` | an independent re-analysis and the 2023 → 2026 test. It reruns end to end with `run_all.sh`. See [`validation/README.md`](validation/README.md) and [`validation/results/SUMMARY.md`](validation/results/SUMMARY.md). |
| `predictions/` | the dated list of 952 hotspot VUS, and how to check it against later ClinVar releases |
| `results/` | outputs of the original pipeline |
| `notes/` | the lab notebook. Note 05's "Moderate" reading is superseded; see [`notes/README.md`](notes/README.md). |
| `data/` | small derived inputs: ClinGen criteria tables, gnomAD missense per gene, and the PM1-off gene list. Large inputs are re-downloaded by the scripts. |

## Reproduce

```bash
cd validation
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
bash fetch_data.sh     # AlphaMissense, MaveDB scores, BRCA1 RefSeq CDS
bash run_all.sh        # ~25 min on 10 cores
```

The project scripts expect the ClinVar `variant_summary.txt.gz` in `data/clinvar/` and the AlphaFold models in `data/structures/`. Scripts `01`, `02`, `05` and `06` fetch the rest.

## Data

- **ClinVar:** variant_summary releases 2023-01, 2026-10 and 2026-11-30 (public domain). Frozen gene-filtered extracts are in `validation/data/`.
- **ClinGen:** Evidence Repository and Criteria Specification Registry.
- **gnomAD v4.**
- **AlphaFold DB v6 and AlphaMissense** (CC BY 4.0).
- **MaveDB:** Jia 2021, Mighell 2018, Matreyek 2021, Findlay 2018.

## Licence

Code: MIT. Data remain under their sources' terms.

Aikyam AI Labs Inc. · [aikyam.ca](https://aikyam.ca)
