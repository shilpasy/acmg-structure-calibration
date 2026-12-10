# Validation of the VUS-hotspot finding

This folder is an independent check of note 05's claim: *"956 ClinVar VUS sit in 3-D hotspots; 650 in 7 genes whose panels say no hotspot exists; hotspot ≈ Moderate evidence (LR 4.7)"*. It answers three questions:

- Is the pipeline reproducible?
- Is the count meaningful?
- What evidence strength does a hotspot actually carry?

It never writes to `../results`, `../data` or `../scripts`. The project's own code is imported read-only by file path. The results are in **`results/SUMMARY.md`**.

## Run it

```bash
cd validation
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
bash fetch_data.sh          # ~13 MB: AlphaMissense, MaveDB scores, BRCA1 RefSeq CDS
bash run_all.sh             # ~25 min on 10 cores; logs and tables go to results/
```

To rebuild the frozen 2023-01 ClinVar extract from the full NCBI archive, run `bash fetch_data.sh --full` (about 150 MB extra). To use a different interpreter, run `PYTHON=/path/to/python bash run_all.sh`.

## What each step does

| Step | Question | Method |
|---|---|---|
| `s00_extract.py` | Exactly which ClinVar rows go in? | Gene-filtered extracts of each release, with rows copied byte-for-byte. The project's own parser is checked to return identical results from the full file and from the extract. |
| `s01_reproduce.sh` | Does the project reproduce? | Re-runs project steps 07 and 08 in `work/`, compares the outputs byte-for-byte with `../results`, and runs `test_guards.py`. It repeats the run on the newest ClinVar release. |
| `s02_recount.py` | Is the count right? | Recounts VUS in hotspots with a separately written parser (`common.py`). |
| `s03_null.py` | Is the count larger than chance? | Computes the expected count if VUS were placed like gnomAD missense variation, or uniformly. Reports O/E and a simulated 95% range. |
| `s04_lr_clinvar.py` | What LR does ClinVar give? | P(hotspot \| P/LP) / P(hotspot \| B/LB), computed in full and leave-one-out. Uses Mantel–Haenszel stratification by gene, a Greenland–Robins CI and a residue bootstrap. |
| `s05a–c` | Do hotspots predict measured function? | Uses MAVE/DMS assays for PTEN, MSH2, BRCA1 and MLH1. Reports the functional LR and the hotspot effect after adjusting for AlphaMissense. |
| `s06_timesplit.py` | Do hotspots predict the future? | Builds hotspots from **2023-01** ClinVar only and follows the 2023 VUS to 2026-10 and 2026-11. Varies the seed and radius. Controls: AlphaMissense adjustment, random same-size 3-D patches, and residues with no 2023 P/LP. |
| `s06b_leave_gene_out.py` | Does one gene drive it? | Recomputes the time-split with each gene dropped in turn. |
| `s07_sensitivity.py` | How fragile are the choices? | 15 settings: seeds, radius 6–12 Å, pLDDT 50/90, background weighting, pseudocount, uniform null and 10k permutations. |
| `s08_power.py` | Are the "panel was right" genes true negatives? | Subsamples pathogenic variants from clustered genes down to 8, 10 and 24 variants and re-tests. |
| `s09_cspec_parse.py` | What do panels say today? | Fetches the ClinGen CSpec documents live and reports PM1 applicability per gene. |

## Inputs

- **`data/cv_2023-01.txt.gz`** is the frozen gene-filtered extract of the ClinVar 2023-01 monthly archive.
- **`data/cv_2026-11.txt.gz`** is the frozen extract of the 2026-11-30 weekly release (MD5 of the full file: `0df8dab38e3446f6ca6c5a2457778bb4`). NCBI does not keep weekly files, so this copy is the only record of that release.
- **`data/cv_2026-10.txt.gz`** is regenerated from `../data/clinvar/` on each run and is not kept.
- **Structures, gnomAD background and manifest** come from `../data/`, unchanged.
- **CSpec snapshots** are saved as `results/cspec_YYYY-MM-DD/`. CSpecs change over time, and the 2026-12-02 snapshot is the one the summary cites.

## Notes

- **Seeds** are fixed strings hashed with crc32, so every rerun gives the same numbers. The project's own steps use the project's seed (20261109).
- **AlphaFold DB has no AlphaMissense table for SLC9A6.** SLC9A6 is not a hotspot gene, so no result depends on it.
- **The thresholds** (Tavtigian 2018 / Pejaver 2022) are 2.08 for Supporting, 4.33 for Moderate and 18.7 for Strong. Strength is assigned from the lower confidence bound.
