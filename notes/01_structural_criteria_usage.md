# Finding 1: expert panels do not agree on whether structural criteria are usable

Date: 2026-10-31. **Corrected 2026-11-04** — see the correction note at the end.
Source: ClinGen Evidence Repository, fetched by `scripts/01_fetch_erepo.py`.
Data: `data/erepo_criteria.tsv`.

## Corpus

| | |
|---|---|
| Criterion rows | 12,635 |
| Unique variants | 1,621 |
| Genes | 84 |
| Expert panels (VCEPs) | 37 |
| Criterion applications with status Met | 5,077 |

**Sampling caveat, stated up front.** The ERepo API caps every response at 25
records and honours no pagination (see the `reference-clingen-erepo-api`
memory), so this was collected gene-by-gene. 53 of the 84 genes returned
exactly 25 and are truncated. The truncation is **not random** — it is whatever
order the API returns — so per-gene rates below are rates *within the sample*,
and corpus totals are lower bounds. Nothing here is a population estimate until
the per-CAID route is used.

## The result

**31 of 84 genes (37%) never apply any structural criterion** — no PM1, no PP2,
no BP1, across every curated variant in the sample.

Among the 53 that do, usage is wildly uneven:

| Gene | n variants | PM1 | PP2 | BP1 |
|---|---|---|---|---|
| HNF1A | 25 | **22** | 0 | 0 |
| MTOR | 24 | 11 | **19** | 0 |
| RYR1 | 25 | 11 | 0 | 0 |
| BRAF | 25 | 7 | 8 | 0 |
| DNM2 | 18 | **0** | 11 | 0 |
| PALB2 | 25 | **0** | 0 | 11 |

The HNF1A panel invokes PM1 on 22 of 25 curated variants. The PALB2 and DNM2
panels never invoke it once. TP53 is 11/25; PAH, BRCA1 and CDH1 are 0/25.

PM1 asks whether a residue sits in a "mutational hot spot or critical functional
domain" — one question about 3-D structure. It should not have a
37%-of-genes answer of "unanswerable." **Finding 2 shows why it does.**

---

## Correction, 2026-11-04

The first version of this note reported 13,139 rows / 1,699 variants / 88 genes
/ 36%, and listed **NF1 at 22/25 PM1**. That row was wrong.

**The ERepo API substring-matches the `gene` parameter and says nothing about
it.** `?gene=NF1` returns HNF1A records, `?gene=CP` returns MECP2, `?gene=PC`
returns APC, `?gene=CTC1` returns ACTC1 — 80 records in all. The "NF1" row was
HNF1A counted a second time; NF1 applies no structural criteria in this corpus
because it has no records in it at all.

Worse, because the spill fills the 25-record response, three genes were
**crowded out entirely**: NF1, CP and PC each returned 25 records belonging to
another gene and none of their own. Their real curations are missing here and
must be recovered through the per-CAID route. CTC1 returned only 5 records, so
it is genuinely absent rather than crowded out.

Exactly 4 queried symbols are proper substrings of a curated gene, so the
contamination is fully bounded at those 4. `scripts/01_fetch_erepo.py` now
checks every record against its own `gene.label` and drops mismatches.

The headline survived the correction: 36% → 37%.
