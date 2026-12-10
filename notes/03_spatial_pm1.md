# Finding 3: a spatial PM1 recovers hand-curated motifs, and finds signal one panel missed

Date: 2026-11-05. Scripts: `03_structural_features.py`, `04_pm1_spatial.py`.
Data: ClinVar `variant_summary.txt.gz` (2026-10-26), AlphaFold v6 models.

> **Superseded in part, 2026-11-09 — see `notes/04_corrected_test.md`.**
> The PTEN validation below holds and gets stronger under a stricter test. The
> **MYL2 claim is retracted.** Its apparent 3-D clustering came from residues
> 164-166, which sit at pLDDT 55/47/38 — the disordered C-terminal tail, where
> AlphaFold's coordinates are arbitrary and a spatial neighbourhood means
> nothing. With disordered residues excluded, MYL2 is not significant. Read
> the method here, but take the gene-level verdicts from note 04.

## The method

PM1 asks whether a residue sits in a "mutational hot spot and/or critical and
well-established functional domain." Panels assess that in **sequence** space —
the Cardiomyopathy VCEP uses regional missense enrichment in referral cohorts
and switches PM1 off where no contiguous enriched region is found (notes/02).
But a functional site is a **spatial** object: residues lining a catalytic
pocket are neighbours in 3-D while scattered in sequence. A sequence-window
test is the wrong shape for the question.

So: for each residue, take every residue within 10 Å (heavy atom to heavy
atom), and ask whether pathogenic missense variants concentrate there beyond a
uniform spread. Binomial test, score = -log10(p). Leave-one-out excludes a
residue's own variants so the score is not self-confirming.

**Why not contrast pathogenic against benign missense** — the obvious design,
and the one I tried first. It collapses. Benign missense barely exists in
constrained disease genes: ACTC1's 422 benign ClinVar variants are 215
synonymous, 207 intronic/UTR and **exactly 1 missense**. PTEN yields 10. The
contrast fails on precisely the genes PM1 matters for, so the null has to come
from the spatial distribution itself.

## Validation on PTEN

PTEN is the only gene whose specification defines PM1 precisely enough to test
against — WPD loop 90-94, P-loop 123-130, TI-loop 166-168 (16 residues).

Structure quality is not the limiting factor: those motifs sit at pLDDT 94-97
in the AlphaFold model, against a protein mean of 83. The only unreliable
region is the disordered C-terminal tail past residue 301.

ClinVar numbering matched the structure at **284/284 positions (100%)**, which
is checked rather than assumed; the script refuses to score below 90%.

Result, leave-one-out, 274 pathogenic variants over 403 residues:

| | |
|---|---|
| Motif residues in top 25% | **16 / 16** |
| Motif residues in top 10% | 12 / 16 |
| Median motif rank | **18** (chance: 201) |
| P-loop ranks | **1, 3, 5, 7, 10, 12, 17, 18** |
| WPD ranks | 16, 32, 39, 42, 47 |
| TI ranks | 29, 57, 79 |

The method recovers a hand-curated structural definition **without being told
about it**. That is the validation the project needed.

## The genes where the panel switched PM1 off

Permutation test, 2,000 shuffles, statistic = max spatial enrichment z:

| Gene | Pathogenic variants | max z | null 95th | p | Verdict |
|---|---|---|---|---|---|
| PTEN | 274 | 16.76 | 3.80 | 0.0005 | clustered |
| ACTC1 | 25 | 3.07 | 4.18 | 0.39 | **not significant** |
| MYL2 | 12 | 5.81 | 3.79 | 0.0020 | **clustered** |

Both ACTC1 and MYL2 had PM1 disabled by the Cardiomyopathy VCEP with the same
stated reason: "insufficient evidence for regional enrichment of rare missense
variants."

- **ACTC1: the panel was right.** No detectable spatial clustering either. The
  criterion is off because the evidence genuinely is not there.
- **MYL2: the panel may have been wrong.** No *regional* (1-D) enrichment, but
  the pathogenic variants do cluster in 3-D. The top-ranked shell centres on
  residues 154-165, with Ser19 also high — MYL2's regulatory light chain
  carries a known phosphorylation site near the N-terminus, so this is worth
  checking against the literature rather than asserting.

  **Retracted 2026-11-09.** That signal was the disordered C-terminal tail
  (pLDDT 55/47/38 at 164-166). On the ordered core alone MYL2 shows no
  clustering. The panel's call stands on both genes. See note 04.

One of two disabled genes shows recoverable signal. That is the product case in
miniature — and it is two genes, which is why it is a hypothesis, not a claim.

## Limitations, stated plainly

1. **n = 2 disabled genes.** Nowhere near enough. The next step is every gene
   where PM1 is disabled and a structure exists.
2. **MYL2 rests on 12 variants.** A permutation test at that count is unstable,
   and the result should be treated as provisional.
3. **The uniform null is wrong in a known direction.** Variants are not
   uniformly distributed absent constraint — mutation rate varies along a gene,
   CpG dinucleotides above all, and ascertainment follows clinical testing.
   This **overstates significance**. Use the ranking, not the p-values. The
   proper null is population missense variation (gnomAD) as the tolerated
   background; that is the single most valuable fix available.
4. **Not a pathogenicity predictor.** The score is built *from* known
   pathogenic variants, so it describes where the known burden sits in space.
   That is what PM1 encodes, but it cannot re-score the variants that defined it.

## Next

1. gnomAD missense as the background, replacing the uniform null.
2. Run every PM1-disabled gene with a structure, not two.
3. Graded strength: PM1 is `Pathogenic Moderate` in all 54 enabled specs
   (notes/02). A continuous score is what makes Supporting/Moderate/Strong
   gradation possible, which is the actual deliverable.
