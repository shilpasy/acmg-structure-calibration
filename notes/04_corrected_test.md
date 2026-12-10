# Finding 4: panels that measured enrichment were right; panels that cited absence of literature were not

Date: 2026-11-09. Scripts: `05_gnomad_background.py`, `06_fetch_structures.py`,
`07_gene_level_test.py`, `test_guards.py`.
Data: ClinVar `variant_summary.txt.gz` (2026-10-26), gnomAD v4 (MANE Select
transcripts), AlphaFold v6 models.

This supersedes the gene-level verdicts in note 03. The PTEN validation there
holds and gets stronger. **The MYL2 claim is retracted.**

## What changed in the method

Three fixes, in order of how much they mattered.

**1. gnomAD missense as the background, replacing the uniform null.** Variants
are not uniformly distributed absent constraint — mutation rate varies along a
gene, CpG above all — so a uniform null overstates significance everywhere
mutability is high. The expected share of pathogenic variants in a residue's
shell is now that shell's share of *population* missense density (script 05).
The test becomes "is the pathogenic burden here denser than the tolerated
burden here", which is much closer to what PM1 asks.

Stated conflation: gnomAD density mixes mutational opportunity with selective
tolerance and cannot separate them. A critical domain is *depleted* of
population variation, so using gnomAD as the denominator amplifies signal there
rather than merely correcting mutation rate. For PM1 that is defensible —
depletion of tolerated variation is itself evidence of criticality — but a
significant result is not "mutation-rate corrected" alone.

A transcript trap had to be handled first: a gene-level gnomAD query returns
each variant annotated against whichever transcript gave the most severe
consequence, so one response mixes numbering systems. MYL2's 293 missense
records span three transcripts (198 / 79 / 16). The script resolves MANE Select
and queries that transcript directly.

**2. pLDDT >= 70 and shell >= 10.** Without these the test called **18 of 22
genes "clustered"**, which is a broken test, not a discovery. The called
regions gave it away — CDH1 1-4, PALB2 1-5, CEP290 1-5, PMS2 1-5:

| Defect | What it did |
|---|---|
| Disordered coordinates | PALB2 is 68% below pLDDT 70, CEP290 66%. Top hits sat at pLDDT 31-56, in tails whose predicted position is arbitrary, so their 10 A neighbourhood is arbitrary too. |
| Degenerate shells | CDH1's Met1 had a shell of **4** residues out of 882, expected count 0.12. Six pathogenic variants in it scored z = 16.9. |
| Normal approximation | At expected counts far below 1 the binomial z is invalid. PALB2 reached z = 29.1 on eight variants. |

Low-confidence residues are now removed from the structure entirely, not merely
skipped, so they contribute no neighbours to anyone else's shell.

**3. Exact binomial instead of the z.** The statistic is now
`-log P(X >= observed)` from the exact binomial, as `logsf` (plain `sf`
underflows to 0 on dense genes like PTEN, which would make every permutation
`+inf` too and destroy the comparison). The z is still reported for
interpretability but is never ranked or permuted on.

All three are pinned in `scripts/test_guards.py`, including a null-calibration
check that places variants by the same background the permutation uses and
confirms the rejection rate stays near nominal. This class of bug inflates
every p-value silently, and the permutation test that produced note 03's
numbers existed only as unsaved ad-hoc code.

**Gene-level test.** Statistic: maximum enrichment across eligible residues.
Null: redistribute the same number of pathogenic variants over ordered residues
in proportion to gnomAD weight, 2,000 times, recompute the maximum. Comparing
the distribution of the *maximum* handles multiplicity across residues by
construction. Residues are then called against the null maximum's 95th
percentile, which controls family-wise error across the protein. Genes are BH
corrected across the panel.

## Validation on PTEN still holds, and improves

PTEN is the one gene whose specification defines PM1 by explicit residues —
WPD loop 90-94, P-loop 123-130, TI-loop 166-168 (16 residues). Under the strict
test (313 of 403 residues ordered, 266 pathogenic retained, leave-one-out):

| | |
|---|---|
| Motif residues retained by the pLDDT filter | **16 / 16** |
| Median motif rank | **16** of 313 (chance: 156) |
| Motif residues in top 25% | 15 / 16 |
| Motif residues in top 10% | 11 / 16 |
| P-loop ranks | **1, 3, 4, 5, 8, 11, 13, 15** |
| WPD ranks | 17, 28, 29, 36, 41 |
| TI ranks | 43, 56, 84 |

The method recovers a hand-curated structural definition without being told
about it, on a null built from population variation. Median rank improved
against chance relative to the uniform null (16/313 vs 17.5/403).

## The result, stratified by what the panel actually claimed

This is the part that matters, and the part I got wrong by not doing it
sooner. "PM1 disabled" is not one decision. Pulling each spec's stated reason
splits the 25 genes into three classes, and **only one of them can be
contradicted by a clustering result.**

### Class A: the panel claimed no spatial hotspot exists

Here a significant result is a genuine disagreement with a stated empirical
claim.

| Gene | Panel's stated basis | q (BH) | Verdict |
|---|---|---|---|
| MSH2 | "distribution of pathogenic variants is generalized over all the domains (unpublished data)" | 0.0010 | **contradicted** |
| MLH1 | same (InSiGHT) | 0.0010 | **contradicted** |
| MSH6 | same (InSiGHT) | 0.0010 | **contradicted** |
| PMS2 | same (InSiGHT) | 0.0027 | **contradicted** |
| DNM2 | "no defined hotspots or critical functional domains at this time" | 0.0010 | **contradicted** |
| MTM1 | "no defined hotspots or critical functional domains at this time" | 0.0010 | **contradicted** |
| DCLRE1C | "no known missense variation hot spots have been described" | 0.0010 | **contradicted** |
| SCN1B | "insufficient numbers of pathogenic variants to calculate hotspots" | 0.133 | upheld |
| ACTC1 | Walsh 2019 cohort enrichment: "insufficient evidence for regional enrichment" | 0.247 | upheld |
| MYL2 | Walsh 2019: "insufficient evidence for regional enrichment" | 0.374 | upheld |

Untestable: MYL3 (3 pathogenic in the ordered core), ATM (no AlphaFold model).

**Seven of ten testable Class A genes contradict the panel, and the split is
not random.** Every gene that upheld its panel cites either quantitative cohort
enrichment data (the Cardiomyopathy VCEP, Walsh 2019 PMID:30696458) or explicit
data insufficiency. Every gene that contradicted its panel cites the *absence
of a description in the literature* — "no recognized", "no known", "no defined",
"unpublished data".

That is the finding. Not "expert panels are wrong". Panels that reasoned from
measurement got it right; panels that reasoned from absence of prior
description did not, and the four Lynch syndrome MMR genes are the sharpest
case: InSiGHT's stated basis is that the burden is *generalized over all the
domains*, and all four reject exactly that, three at the resolution floor of
2,000 permutations.

### Class B: the panel routed the structural question elsewhere

A significant result here is **not** a disagreement. The panel did not claim
there is no hotspot; it chose to capture the same evidence under a different
criterion.

| Gene | Panel's stated basis | q (BH) | Note |
|---|---|---|---|
| BRCA1 | ENIGMA: "considered as component of bioinformatic analysis (PP3/BP4)" | 0.0010 | clusters, but consistent with the panel's design |
| TPM1 | gene-level enrichment exists, routed to PP2 | 0.060 | consistent |
| BRCA2 | ENIGMA: PP3/BP4 | — | no AlphaFold model (3418 aa) |
| PALB2 | "missense pathogenic variation not yet confirmed as a mechanism" | — | 4 pathogenic in the ordered core |

BRCA1 carries a heavy caveat: only **17%** of it is confidently modelled, so
this tests the RING and BRCT domains and nothing else. The called region starts
at residues 23-64, which is the RING domain — biologically coherent, and also
exactly where everyone already knows BRCA1 missense pathogenicity sits.

### Class C: no reason given

| Gene | q (BH) | | Gene | q (BH) |
|---|---|---|---|---|
| CAPN3 | **0.0010** | | CDH1 | 0.133 |
| GAMT | **0.0010** | | SLC6A8 | 0.121 |
| GATM | 0.060 | | CEP290 | 0.079 |
| | | | PPP1CB | 0.073 |

Untestable: SHOC2 (3 in core), SLC9A6 (numbering mismatch, below). CAPN3 and
GAMT cluster strongly with no stated rationale to compare against, so they are
candidates for review rather than disagreements.

Note for Finding 2's list of self-contradicting specs: GAMT and GATM mark PM1
"Not applicable" while their comment field carries the generic *enabling* ACMG
text verbatim ("Located in a mutational hot spot and/or critical and
well-established functional domain"). Two more specs that contradict
themselves.

Positive control: PTEN, where PM1 *is* enabled with explicit residues,
q = 0.0010.

## Coverage, stated honestly

Of 25 PM1-disabled genes, **19 were testable** (plus PTEN as the PM1-enabled
control, for 20 tested in all; corrected 2026-11-30 from "20"):

- **2 have no structure.** ATM (3056 aa) and BRCA2 (3418 aa) exceed AlphaFold
  DB's ~2700-residue limit. AFDB returns an empty list, not an error.
- **3 have too few pathogenic missense in the ordered core** (< 5): MYL3,
  PALB2, SHOC2.
- **1 has a numbering mismatch.** SLC9A6: ClinVar's protein positions and
  UniProt canonical Q92581 agree at 0%. The best single offset (+52) reaches
  only 78%, below the 90% bar, so it is excluded rather than given a guessed
  offset. Resolving it needs per-variant HGVS protein accessions.

The ordered-core restriction also drops real variants from genes that *were*
tested: 19 pathogenic for MLH1, 16 each for BRCA1 and CAPN3, 12 for CEP290,
11 for PMS2. Those variants are not scored, and for a disorder-heavy protein
that is most of the gene.

## Limitations

1. **Circularity is inherent.** The score is built *from* known pathogenic
   variants, so it describes where the known burden sits in space. That is what
   PM1 encodes, but it cannot re-score the variants that defined it.
   Leave-one-out handles this for validation; it does not make the score a
   pathogenicity predictor.
2. **Ascertainment is not controlled.** ClinVar reflects which genes and exons
   get sequenced and which variants get submitted. gnomAD corrects mutability
   and tolerance, not referral patterns.
3. **Called regions are wide on high-burden genes.** PTEN, BRCA1, MLH1 and MSH2
   call large fractions of their ordered core, because the family-wise
   threshold identifies "everything above background" rather than the peak. For
   a graded PM1 the continuous score matters more than the called set.
4. **n is small for several verdicts.** GATM rests on 9 pathogenic variants,
   SCN1B on 8, CEP290 on 8, CDH1 on 14. Non-significance in those genes is
   weak evidence of absence.
5. **One structure per gene, monomer only.** Several of these proteins function
   in complexes (the MMR heterodimers above all), and an interface critical in
   the complex looks like ordinary surface in the monomer.
6. Not a clinical tool. Outputs support expert curation; they do not make
   clinical calls.

## Next

1. **Graded strength** — the actual deliverable. All 54 enabled PM1 specs use
   `Pathogenic Moderate` (notes/02); none grade. The continuous score is what
   makes Supporting/Moderate/Strong gradation possible. Needs calibration
   against the ERepo per-criterion calls (notes/01), which is the one place
   observed PM1 decisions exist.
2. **MMR complex structures** for MLH1/MSH2/MSH6/PMS2, since those four carry
   the strongest finding and the monomer caveat bites hardest there.
3. **Rescue the two unmodelled genes** (ATM, BRCA2) from experimental PDB
   domain structures, or state them as out of scope.
4. Sensitivity: radius (currently 10 A), `--weight ac_sum` vs distinct alleles,
   and pLDDT cutoff 50 vs 70.
