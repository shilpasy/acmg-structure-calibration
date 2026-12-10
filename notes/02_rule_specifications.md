# Finding 2: there is no machine-readable definition of a "critical functional domain"

Date: 2026-11-04. Source: 74 ClinGen gene-specific rule specifications
(cspec.genome.network), fetched by `scripts/02_fetch_cspecs.py`.
Data: `data/cspec_criteria.tsv`.

Finding 1 showed that 37% of genes never have a structural criterion applied.
Two explanations fit: the panel weighed PM1 and found it unmet every time, or
the panel switched it off for the gene. The rule specifications distinguish
them — and the answer is the second, for reasons that have little to do with
structure.

## What the specifications say

237 structural criterion definitions across 74 specifications.

| Criterion | Disabled | Of | Share |
|---|---|---|---|
| PP2 | 67 | 79 | **85%** |
| BP1 | 57 | 79 | **72%** |
| PM1 | 25 | 79 | 32% |

PP2 and BP1 are close to dead letters. PM1 survives in most specs, so it is the
one worth fixing.

## Four things wrong with PM1 as it stands

**1. When PM1 is enabled, it has exactly one strength.** All 54 enabled
definitions assign `Pathogenic Moderate`. Not one panel grades it, although the
ACMG framework allows strength modulation and panels do modulate other criteria
freely (`PM2_Supporting`, `PP4_Moderate` appear throughout the corpus). PM1 is
binary in practice: on at Moderate, or off.

**2. It almost never carries a structural definition.** Only **2 of 79**
definitions (3%) cite explicit residues or ranges. The exemplar is PTEN:

> Defined to include residues in one of PTEN's catalytic motifs, which include
> the WPD loop (residues 90-94), P-loop (also described as phosphatase core,
> residues 123-130), and the TI-loop (residues 166-168)

That is what a usable structural rule looks like. **41 of 79 (52%) have no
comment at all** — no definition, no justification, nothing.

**3. The structural question is being answered with non-structural evidence.**
Where panels do justify PM1, they mostly do not reason about structure:

- *Cardiomyopathy VCEP (ACTC1, MYL2, TPM1)* — decided by cohort statistics:
  "empirical data quantifying levels of rare missense variant enrichment in HCM
  referral cohorts compared to population-based cohorts (Walsh et al. 2019)".
  ACTC1 is switched off because "there is insufficient evidence for regional
  enrichment of rare missense variants." A frequency answer to a 3-D question.
- *ENIGMA BRCA1/BRCA2* — delegated to predictors: "Considered as component of
  bioinformatic analysis (PP3/BP4)."
- *PALB2* — "Missense pathogenic variation in PALB2 is not yet confirmed as a
  mechanism of disease."
- *RASopathy (NRAS)* — the definition is not in the spec at all: "See
  supplemental material for approved functional domains and residues", then
  transferred across analogous genes (HRAS/NRAS/KRAS; MAP2K1/MAP2K2;
  SOS1/SOS2).

**4. The structured field cannot be trusted, and contains real errors.** Six
definitions marked applicable say the opposite in their text, so the effective
disable rate is **39%, not the 32% the field reports**:

| Gene | `applicability` field | Comment text |
|---|---|---|
| F8 | applicable | "Not applicable for CDH1." |
| F9 | applicable | "Not applicable for CDH1." |
| SOS1 | applicable | "Not applicable for SOS1." |
| SOS2 | applicable | "Not applicable for SOS2." |
| GP1BB | applicable | "Rule does not apply due to gene being polymorphic." |
| RS1 | applicable | "See PM2_Supporting." |

**F8 and F9 name the wrong gene entirely** — the Coagulation Factor Deficiency
panel's published specification carries CDH1's text. Anything consuming these
specs programmatically inherits that error silently.

## What this licenses

There is no consistent, machine-readable, structure-grounded definition of a
critical functional domain anywhere in ClinGen's specifications. PM1 is
off for 39% of genes, ungraded for the rest, undocumented in half, justified by
cohort frequency or delegated to predictors where justified at all, and in
places simply wrong.

That is the product: a structure-derived, graded, gene-general PM1 that a
curator can inspect and a panel could adopt. It is not evidence *extraction*,
which four 2026 systems already do. It is the layer underneath, which none of
them has.

## Next

1. Build the structural layer for the ~50 genes where PM1 is enabled, and check
   it reproduces PTEN's hand-curated catalytic motifs — that is the validation
   set, and the only gene with a definition precise enough to test against.
2. Escape the 25-record cap (recovers NF1, CP, PC too).
3. Check AlphaFold/PDB coverage for the variants in hand.
