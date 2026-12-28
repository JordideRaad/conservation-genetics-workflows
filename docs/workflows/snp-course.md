# SNP genotypes for conservation management (course exercises)

Script: [`R/snp_conservation_genetics_course.R`](../../R/snp_conservation_genetics_course.R)

## Question

Starting from raw SNP genotypes, this workflow answers the everyday questions of a
conservation manager:

- How many markers do we need to tell individuals apart?
- Is this unknown sample one of our animals?
- Who are an offspring's parents?
- How diverse are our populations?
- Are the markers in Hardy–Weinberg equilibrium (HWE), or is there hidden structure?

The script has six modules, each answering one of these questions. Each can be switched on or
off in `config$run_modules`.

## Input

The SNP genotypes are in snpReady "long" format: one row per sample and marker, with alleles
as nucleotides.

```
sample marker    allele1 allele2
CAND01 snp_p0001 T       T
CAND01 snp_p0002 A       A
```

There are also population metadata files (ID and population) and a small microsatellite file
in STRUCTURE format.

The example data in [`data/example/snp_course/`](../../data/example/snp_course/) are simulated,
one dataset per module:

| Module | Dataset |
|---|---|
| captive | 30 animals in 2 groups, 500 SNPs; contains a family of full sibs and some markers and one individual with a poor call rate |
| identification | 25 reference individuals, plus an `Unknown` that is a resample of REF017 with genotyping errors |
| parentage | 20 candidate parents and 3 offspring with known parents |
| diversity | 4 populations with increasing drift |
| hwe | 3 sub-populations sampled as one population |
| structure_pca | microsatellites in STRUCTURE format |

The true answers are in [`truth.csv`](../../data/example/snp_course/truth.csv).

## Method

- **SNP quality control** (`snpReady::raw.data`). Individuals with more than 30% missing data
  are removed (`sweep_sample`), and so are markers with a call rate below 0.90 or a MAF below
  0.05. Genotypes still missing after QC are imputed with the Wright method, seeded, because
  the relationship matrix needs a complete matrix. The script reports the number of imputed
  genotypes.
- **Probability of identity.** PID and PIDsib are calculated per marker, then cumulated over
  the markers ranked from most to least informative. The script also reports how many markers
  are needed to reach PID < 0.005.
- **Genomic relationship matrix.** VanRaden's matrix is built with `snpReady::G.matrix`. It
  drives identification (the closest reference to the unknown) and parentage (the closest
  candidates to each offspring), each shown as a heatmap and a ranked table.
- **Diversity.** The `snpReady::popgen` summary is produced for each population.
- **HWE.** Each marker is tested with a chi-square test, first for the pooled sample and then
  per sub-population. P-values are adjusted with Benjamini–Hochberg. The module then runs a
  PCA and a DAPC (`adegenet`) with cross-validation.

## Output

The files are written to `results/snp_course/<module>/`:

- the QC summary;
- PID tables and the cumulative PID curve;
- the relationship matrix, as CSV and heatmap;
- ranked relatives for each focal individual;
- the HWE results per marker and a summary per group;
- the DAPC assignment and cross-validation, and the PCA figures.

![Relationship heatmap for one offspring and the candidate parents](../figures/snp_course_parentage_heatmap.png)

What the run finds on the example data:

- **PID:** 6 markers reach PID < 0.005, but PIDsib < 0.005 needs 11
  ([`../figures/snp_course_pid_cumulative.png`](../figures/snp_course_pid_cumulative.png)).
- **Identification:** the unknown's closest reference is REF017, with a relationship of 0.80.
  The next best is 0.05.
- **Parentage:** for all three offspring, the two true parents rank 1st and 2nd. Their
  relationships are 0.21–0.54, and the third-ranked candidate is at most 0.06.
- **HWE in the pooled sample:** 35 of 212 markers have p < 0.05, against 10.6 expected by chance,
  and 12 remain significant after Benjamini–Hochberg. This is the Wahlund effect.
- **HWE per sub-population:** 7–8 markers per group have p < 0.05 (about 10 expected) and 0–1 are
  significant after the correction. The DAPC assigns all individuals correctly.
- **Imputation:** 95 genotypes (under 1.3%) are imputed in the captive dataset.

## Interpretation and caveats

- **PID assumes independent loci.** The cumulative PID multiplies over markers, which assumes
  linkage equilibrium. With dense SNPs, prune for LD first, or the PID is far too optimistic.
  Use PIDsib (Waits et al. 2001) whenever relatives may be in the sample.
- **What the relationship values mean.** On the GRM, off-diagonal values are about 2 × kinship:
  about 0.5 for parent–offspring and full sibs, and 0.25 for half sibs. The values are
  relative to *this* sample's allele frequencies. A parent and a full sib cannot be told apart
  from this value alone. A complete parentage analysis would also check for opposite
  homozygotes.
- **Identity is not proof.** A value of 0.80 instead of the theoretical 1.0 for the same
  individual reflects genotyping errors and missing data. The gap to the next candidate is
  what makes the identification convincing.
- **Multiple testing in HWE.** About 5% of markers fail at p < 0.05 by chance. Report the
  BH-adjusted results.
- **The Wahlund effect in HWE.** Many HWE failures in a pooled sample point to population
  structure rather than to bad markers. Test within groups before removing markers.
- **Imputation pulls towards the mean.** Imputed genotypes come from the sample's own allele
  frequencies. With much missing data, imputation underestimates relationships and
  differentiation. Tighten the QC thresholds rather than impute heavily.
- **Do not use the snpReady "Ne".** The diversity table contains a value labelled `Ne`. snpReady
  computes it as *n* / (2 × mean inbreeding F), where F is measured against the sample's own
  allele frequencies, so the mean F is close to zero by construction. On the example data it
  gives
  - +3,255 for pop1;
  - −580, −4,464 and −571 for pops 2 to 4, which were simulated with increasing drift.

  A negative effective population size is meaningless. This is **not** an estimate of the
  effective population size. Use LD-based or temporal methods (e.g. NeEstimator) for Ne. The
  script keeps the table for the course exercise, but the `Va` and `Vd` columns and the marker
  counts are the usable diversity measures.

## Decision

A conservation manager uses the output to:

- **Size a genotyping panel.** The number of markers needed for PIDsib < 0.005 sets the minimum
  panel for individual identification in the field.
- **Confirm identity.** Link a seized, found or relabelled sample to a known individual when
  one reference clearly stands out, and resample when none does.
- **Correct pedigrees.** Replace unknown or wrong parentage in the studbook when two candidates
  clearly stand out for an offspring.
- **Define management units.** HWE failures that disappear within sub-populations, together
  with a clean DAPC assignment, support managing the sub-populations as separate units.
