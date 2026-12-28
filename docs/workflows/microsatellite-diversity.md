# Microsatellites: genetic diversity and structure

Script: [`R/microsatellite_summary_statistics.R`](../../R/microsatellite_summary_statistics.R)

## Question

How much genetic diversity does each population hold, is any population inbred, and how
different are the populations from each other?

## Input

The input is a delimited table (`;` by default) with one row per individual: a sample ID, a
population, and one column per locus coded `allele1/allele2`.

```
sample_ID;Pop;Loc01;Loc02;Loc03;...;Loc05;...
IND001;pop_1;152/154;205/229;090/092;...;0/0;...
```

- Missing genotypes may be coded as `NA`, an empty cell, `0/0`, `000/000` or `-9/-9`.
- Alleles with leading zeros, such as `090`, are kept as written.

The example data in [`data/example/microsatellites/`](../../data/example/microsatellites/) are
simulated:

- 3 populations of 20 individuals each, and 10 loci;
- `pop_2` is inbred (target Fis 0.25);
- `pop_3` is differentiated (Fst 0.15 against the others);
- about 6% of the genotypes are missing.

## Method

1. **Validate before analysing.** The script stops with a clear message if any of these checks
   fail:
   - required columns are present;
   - sample IDs are unique;
   - every individual has a population;
   - every genotype is well formed, with no half-missing genotypes such as `152/0`.

   It reports missing data per locus and per individual.
2. **Convert** the table to an adegenet `genind` object.
3. **Compute diversity** in three ways:
   - pooled over all individuals: number of alleles, Ho and He (`adegenet::summary`);
   - per population: Ho, gene diversity Hs and Fis (`hierfstat::basic.stats`), plus the
     overall F-statistics (Fst, Fis, Dest);
   - rarefied allelic richness per population (`hierfstat::allelic.richness`).
4. **Run a PCA** on allele frequencies (`ade4::dudi.pca`), centred but not scaled. Missing
   data are replaced by the mean frequency.

## Output

All files are written to `results/microsatellite_summary/`:

- `missing_by_locus.csv` and `missing_by_individual.csv`
- `diversity_pooled_by_locus.csv`, `diversity_by_population_locus.csv` and
  `diversity_by_population_mean.csv`
- `diversity_overall_hierfstat.csv`
- `pca_scores.csv` and `pca_variance_explained.csv`
- figures (`fig_*.png`) and `session_info.txt`

![Observed heterozygosity (Ho) against gene diversity (Hs) per population and locus](../figures/microsat_ho_vs_hs.png)

Points below the diagonal have fewer heterozygotes than expected from the population's own
allele frequencies.

Means across loci on the example data:

| Population | Ho | Hs | Fis | Allelic richness |
|---|---|---|---|---|
| pop_1 | 0.85 | 0.82 | −0.03 | 6.7 |
| pop_2 | 0.58 | 0.80 | **0.27** | 6.4 |
| pop_3 | 0.73 | 0.67 | −0.11 | **5.0** |

- **pop_2 (inbred):** Fis 0.27, close to the simulated 0.25.
- **pop_3 (differentiated):** lower allelic richness, and it separates on PCA axis 1
  ([`../figures/microsat_pca.png`](../figures/microsat_pca.png)).
- **Overall differentiation:** Fst 0.032 and Jost's D 0.16 across the three populations
  (`diversity_overall_hierfstat.csv`).

## Interpretation and caveats

- **Wahlund effect.** Pooled He treats all individuals as one population. When populations
  differ, pooled He is inflated, so pooled Ho < He does **not** by itself mean inbreeding. Use
  the per-population Ho, Hs and Fis to answer the inbreeding question.
- **Allelic richness is rarefied** to the smallest number of gene copies in any population. The
  script prints that number. The values are therefore only comparable within one dataset.
- **Fis has more than one cause.** A positive Fis can mean inbreeding, but also null alleles or
  allelic dropout at a locus. If one locus drives the population's Fis, check that locus before
  concluding inbreeding.
- **Missing data in the PCA.** Mean imputation pulls poorly genotyped individuals towards the
  origin. Check `missing_by_individual.csv` before interpreting individuals near the centre.
- **Small samples.** With about 20 individuals per population, the confidence intervals of Hs
  and Fis are wide. Report the values as estimates.

## Decision

A conservation manager or studbook keeper uses the output to:

- **Flag inbred populations.** A population with clearly positive Fis across loci (here pop_2)
  is a candidate for genetic rescue or for pairings that minimise kinship.
- **Choose source populations.** A differentiated population with lower allelic richness (here
  pop_3) may be a distinct unit to manage separately. It is also a poor source if the goal is
  to add diversity.
- **Monitor over time.** Rerunning the same script on later samples, with the same loci and
  rarefaction, tracks whether management is keeping diversity stable.
- **Trust the data first.** The validation step and the missing-data report decide whether the
  dataset is fit for these decisions at all.
