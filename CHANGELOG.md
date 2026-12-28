# Changelog

Changes to the analysis scripts that could affect results, or that change how
they are configured, with the reason. Newest first.

## Unreleased

### Removed
- The freezer temperature-log workflow (script, simulator, example data,
  tests and docs): it is a laboratory utility, not a conservation-genetics
  analysis.

### Changed
- `melting_curve_species_identification.R`: primer sets in the defaults and
  example data are named `P1`-`P4` (generic names). Column names are now
  parsed so that a primer-set name may contain digits; it must still start
  with a letter, so a trailing sample number (`Sample_001`) is reported as
  unparseable, as before. Results on the example data are unchanged.

### Fixed
- `snp_conservation_genetics_course.R`, HWE module: **changes results.**
  `snpReady::popgen()` returns `chiSq = 0, pval = 0` for markers that are
  monomorphic within a group. `hwe_summary()` counted every p == 0 as a
  significant deviation, so per-group HWE counts were inflated by markers
  that cannot be tested. Such markers are now set to NA (not tested). A
  genuine p == 0 with a large chi-square still counts as significant. On the
  example data, each sub-population went from 16-20 to 10 markers with
  p < 0.05 (about 11 expected by chance), and from 6-11 to 0-1
  BH-significant markers.
- `snp_conservation_genetics_course.R`, HWE module: the loop over
  `popgen()$bygroup` also visited its `F.stats` element, which has no HWE
  columns, so the module stopped with an error. It now loops only over
  groups with HWE results (`hwe_group_names()`).
- `snp_conservation_genetics_course.R`: `add.scatter.eig()` and `scatter()`
  were called with the `adegenet::` prefix but are exported by `ade4`. The
  structure_pca, captive and hwe modules stopped at their PCA or DAPC
  figure. They are now called as `ade4::`; `scatter()` still dispatches to
  adegenet's DAPC method.
- `microsatellite_summary_statistics.R`: `genind2hierfstat()` was called as
  `adegenet::genind2hierfstat`. The function is exported by `hierfstat`, so
  the script stopped at step 4 (per-population diversity) and the end-to-end
  test failed. It is now called as `hierfstat::genind2hierfstat`. No change
  to the statistics, since the step never ran before.

### Changed
- `snp_conservation_genetics_course.R`: **changes results when the data have
  missing genotypes.** Missing genotypes left after QC are now imputed
  (`config$snp_qc$impute = TRUE`, `impute_type = "wright"`, seeded). Before,
  QC ran with `imput = FALSE`, and `snpReady::G.matrix()` stopped on any
  missing value, so the captive, identification and parentage modules only
  worked on complete data. The number of imputed genotypes is reported per
  module. The diversity and HWE modules now inherit the imputation settings
  from `snp_qc` (their thresholds are unchanged). Set `impute = FALSE` to
  get the old behaviour.

### Changed (configuration only, no change to the analysis)
- `melting_curve_species_identification.R`: curves in the figures are now
  LOESS-smoothed with `config$loess_span = 0.2` instead of R's default 0.75,
  which flattened and widened sharp melt peaks so that unknowns looked unlike
  their reference. Display only: Tm is still estimated from the raw values.
- `melting_curve_species_identification.R`: `flagged_sample_patterns`
  defaults to the failed run in the example data (`^Unknown_008_`).
- Default input paths now point to the synthetic example data in
  `data/example/<workflow>/`. The course script now writes to
  `results/snp_course` instead of `results/congen_course`.
- Generic names replace real species and course dataset names:
  - melting curves: reference source groups → `species_A`/`species_B`
    (config keys and file names);
  - course script: dataset-named modules → `identification`/`parentage`
    (config keys, `run_modules`, function names and output folders); course
    file names → generic names.
- `snp_conservation_genetics_course.R`: `structure_pca$n_ind` and `$n_loc`
  default to the example STRUCTURE file (45, 8) instead of `NA`. With `NA`,
  the default run always stopped at the first module.
- Example sample IDs and the chromosome accession in comments and tests are
  now generic (`IND001`, `CM000001.1`).
