# =============================================================================
# microsatellite_summary_statistics.R
# =============================================================================
#
# PURPOSE
#   Summarise genetic diversity and population structure in a diploid
#   microsatellite (µsat) dataset.
#
# WHAT THE SCRIPT DOES
#   1. Reads a genotype table with one row per individual: a sample-ID column,
#      a population column, and one column per locus with genotypes coded as
#      "allele1/allele2" (e.g. "152/156").
#   2. Validates the table before any analysis: required columns present,
#      unique sample IDs, every individual assigned to a population, genotypes
#      correctly formatted (no half-missing genotypes such as "152/0"), and it
#      reports missing-data rates per locus and per individual.
#   3. Converts the table to an adegenet `genind` object.
#   4. Calculates per-locus diversity:
#        - pooled over all individuals: number of alleles, observed (Ho) and
#          expected (He) heterozygosity (adegenet::summary);
#        - per population: Ho, gene diversity Hs and Fis (hierfstat::basic.stats);
#        - rarefied allelic richness per population (hierfstat::allelic.richness).
#   5. Runs a principal component analysis (PCA) on allele frequencies.
#   6. Writes all tables (CSV), figures (PNG) and the R session information to
#      the output directory.
#
# INPUT
#   A delimited text file (default ";"-separated), e.g.
#       sample_ID;Pop;Loc1;Loc2;...
#       IND001;North;152/156;201/201;...
#       IND002;South;NA;199/203;...
#   Missing genotypes may be coded with any value listed in
#   `config$missing_codes` (default: NA, empty, 0/0, 000/000, -9/-9).
#
# OUTPUT (in config$output_dir)
#   missing_by_locus.csv, missing_by_individual.csv
#   diversity_pooled_by_locus.csv     Ho, He, number of alleles (all individuals)
#   diversity_by_population_locus.csv Ho, Hs, Fis, allelic richness per pop x locus
#   diversity_by_population_mean.csv  means across loci per population
#   diversity_overall_hierfstat.csv   hierfstat overall statistics (Ho, Hs, Ht, Fst, Fis, ...)
#   pca_scores.csv, pca_variance_explained.csv
#   fig_*.png, session_info.txt
#
# USAGE
#   From the repository root:
#       Rscript R/microsatellite_summary_statistics.R
#   Edit the CONFIG block below to point to your own data.
#
# IMPORTANT ASSUMPTIONS AND INTERPRETATION NOTES
#   - Pooled He is computed over all individuals as if they formed a single
#     population. When the samples come from several differentiated
#     populations, pooled He is inflated relative to Ho (Wahlund effect), so a
#     pooled Ho < He does NOT by itself indicate inbreeding. Use the
#     per-population Ho/Hs/Fis table for that question.
#   - Rarefied allelic richness is standardised to the smallest number of
#     genotyped gene copies in any population (reported in the console output);
#     values are therefore only comparable within this dataset.
#   - The PCA uses allele frequencies, centred but not scaled
#     (config$pca_scale = FALSE), following the adegenet tutorial
#     recommendation; missing data are replaced by the mean allele frequency,
#     which pulls individuals with much missing data towards the origin.
#
# REQUIREMENTS
#   R >= 4.1; packages: adegenet, hierfstat, ade4, dplyr, tidyr, ggplot2
# =============================================================================

suppressPackageStartupMessages({
  library(adegenet)
  library(hierfstat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# CONFIG — edit these values for your dataset
# -----------------------------------------------------------------------------
config <- list(
  genotype_file = "data/example/microsatellites/genotypes.csv",
  field_sep     = ";",
  sample_col    = "sample_ID",
  pop_col       = "Pop",
  allele_sep    = "/",
  # Whole-genotype codes treated as missing when reading the file:
  missing_codes = c("NA", "", "0/0", "000/000", "-9/-9"),
  # Single-allele codes that indicate a half-missing genotype (e.g. "152/0");
  # such genotypes are reported as errors because genind cannot store them.
  missing_allele_codes = c("0", "00", "000", "NA", "-9"),
  pca_scale     = FALSE,
  pca_n_axes    = 3,
  output_dir    = "results/microsatellite_summary"
)

# -----------------------------------------------------------------------------
# FUNCTIONS
# -----------------------------------------------------------------------------

#' Read a genotype table, keeping every column as character so that allele
#' codes with leading zeros (e.g. "098/102") are not altered.
read_genotype_table <- function(path, field_sep, missing_codes) {
  if (!file.exists(path)) {
    stop("Genotype file not found: ", path, call. = FALSE)
  }
  utils::read.csv(path, sep = field_sep, colClasses = "character",
                  na.strings = missing_codes, check.names = FALSE,
                  strip.white = TRUE)
}

#' TRUE for genotypes made of exactly two non-missing alleles.
is_valid_diploid_genotype <- function(x, allele_sep, missing_allele_codes) {
  parts <- strsplit(x, allele_sep, fixed = TRUE)
  two_alleles <- vapply(parts, function(p) {
    length(p) == 2 && all(nzchar(p)) && !any(p %in% missing_allele_codes)
  }, logical(1))
  # strsplit drops a trailing empty field ("152/" -> "152"), so check explicitly
  two_alleles & !endsWith(x, allele_sep)
}

#' Validate the genotype table; stops with an informative message on hard
#' errors and returns the names of the locus columns.
validate_genotype_table <- function(df, sample_col, pop_col, allele_sep,
                                    missing_allele_codes) {
  missing_cols <- setdiff(c(sample_col, pop_col), names(df))
  if (length(missing_cols) > 0) {
    stop("Required column(s) not found: ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }
  locus_cols <- setdiff(names(df), c(sample_col, pop_col))
  if (length(locus_cols) == 0) stop("No locus columns found.", call. = FALSE)
  if (nrow(df) == 0) stop("The genotype table has no rows.", call. = FALSE)

  ids <- df[[sample_col]]
  if (anyNA(ids) || any(ids == "")) {
    stop("Some rows have no sample ID.", call. = FALSE)
  }
  dup_ids <- unique(ids[duplicated(ids)])
  if (length(dup_ids) > 0) {
    stop("Duplicated sample IDs: ", paste(head(dup_ids, 10), collapse = ", "),
         call. = FALSE)
  }
  pops <- df[[pop_col]]
  if (anyNA(pops) || any(pops == "")) {
    stop("Some individuals have no population assigned.", call. = FALSE)
  }

  # Check the format of every non-missing genotype
  invalid <- lapply(locus_cols, function(locus) {
    g <- df[[locus]]
    bad <- !is.na(g) & !is_valid_diploid_genotype(g, allele_sep,
                                                  missing_allele_codes)
    if (any(bad)) {
      data.frame(sample_id = ids[bad], locus = locus, genotype = g[bad])
    }
  })
  invalid <- do.call(rbind, invalid)
  if (!is.null(invalid) && nrow(invalid) > 0) {
    print(utils::head(invalid, 20))
    stop(nrow(invalid), " genotype(s) are not two alleles separated by '",
         allele_sep, "' (first 20 shown above). Correct or set them to ",
         "missing in the input file.", call. = FALSE)
  }
  locus_cols
}

#' Missing-data rates per locus and per individual.
summarise_missing <- function(geno, ids) {
  miss <- is.na(geno)
  list(
    by_locus = data.frame(locus = colnames(geno),
                          n_missing = colSums(miss),
                          prop_missing = round(colMeans(miss), 4),
                          row.names = NULL),
    by_individual = data.frame(sample_id = ids,
                               n_missing = rowSums(miss),
                               prop_missing = round(rowMeans(miss), 4),
                               row.names = NULL)
  )
}

#' Convert a loci x populations matrix (or data frame) to long format.
matrix_to_long <- function(m, value_name) {
  df <- as.data.frame(m, check.names = FALSE)
  df$locus <- rownames(m)
  tidyr::pivot_longer(df, cols = -dplyr::all_of("locus"),
                      names_to = "population", values_to = value_name)
}

save_plot <- function(plot, filename, out_dir, width = 8, height = 6) {
  ggplot2::ggsave(file.path(out_dir, filename), plot, width = width,
                  height = height, dpi = 300)
}

rotated_x_labels <- ggplot2::theme(
  axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
)

# -----------------------------------------------------------------------------
# ANALYSIS
# -----------------------------------------------------------------------------
main <- function(cfg) {
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Read and validate ------------------------------------------------------
  raw <- read_genotype_table(cfg$genotype_file, cfg$field_sep,
                             cfg$missing_codes)
  locus_cols <- validate_genotype_table(raw, cfg$sample_col, cfg$pop_col,
                                        cfg$allele_sep,
                                        cfg$missing_allele_codes)
  ids  <- raw[[cfg$sample_col]]
  pops <- factor(raw[[cfg$pop_col]])
  geno <- raw[, locus_cols, drop = FALSE]

  message("Read ", nrow(geno), " individuals, ", ncol(geno), " loci, ",
          nlevels(pops), " populations.")
  print(table(population = pops))

  missing <- summarise_missing(geno, ids)
  utils::write.csv(missing$by_locus,
                   file.path(cfg$output_dir, "missing_by_locus.csv"),
                   row.names = FALSE)
  utils::write.csv(missing$by_individual,
                   file.path(cfg$output_dir, "missing_by_individual.csv"),
                   row.names = FALSE)

  # 2. Convert to genind -------------------------------------------------------
  gi <- adegenet::df2genind(geno, sep = cfg$allele_sep, ploidy = 2,
                            ind.names = ids, pop = pops)

  # 3. Pooled diversity per locus ---------------------------------------------
  gi_summary <- summary(gi)
  loci <- adegenet::locNames(gi)
  pooled <- data.frame(
    locus     = loci,
    n_alleles = as.integer(gi_summary$loc.n.all[loci]),
    ho        = unname(gi_summary$Hobs[loci]),
    he        = unname(gi_summary$Hexp[loci])
  )

  # 4. Per-population diversity (hierfstat) ------------------------------------
  hf <- hierfstat::genind2hierfstat(gi)
  bstats <- hierfstat::basic.stats(hf, diploid = TRUE)
  ar <- hierfstat::allelic.richness(hf)
  message("Allelic richness rarefied to ", ar$min.all, " gene copies.")

  by_pop <- matrix_to_long(bstats$Ho, "ho") |>
    dplyr::left_join(matrix_to_long(bstats$Hs, "hs"),
                     by = c("locus", "population")) |>
    dplyr::left_join(matrix_to_long(bstats$Fis, "fis"),
                     by = c("locus", "population")) |>
    dplyr::left_join(matrix_to_long(ar$Ar, "allelic_richness"),
                     by = c("locus", "population"))

  by_pop_mean <- by_pop |>
    dplyr::group_by(.data$population) |>
    dplyr::summarise(dplyr::across(c("ho", "hs", "fis", "allelic_richness"),
                                   ~ mean(.x, na.rm = TRUE)),
                     n_loci = dplyr::n(), .groups = "drop")

  overall <- data.frame(statistic = names(bstats$overall),
                        value = unname(bstats$overall))

  utils::write.csv(pooled, file.path(cfg$output_dir,
                                     "diversity_pooled_by_locus.csv"),
                   row.names = FALSE)
  utils::write.csv(by_pop, file.path(cfg$output_dir,
                                     "diversity_by_population_locus.csv"),
                   row.names = FALSE)
  utils::write.csv(by_pop_mean, file.path(cfg$output_dir,
                                          "diversity_by_population_mean.csv"),
                   row.names = FALSE)
  utils::write.csv(overall, file.path(cfg$output_dir,
                                      "diversity_overall_hierfstat.csv"),
                   row.names = FALSE)
  print(by_pop_mean)

  # 5. Figures -----------------------------------------------------------------
  p_ho_he <- ggplot(pooled, aes(x = .data$ho, y = .data$he,
                                label = .data$locus)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_point(size = 3) +
    geom_text(nudge_y = 0.02, size = 3) +
    labs(title = "Observed vs expected heterozygosity (all individuals pooled)",
         subtitle = "Pooled He is inflated when populations differ (Wahlund effect)",
         x = "Observed heterozygosity (Ho)",
         y = "Expected heterozygosity (He)") +
    theme_bw()

  p_ho_he_locus <- pooled |>
    tidyr::pivot_longer(c("ho", "he"), names_to = "statistic",
                        values_to = "heterozygosity") |>
    dplyr::mutate(statistic = dplyr::recode(.data$statistic,
                                            ho = "Observed (Ho)",
                                            he = "Expected (He)")) |>
    ggplot(aes(x = .data$locus, y = .data$heterozygosity,
               shape = .data$statistic)) +
    geom_point(size = 3) +
    labs(title = "Ho and He per locus (all individuals pooled)",
         x = "Locus", y = "Heterozygosity", shape = NULL) +
    theme_bw() + rotated_x_labels

  p_alleles <- ggplot(pooled, aes(x = .data$locus, y = .data$n_alleles)) +
    geom_col() +
    labs(title = "Number of alleles per locus", x = "Locus",
         y = "Number of alleles") +
    theme_bw() + rotated_x_labels

  p_ar <- ggplot(by_pop, aes(x = .data$locus, y = .data$allelic_richness,
                             fill = .data$population)) +
    geom_col(position = "dodge") +
    labs(title = "Allelic richness (rarefied)",
         subtitle = paste("Rarefied to", ar$min.all, "gene copies"),
         x = "Locus", y = "Allelic richness", fill = "Population") +
    theme_bw() + rotated_x_labels

  p_ho_hs_pop <- ggplot(by_pop, aes(x = .data$ho, y = .data$hs)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_point() +
    facet_wrap(~ population) +
    labs(title = "Observed heterozygosity vs gene diversity within populations",
         x = "Observed heterozygosity (Ho)", y = "Gene diversity (Hs)") +
    theme_bw()

  save_plot(p_ho_he, "fig_ho_vs_he_pooled.png", cfg$output_dir)
  save_plot(p_ho_he_locus, "fig_ho_he_per_locus.png", cfg$output_dir)
  save_plot(p_alleles, "fig_alleles_per_locus.png", cfg$output_dir)
  save_plot(p_ar, "fig_allelic_richness.png", cfg$output_dir, width = 10)
  save_plot(p_ho_hs_pop, "fig_ho_vs_hs_by_population.png", cfg$output_dir)

  # 6. PCA -----------------------------------------------------------------------
  allele_freq <- adegenet::tab(gi, freq = TRUE, NA.method = "mean")
  pca <- ade4::dudi.pca(allele_freq, center = TRUE, scale = cfg$pca_scale,
                        scannf = FALSE, nf = cfg$pca_n_axes)
  var_explained <- 100 * pca$eig / sum(pca$eig)

  pca_scores <- data.frame(sample_id = adegenet::indNames(gi),
                           population = adegenet::pop(gi),
                           pca$li, row.names = NULL)
  utils::write.csv(pca_scores, file.path(cfg$output_dir, "pca_scores.csv"),
                   row.names = FALSE)
  utils::write.csv(data.frame(axis = seq_along(var_explained),
                              eigenvalue = pca$eig,
                              percent_variance = round(var_explained, 3)),
                   file.path(cfg$output_dir, "pca_variance_explained.csv"),
                   row.names = FALSE)

  p_pca <- ggplot(pca_scores, aes(x = .data$Axis1, y = .data$Axis2,
                                  colour = .data$population)) +
    geom_hline(yintercept = 0, colour = "grey80") +
    geom_vline(xintercept = 0, colour = "grey80") +
    geom_point(size = 2.5, alpha = 0.8) +
    labs(title = "PCA of allele frequencies",
         x = sprintf("PC1 (%.1f%%)", var_explained[1]),
         y = sprintf("PC2 (%.1f%%)", var_explained[2]),
         colour = "Population") +
    theme_bw()
  save_plot(p_pca, "fig_pca.png", cfg$output_dir)

  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(cfg$output_dir, "session_info.txt"))
  message("Results written to ", normalizePath(cfg$output_dir))

  invisible(list(genind = gi, pooled = pooled, by_population = by_pop,
                 by_population_mean = by_pop_mean, allelic_richness = ar,
                 pca = pca, missing = missing))
}

# Run the analysis unless the file is sourced only for its functions
# (the tests set options(cgw.source_only = TRUE)).
if (!isTRUE(getOption("cgw.source_only"))) {
  results <- main(config)
}
