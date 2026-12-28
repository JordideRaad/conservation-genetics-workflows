# =============================================================================
# snp_conservation_genetics_course.R
# =============================================================================
#
# PURPOSE
#   Practical exercises for a conservation-genetics course: from raw SNP
#   genotypes to the questions conservation managers ask — How diverse is the
#   population? Can individuals be identified? Who is related to whom? Are
#   markers in Hardy-Weinberg equilibrium? Is there population structure?
#
# WHAT THE SCRIPT DOES (each part is a module that can be switched on or off
# in config$run_modules)
#   structure_pca  PCA of a microsatellite dataset supplied in STRUCTURE format.
#   captive        SNP quality control (snpReady), population-genetic summary,
#                  probability of identity (PID and PIDsib) with cumulative
#                  curves, a VanRaden genomic relationship matrix (GRM) and a
#                  PCA of a (hypothetical) captive population.
#   identification Individual identification: which reference individuals are
#                  genomically most similar to an unknown sample?
#   parentage      Parentage: which candidate individuals are most related to
#                  each offspring?
#   diversity      Diversity statistics (snpReady::popgen "Variability" table,
#                  used in the course for Ne) for several populations.
#   hwe            Hardy-Weinberg tests per marker for the whole sample and per
#                  sub-population (with false-discovery-rate correction),
#                  followed by PCA and DAPC of the sub-populations.
#
# INPUT
#   All files live in config$data_dir; file names and column names are set in
#   the CONFIG block. SNP genotype files are in snpReady "long" format: one row
#   per sample x marker, columns: sample ID, marker ID, allele 1, allele 2
#   (nucleotides). Population metadata files contain one row per individual
#   with an ID and a population column.
#
# OUTPUT (in config$output_dir/<module>/)
#   CSV tables (QC reports, PID tables, relationship rankings, HWE results,
#   DAPC cross-validation), PNG figures and session_info.txt.
#
# USAGE
#   From the repository root:
#       Rscript R/snp_conservation_genetics_course.R
#   Or open in RStudio, adjust CONFIG and run `results <- main(config)`.
#
# INTERPRETATION NOTES
#   - PID / PIDsib: the cumulative values are products over loci and therefore
#     assume loci are independent (linkage equilibrium). With dense SNP panels
#     prune for LD first, otherwise the cumulative PID is over-optimistic.
#     PIDsib is the conservative upper bound to use when relatives may be
#     present (Waits et al. 2001, Mol. Ecol. 10: 249-256).
#   - VanRaden GRM: diagonal ~ 1 + F (inbreeding); off-diagonal values are
#     ~2 x kinship, i.e. ~0.5 for parent-offspring and full sibs, ~0.25 for
#     half sibs, relative to the allele frequencies of THIS sample.
#   - HWE: with many markers, ~5% are expected to have p < 0.05 by chance. The
#     script therefore also reports Benjamini-Hochberg adjusted p-values.
#     Markers that are monomorphic within a group cannot be tested and are
#     reported as not tested.
#   - Missing genotypes left after QC are imputed (config$snp_qc$impute,
#     Wright method by default) because the GRM needs a complete matrix. The
#     console reports how many genotypes were imputed. Imputation draws from
#     the sample's own allele frequencies, so with much missing data it pulls
#     individuals towards the population average: relationships and
#     differentiation are underestimated, and PID/HWE statistics are computed
#     partly on imputed values. Prefer a stricter call_rate / sweep_sample
#     over heavy imputation.
#   - The snpReady "Variability" table is a summary statistic from popgen();
#     check ?snpReady::popgen for how its Ne is defined. It is not an LD-based
#     or temporal Ne estimate (e.g. NeEstimator) and should be presented as such.
#
# REQUIREMENTS
#   R >= 4.1; packages: snpReady (requires Bioconductor 'impute'), adegenet,
#   ade4, pheatmap, ggplot2. See R/install_packages.R.
# =============================================================================

suppressPackageStartupMessages({
  library(snpReady)
  library(adegenet)
  library(pheatmap)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
config <- list(
  data_dir    = "data/example/snp_course",
  output_dir  = "results/snp_course",
  seed        = 2025,   # fixed seed for the random steps (DAPC cross-validation)
  run_modules = c("structure_pca", "captive", "identification", "parentage",
                  "diversity", "hwe"),

  # Default SNP QC thresholds for snpReady::raw.data()
  # sweep_sample: remove samples with a missing-data proportion above this value
  # call_rate:    keep markers called in at least this proportion of samples
  # maf:          keep markers with minor allele frequency >= this value
  # impute:       impute the missing genotypes left after QC. The genomic
  #               relationship matrix (snpReady::G.matrix) does not accept
  #               missing values.
  # impute_type:  "wright" draws each missing genotype from the marker's allele
  #               frequency and the individual's inbreeding (integer 0/1/2;
  #               random, so the seed above fixes the result). "mean" and
  #               "knni" can give non-integer dosages, which the PCA/DAPC
  #               conversion (dosage_to_genind) rejects.
  # Module-specific qc lists below override these values.
  snp_qc = list(sweep_sample = 0.3, call_rate = 0.90, maf = 0.05,
                impute = TRUE, impute_type = "wright"),

  structure_pca = list(
    file = "wild_population_microsatellites.str",
    # read.structure() needs these to run non-interactively. The defaults
    # match the example file; change them for your own file.
    n_ind = 45L, n_loc = 8L,
    onerowperind = FALSE, col_lab = 1, col_pop = 2, row_marknames = 1,
    missing_code = "-9"
  ),
  captive = list(
    genotypes = "captive_population_genotypes.txt", genotype_sep = "",
    metadata = "captive_population_metadata.csv", metadata_sep = ";",
    id_col = "ID", pop_col = "Pop",
    pid_threshold = 0.005   # horizontal reference line in the PID figure
  ),
  identification = list(
    genotypes = "identification_genotypes.txt", genotype_sep = "",
    focal = "Unknown", n_top = 10
  ),
  parentage = list(
    genotypes = "parentage_genotypes.txt", genotype_sep = "",
    focal = c("offspring_1", "offspring_2", "offspring_3"), n_top = 10,
    # A near-zero MAF filter keeps rare alleles, which are informative for
    # parentage; all other thresholds as in snp_qc.
    maf = 0.001
  ),
  diversity = list(
    genotypes = c(pop1 = "pop1.txt", pop2 = "pop2.txt",
                  pop3 = "pop3.txt", pop4 = "pop4.txt"),
    genotype_sep = "",
    qc = list(sweep_sample = 0.5, call_rate = 0.95, maf = 0.05)
  ),
  hwe = list(
    genotypes = "hwe_population.csv", genotype_sep = ";",
    metadata = "hwe_subpopulations.csv", metadata_sep = ";",
    id_col = "ID", pop_col = "Pop",
    qc = list(sweep_sample = 0.5, call_rate = 0.95, maf = 0.10),
    alpha = 0.05,
    dapc_contribution_threshold = 0.07
  )
)

# -----------------------------------------------------------------------------
# GENERAL HELPERS
# -----------------------------------------------------------------------------

data_path <- function(cfg, file) file.path(cfg$data_dir, file)

module_dir <- function(cfg, module) {
  path <- file.path(cfg$output_dir, module)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

#' Draw a base-graphics plot into a PNG file.
save_base_plot <- function(path, plot_fun, width = 2000, height = 1600,
                           res = 300) {
  grDevices::png(path, width = width, height = height, res = res)
  on.exit(grDevices::dev.off())
  plot_fun()
  invisible(path)
}

write_table <- function(x, dir, file) {
  utils::write.csv(x, file.path(dir, file), row.names = FALSE)
}

# -----------------------------------------------------------------------------
# SNP DATA HELPERS
# -----------------------------------------------------------------------------

#' Read a long-format SNP genotype file and report its dimensions.
read_long_genotypes <- function(path, sep = "") {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  geno <- utils::read.table(path, header = TRUE, sep = sep,
                            na.strings = "NA", stringsAsFactors = FALSE)
  if (ncol(geno) < 4) {
    stop(path, ": expected >= 4 columns (sample, marker, allele1, allele2).",
         call. = FALSE)
  }
  dup <- duplicated(geno[, 1:2])
  if (any(dup)) {
    stop(path, ": ", sum(dup), " duplicated sample x marker rows.",
         call. = FALSE)
  }
  message(basename(path), ": ", length(unique(geno[[1]])), " samples, ",
          length(unique(geno[[2]])), " markers, ", nrow(geno), " rows.")
  geno
}

#' SNP quality control with snpReady::raw.data, optionally followed by
#' imputation of the missing genotypes that remain (qc$impute, qc$impute_type).
#' Returns the cleaned 0/1/2 dosage matrix (samples x markers), the QC report
#' and the number of genotypes that were imputed (reported, never silent).
run_snp_qc <- function(geno, qc, seed = NULL) {
  impute <- isTRUE(qc$impute)
  impute_type <- if (is.null(qc$impute_type)) "wright" else qc$impute_type
  if (!is.null(seed)) set.seed(seed)   # Wright imputation is random
  ready <- snpReady::raw.data(data = as.matrix(geno), frame = "long",
                              base = TRUE, sweep.sample = qc$sweep_sample,
                              call.rate = qc$call_rate, maf = qc$maf,
                              imput = impute, imput.type = impute_type)
  print(ready$report)
  M <- ready$M.clean
  message("After QC: ", nrow(M), " samples x ", ncol(M), " markers.")

  # Missing genotypes among the samples and markers that passed QC
  kept <- geno[[1]] %in% rownames(M) & geno[[2]] %in% colnames(M)
  n_missing <- sum(kept & (is.na(geno[[3]]) | is.na(geno[[4]])))
  n_imputed <- if (impute) n_missing else 0L
  if (n_missing > 0) {
    message(if (impute) "Imputed " else "Not imputed (impute = FALSE): ",
            n_missing, " missing genotype(s) (",
            round(100 * n_missing / length(M), 2), "% of the matrix)",
            if (impute) paste0(" with method '", impute_type, "'.") else ".")
  }
  list(M = M, report = ready$report, n_imputed = n_imputed)
}

#' Match a metadata table to the samples that survived QC (by ID, never by
#' row position). Samples removed by QC are reported; samples without
#' metadata stop the analysis.
align_metadata <- function(sample_ids, metadata, id_col, pop_col) {
  for (col in c(id_col, pop_col)) {
    if (!col %in% names(metadata)) {
      stop("Metadata column not found: ", col, call. = FALSE)
    }
  }
  if (anyDuplicated(metadata[[id_col]])) {
    stop("Duplicated IDs in metadata.", call. = FALSE)
  }
  idx <- match(sample_ids, metadata[[id_col]])
  if (anyNA(idx)) {
    stop("No metadata for: ",
         paste(sample_ids[is.na(idx)], collapse = ", "), call. = FALSE)
  }
  dropped <- setdiff(metadata[[id_col]], sample_ids)
  if (length(dropped) > 0) {
    message("In metadata but removed by QC (", length(dropped), "): ",
            paste(dropped, collapse = ", "))
  }
  metadata[idx, , drop = FALSE]
}

#' Convert a 0/1/2 dosage matrix to a genind object. Each SNP becomes a
#' biallelic locus with alleles "1" and "2" (0 -> 1/1, 1 -> 1/2, 2 -> 2/2).
dosage_to_genind <- function(M, pop) {
  codes <- c("0" = "1/1", "1" = "1/2", "2" = "2/2")
  geno_chr <- matrix(unname(codes[as.character(M)]), nrow = nrow(M),
                     dimnames = dimnames(M))
  if (any(!is.na(M) & is.na(geno_chr))) {
    stop("Dosage matrix contains values other than 0, 1, 2 or NA.",
         call. = FALSE)
  }
  adegenet::df2genind(as.data.frame(geno_chr, stringsAsFactors = FALSE),
                      sep = "/", ploidy = 2, ind.names = rownames(M),
                      pop = factor(pop))
}

# -----------------------------------------------------------------------------
# PROBABILITY OF IDENTITY
# -----------------------------------------------------------------------------

#' Per-locus probability of identity for biallelic markers.
#'   PID    = sum(p_i^4) + sum_{i<j} (2 p_i p_j)^2  = p^4 + q^4 + (2pq)^2
#'   PIDsib = 0.25 + 0.5 sum(p_i^2) + 0.5 (sum(p_i^2))^2 - 0.25 sum(p_i^4)
#' (Waits, Luikart & Taberlet 2001)
compute_pid_table <- function(p, q, marker) {
  stopifnot(length(p) == length(q), length(p) == length(marker))
  if (any(abs(p + q - 1) > 1e-6, na.rm = TRUE)) {
    warning("Allele frequencies p + q differ from 1 for some markers.")
  }
  sum_p2 <- p^2 + q^2
  sum_p4 <- p^4 + q^4
  data.frame(marker = marker,
             pid = sum_p4 + (2 * p * q)^2,
             pid_sib = 0.25 + 0.5 * sum_p2 + 0.5 * sum_p2^2 - 0.25 * sum_p4)
}

#' Cumulative PID curves: each statistic is sorted independently from the most
#' to the least informative marker, then multiplied cumulatively.
cumulative_pid <- function(pid_table) {
  ok <- stats::complete.cases(pid_table[, c("pid", "pid_sib")])
  pid_table <- pid_table[ok, ]
  n <- nrow(pid_table)
  rbind(
    data.frame(n_markers = seq_len(n), statistic = "PID",
               cumulative = cumprod(sort(pid_table$pid))),
    data.frame(n_markers = seq_len(n), statistic = "PIDsib",
               cumulative = cumprod(sort(pid_table$pid_sib)))
  )
}

#' Number of markers needed for each cumulative statistic to fall below a threshold.
markers_needed <- function(cum_pid, threshold) {
  stats <- unique(cum_pid$statistic)
  data.frame(
    statistic = stats,
    threshold = threshold,
    n_markers_needed = vapply(stats, function(s) {
      d <- cum_pid[cum_pid$statistic == s, ]
      hit <- which(d$cumulative <= threshold)
      if (length(hit)) d$n_markers[hit[1]] else NA_integer_
    }, integer(1)),
    row.names = NULL
  )
}

plot_cumulative_pid <- function(cum_pid, threshold) {
  ggplot(cum_pid, aes(x = .data$n_markers, y = .data$cumulative,
                      colour = .data$statistic)) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = threshold, linetype = "dashed",
               colour = "darkgreen") +
    scale_y_log10() +
    scale_colour_manual(values = c(PID = "#D55E00", PIDsib = "#0072B2")) +
    labs(x = "Number of markers (most informative first)",
         y = "Cumulative probability of identity (log scale)",
         colour = NULL,
         title = "Cumulative probability of identity") +
    theme_bw()
}

# -----------------------------------------------------------------------------
# RELATEDNESS
# -----------------------------------------------------------------------------

#' VanRaden genomic relationship matrix.
vanraden_grm <- function(M) {
  snpReady::G.matrix(M = M, method = "VanRaden", format = "wide",
                     plot = FALSE)$Ga
}

#' The n individuals with the highest genomic relationship to `focal`
#' (the focal individual itself is excluded).
top_relatives <- function(G, focal, n = 10) {
  if (!focal %in% rownames(G)) {
    stop("Focal individual not in relationship matrix: ", focal, call. = FALSE)
  }
  rel <- G[focal, ]
  rel <- sort(rel[names(rel) != focal], decreasing = TRUE)
  rel <- utils::head(rel, n)
  data.frame(focal = focal, individual = names(rel),
             relationship = unname(rel), rank = seq_along(rel))
}

grm_heatmap <- function(G, path, ...) {
  pheatmap::pheatmap(G, display_numbers = FALSE, filename = path,
                     width = 8, height = 7, ...)
}

save_grm_outputs <- function(G, out_dir, prefix) {
  save_base_plot(file.path(out_dir, paste0(prefix, "_grm_histogram.png")),
                 function() graphics::hist(G[upper.tri(G)], breaks = 40,
                                           main = "Off-diagonal GRM values",
                                           xlab = "Genomic relationship"))
  grm_heatmap(G, file.path(out_dir, paste0(prefix, "_grm_heatmap.png")))
  utils::write.csv(G, file.path(out_dir, paste0(prefix, "_grm.csv")))
}

# -----------------------------------------------------------------------------
# PCA / DAPC
# -----------------------------------------------------------------------------

#' PCA on allele frequencies of a genind object (missing -> mean).
genind_pca <- function(gi, n_axes = 3) {
  X <- adegenet::tab(gi, freq = TRUE, NA.method = "mean")
  ade4::dudi.pca(X, center = TRUE, scale = FALSE, scannf = FALSE,
                 nf = n_axes)
}

save_pca_outputs <- function(pca, gi, out_dir, prefix, n_eig = 15) {
  save_base_plot(file.path(out_dir, paste0(prefix, "_pca.png")), function() {
    ade4::s.class(pca$li, fac = adegenet::pop(gi),
                  col = adegenet::transp(adegenet::funky(adegenet::nPop(gi)), 0.8),
                  axesel = FALSE, cstar = 0, cpoint = 1.5)
    ade4::add.scatter.eig(pca$eig[seq_len(min(n_eig, length(pca$eig)))],
                              nf = 3, xax = 1, yax = 2, ratio = 0.3)
  })
  write_table(data.frame(axis = seq_along(pca$eig), eigenvalue = pca$eig,
                         percent_variance = 100 * pca$eig / sum(pca$eig)),
              out_dir, paste0(prefix, "_pca_variance_explained.csv"))
  write_table(data.frame(sample_id = rownames(pca$li),
                         population = adegenet::pop(gi), pca$li),
              out_dir, paste0(prefix, "_pca_scores.csv"))
}

#' DAPC with the number of retained PCs chosen by cross-validation
#' (adegenet::xvalDapc) instead of interactively.
run_dapc <- function(gi, seed, out_dir, contribution_threshold) {
  set.seed(seed)
  X <- adegenet::tab(gi, freq = TRUE, NA.method = "mean")
  xval <- adegenet::xvalDapc(X, adegenet::pop(gi),
                             n.pca.max = min(adegenet::nInd(gi) - 1, ncol(X)),
                             training.set = 0.9, result = "groupMean",
                             n.rep = 30, xval.plot = FALSE)
  n_pca <- as.integer(xval[["Number of PCs Achieving Lowest MSE"]])
  message("DAPC: retaining ", n_pca, " PCs (lowest cross-validation MSE).")
  writeLines(utils::capture.output(print(xval[-1])),
             file.path(out_dir, "dapc_cross_validation.txt"))

  fit <- adegenet::dapc(gi, pop = adegenet::pop(gi), n.pca = n_pca,
                        n.da = adegenet::nPop(gi) - 1, scale = FALSE,
                        var.contrib = TRUE)
  save_base_plot(file.path(out_dir, "dapc_scatter.png"), function() {
    ade4::scatter(fit, cell = 0, pch = 18:23, cstar = 0, mstree = TRUE,
                      lwd = 2, lty = 2)
  })
  if (ncol(fit$var.contr) >= 2) {
    save_base_plot(file.path(out_dir, "dapc_loadings_axis2.png"), function() {
      adegenet::loadingplot(fit$var.contr, axis = 2,
                            thres = contribution_threshold, lab.jitter = 1)
    })
  }
  write_table(data.frame(sample_id = rownames(fit$posterior),
                         population = adegenet::pop(gi),
                         assigned = fit$assign, fit$posterior),
              out_dir, "dapc_assignment.csv")
  fit
}

# -----------------------------------------------------------------------------
# HWE
# -----------------------------------------------------------------------------

#' Per-marker HWE results with Benjamini-Hochberg adjusted p-values.
#' snpReady::popgen() returns chiSq = 0 and pval = 0 for markers that are
#' monomorphic in the group; those cannot be tested and are set to NA here
#' (otherwise p == 0 would be counted as a significant deviation).
hwe_marker_table <- function(markers, group) {
  p <- markers$pval
  p[markers$chiSq == 0 & p == 0] <- NA_real_
  p_adj <- rep(NA_real_, length(p))
  tested <- is.finite(p)
  p_adj[tested] <- stats::p.adjust(p[tested], method = "BH")
  out <- data.frame(group = group, marker = rownames(markers),
                    chi_sq = markers$chiSq, p_value = p, p_adj_bh = p_adj)
  out[order(out$chi_sq, decreasing = TRUE), ]
}

#' Names of the popgen(..., subgroups = ) groups that carry per-marker HWE
#' results. popgen() also returns an "F.stats" element in `bygroup` (Fis, Fst,
#' Fit per marker), which has no HWE columns and must be skipped.
hwe_group_names <- function(bygroup) {
  has_hwe <- vapply(bygroup, function(g) {
    all(c("chiSq", "pval") %in% names(g$Markers))
  }, logical(1))
  names(bygroup)[has_hwe]
}

#' Summary counts. p == 0 (numerically zero, i.e. very strong deviation) is
#' reported separately but counted as significant.
hwe_summary <- function(marker_table, alpha) {
  p <- marker_table$p_value
  tested <- is.finite(p)
  data.frame(group = marker_table$group[1],
             n_markers = nrow(marker_table),
             n_tested = sum(tested),
             n_p_equal_zero = sum(p[tested] == 0),
             n_p_below_alpha = sum(p[tested] < alpha),
             expected_by_chance = round(alpha * sum(tested), 1),
             n_significant_bh = sum(marker_table$p_adj_bh[tested] < alpha))
}

# -----------------------------------------------------------------------------
# MODULES
# -----------------------------------------------------------------------------

module_structure_pca <- function(cfg) {
  out <- module_dir(cfg, "structure_pca")
  s <- cfg$structure_pca
  if (is.na(s$n_ind) || is.na(s$n_loc)) {
    stop("Set config$structure_pca$n_ind and $n_loc for the STRUCTURE file.",
         call. = FALSE)
  }
  gi <- adegenet::read.structure(data_path(cfg, s$file), n.ind = s$n_ind,
                                 n.loc = s$n_loc,
                                 onerowperind = s$onerowperind,
                                 col.lab = s$col_lab, col.pop = s$col_pop,
                                 row.marknames = s$row_marknames,
                                 NA.char = s$missing_code, ask = FALSE)
  pca <- genind_pca(gi)
  save_pca_outputs(pca, gi, out, "structure", n_eig = 50)
  invisible(list(genind = gi, pca = pca))
}

module_captive <- function(cfg) {
  out <- module_dir(cfg, "captive")
  s <- cfg$captive
  geno <- read_long_genotypes(data_path(cfg, s$genotypes), s$genotype_sep)
  qc <- run_snp_qc(geno, cfg$snp_qc, cfg$seed)
  M <- qc$M

  # Population-genetic summary
  pg <- snpReady::popgen(M)
  write_table(cbind(marker = rownames(pg$whole$Markers), pg$whole$Markers),
              out, "markers_summary.csv")
  print(pg$whole$Population)
  print(pg$whole$Variability)

  # Probability of identity
  markers <- pg$whole$Markers
  pid <- compute_pid_table(markers$p, markers$q, rownames(markers))
  cum <- cumulative_pid(pid)
  needed <- markers_needed(cum, s$pid_threshold)
  print(needed)
  write_table(pid, out, "pid_per_marker.csv")
  write_table(cum, out, "pid_cumulative.csv")
  write_table(needed, out, "pid_markers_needed.csv")
  ggsave(file.path(out, "pid_cumulative.png"),
         plot_cumulative_pid(cum, s$pid_threshold), width = 7, height = 5,
         dpi = 300)

  # Genomic relationships
  G <- vanraden_grm(M)
  save_grm_outputs(G, out, "captive")

  # PCA, with population labels matched by sample ID
  meta <- utils::read.table(data_path(cfg, s$metadata), header = TRUE,
                            sep = s$metadata_sep, stringsAsFactors = FALSE)
  meta <- align_metadata(rownames(M), meta, s$id_col, s$pop_col)
  gi <- dosage_to_genind(M, meta[[s$pop_col]])
  pca <- genind_pca(gi)
  save_pca_outputs(pca, gi, out, "captive")

  invisible(list(M = M, popgen = pg, pid = pid, G = G, pca = pca))
}

module_identification <- function(cfg) {
  out <- module_dir(cfg, "identification")
  s <- cfg$identification
  geno <- read_long_genotypes(data_path(cfg, s$genotypes), s$genotype_sep)
  M <- run_snp_qc(geno, cfg$snp_qc, cfg$seed)$M
  G <- vanraden_grm(M)
  save_grm_outputs(G, out, "identification")

  ranking <- top_relatives(G, s$focal, s$n_top)
  print(ranking)
  write_table(ranking, out, "unknown_top_relatives.csv")
  keep <- c(s$focal, ranking$individual)
  grm_heatmap(G[keep, keep], file.path(out, "unknown_top_relatives_heatmap.png"),
              cluster_rows = FALSE, cluster_cols = FALSE)
  invisible(list(G = G, ranking = ranking))
}

module_parentage <- function(cfg) {
  out <- module_dir(cfg, "parentage")
  s <- cfg$parentage
  geno <- read_long_genotypes(data_path(cfg, s$genotypes), s$genotype_sep)
  qc <- utils::modifyList(cfg$snp_qc, list(maf = s$maf))
  M <- run_snp_qc(geno, qc, cfg$seed)$M
  G <- vanraden_grm(M)
  save_grm_outputs(G, out, "parentage")

  rankings <- do.call(rbind, lapply(s$focal, function(f) {
    top_relatives(G, f, s$n_top)
  }))
  print(rankings[rankings$rank <= 5, ])
  write_table(rankings, out, "offspring_top_relatives.csv")
  for (f in s$focal) {
    keep <- c(f, rankings$individual[rankings$focal == f])
    grm_heatmap(G[keep, keep], file.path(out, paste0(f, "_heatmap.png")))
  }
  invisible(list(G = G, rankings = rankings))
}

module_diversity <- function(cfg) {
  out <- module_dir(cfg, "diversity")
  s <- cfg$diversity
  variability <- lapply(names(s$genotypes), function(pop_name) {
    geno <- read_long_genotypes(data_path(cfg, s$genotypes[[pop_name]]),
                                s$genotype_sep)
    M <- run_snp_qc(geno, utils::modifyList(cfg$snp_qc, s$qc), cfg$seed)$M
    snpReady::popgen(M)$whole$Variability
  })
  names(variability) <- names(s$genotypes)
  print(variability)
  writeLines(utils::capture.output(print(variability)),
             file.path(out, "variability_by_population.txt"))
  invisible(variability)
}

module_hwe <- function(cfg) {
  out <- module_dir(cfg, "hwe")
  s <- cfg$hwe
  geno <- read_long_genotypes(data_path(cfg, s$genotypes), s$genotype_sep)
  M <- run_snp_qc(geno, utils::modifyList(cfg$snp_qc, s$qc), cfg$seed)$M

  meta <- utils::read.table(data_path(cfg, s$metadata), header = TRUE,
                            sep = s$metadata_sep, stringsAsFactors = FALSE)
  meta <- align_metadata(rownames(M), meta, s$id_col, s$pop_col)
  groups <- meta[[s$pop_col]]

  # popgen needs the sub-population labels to produce per-group results
  pg <- snpReady::popgen(M, subgroups = groups)
  tables <- c(list(hwe_marker_table(pg$whole$Markers, "whole")),
              lapply(hwe_group_names(pg$bygroup), function(g) {
                hwe_marker_table(pg$bygroup[[g]]$Markers, g)
              }))
  marker_results <- do.call(rbind, tables)
  summary_table <- do.call(rbind, lapply(tables, hwe_summary, alpha = s$alpha))
  print(summary_table)
  write_table(marker_results, out, "hwe_per_marker.csv")
  write_table(summary_table, out, "hwe_summary.csv")

  # Structure among the sub-populations
  gi <- dosage_to_genind(M, groups)
  pca <- genind_pca(gi)
  save_pca_outputs(pca, gi, out, "hwe_subpopulations")
  save_base_plot(file.path(out, "pca_axis1_loadings.png"), function() {
    adegenet::loadingplot(pca$c1^2, axis = 1)
  })
  dapc_fit <- run_dapc(gi, cfg$seed, out, s$dapc_contribution_threshold)

  invisible(list(popgen = pg, hwe = marker_results, summary = summary_table,
                 pca = pca, dapc = dapc_fit))
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
main <- function(cfg) {
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  modules <- list(structure_pca = module_structure_pca,
                  captive = module_captive,
                  identification = module_identification,
                  parentage = module_parentage, diversity = module_diversity,
                  hwe = module_hwe)
  unknown <- setdiff(cfg$run_modules, names(modules))
  if (length(unknown)) stop("Unknown module(s): ", paste(unknown, collapse = ", "))

  results <- list()
  for (m in cfg$run_modules) {
    message("\n===== Module: ", m, " =====")
    results[[m]] <- modules[[m]](cfg)
  }
  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(cfg$output_dir, "session_info.txt"))
  invisible(results)
}

if (!isTRUE(getOption("cgw.source_only"))) {
  results <- main(config)
}
