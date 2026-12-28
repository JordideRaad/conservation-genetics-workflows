# =============================================================================
# ddrad_pca_kinship_structure.R
# =============================================================================
#
# PURPOSE
#   Population-structure and relatedness analysis of SNPs from a ddRAD
#   (double-digest restriction-site-associated DNA) dataset, e.g. for
#   managing a captive breeding population.
#
# WHAT THE SCRIPT DOES
#   1. Converts a VCF to SNPRelate's GDS format (biallelic SNPs only).
#   2. Selects the samples to analyse explicitly — by sample ID from a
#      metadata file, minus an exclusion list — and reports every sample that
#      is dropped and why. The same sample set is used for every analysis.
#   3. Prunes SNPs in linkage disequilibrium (LD) with a fixed random seed.
#   4. PCA on the LD-pruned SNPs, coloured by group (e.g. breeding pool).
#   5. Kinship with KING-robust (robust to population structure) and with a
#      maximum-likelihood estimator (MLE, assumes a homogeneous population);
#      heatmaps, pairwise tables and a KING relationship-degree classification.
#   6. SNP density along chromosomes (sliding windows) and, optionally, an
#      interactive chromoMap of SNP positions.
#   7. Exports the LD-pruned genotypes in STRUCTURE format.
#   8. (After running STRUCTURE externally) reads the STRUCTURE output files,
#      orders them by K and plots the ancestry proportions with pophelper.
#
# INPUT
#   - VCF file with the SNPs (config$vcf_file), e.g. Stacks `populations`
#     output already filtered for depth and restricted to autosomes.
#   - Optional sample metadata CSV (config$metadata_file) with at least a
#     sample-ID column and a group column. Only samples listed there are
#     analysed. IDs must match the VCF sample names after removing
#     config$sample_name_suffix (e.g. ".calmd").
#   - Optional folder with STRUCTURE output files (config$structure_results_dir).
#
# OUTPUT (in config$output_dir)
#   sample_selection.csv          which samples were used/excluded and why
#   pca_scores.csv, fig_pca.png
#   king_robust_pairs.csv, fig_king_heatmap.png, fig_king_ibs0_vs_kinship.png
#   mle_kinship_pairs.csv, fig_mle_heatmap.png
#   snp_density_windows.csv, fig_snp_density.png, snp_map.html (optional)
#   structure_input.str, structure_population_key.csv
#   structure_plots/ (if STRUCTURE results are available)
#   session_info.txt
#
# USAGE
#   1. Edit the CONFIG block below (it is the only configuration).
#   2. Put the VCF and metadata at the configured paths (default:
#      <repository>/data/example/ddrad/).
#   3. From the repository root:   Rscript R/ddrad_pca_kinship_structure.R
#      or in RStudio, with the working directory set to the repository root
#      (or config$project_dir set): source the file.
#   The script first prints the full path of every input and output.
#   Run STRUCTURE on results/.../structure_input.str with
#   LABEL=1, POPDATA=1 (if a group column is given), ONEROWPERIND=0,
#   MARKERNAMES=1, MISSING=-9, PLOIDY=2, then set
#   config$structure_results_dir and run the script again (set
#   config$run_steps to c("structure_plot") to only redo the plots).
#
# NOTES
#   - KING-robust degree thresholds (Manichaikul et al. 2010, Bioinformatics
#     26: 2867-2873): >0.354 duplicate/MZ twin, 0.177-0.354 first degree,
#     0.0884-0.177 second, 0.0442-0.0884 third degree. In small, inbred
#     captive populations kinship values are shifted upwards; treat the
#     classes as indicative.
#   - The input VCF is assumed to be restricted to autosomes already, so
#     SNPRelate's own autosome filter is off by default
#     (config$autosome_only = FALSE). SNPRelate recognises autosomes only from
#     numeric chromosome codes 1-22 by default; with codes such as
#     "CM000001.1" its filter could silently remove all or most SNPs. Check the
#     number of SNPs reported in the console.
#
# REQUIREMENTS
#   R >= 4.1; Bioconductor: SNPRelate, gdsfmt; CRAN: ggplot2, pheatmap;
#   optional: pophelper (GitHub: royfrancis/pophelper), chromoMap, htmlwidgets.
# =============================================================================

suppressPackageStartupMessages({
  library(gdsfmt)
  library(SNPRelate)
  library(ggplot2)
  library(pheatmap)
})

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
# This block IS the configuration: there is no separate config file. Edit the
# values below before running.
#
# Where files are read from and written to:
#   Paths that do not start with a drive letter or "/" are relative to
#   `project_dir`. With the default "." that is R's current working directory:
#     - Rscript:  the folder you run the command from (use the repository root);
#     - RStudio:  shown at the top of the Console; change it with
#                 Session > Set Working Directory, or set `project_dir` below
#                 to the full path of the repository folder.
#   Use forward slashes on Windows ("C:/Users/you/...").
#   At start-up the script prints the full path of every input and output.
config <- list(
  project_dir         = ".",
  vcf_file            = "data/example/ddrad/populations.snps.vcf",
  gds_file            = "results/ddrad/genotypes.gds",   # created from vcf_file
  overwrite_gds       = FALSE,      # TRUE forces re-conversion of the VCF
  ignore_chr_prefix   = "CM",       # passed to snpgdsVCF2GDS()
  metadata_file       = "data/example/ddrad/sample_metadata.csv",  # NULL = all VCF samples
  metadata_sep        = ";",
  metadata_id_col     = "sample_id",
  metadata_group_col  = "Pool",
  sample_name_suffix  = ".calmd",   # removed from VCF sample names (fixed text)
  exclude_samples     = character(0),  # e.g. c("IND045"); applied to every analysis
  seed                = 42,         # LD pruning starts at random positions
  autosome_only       = FALSE,
  ld_prune = list(maf = 0.05, missing_rate = 0.03, ld_threshold = 0.2,
                  slide_max_bp = 500000),
  num_threads         = 2,
  run_mle             = TRUE,       # MLE kinship can be slow for many samples
  window = list(size_bp = 500000, shift_bp = 100000),
  make_chromomap      = FALSE,
  structure_results_dir = NULL,     # folder with STRUCTURE "*_f" output files
  structure_file_pattern = "_f$",
  structure_k_to_plot = c(2, 3, 4),
  run_steps = c("pca", "kinship", "snp_density", "structure_export",
                "structure_plot"),
  output_dir          = "results/ddrad"
)

# -----------------------------------------------------------------------------
# FUNCTIONS
# -----------------------------------------------------------------------------

#' Make a path absolute: relative paths are taken from `root`; absolute paths
#' (starting with "/", "~", "\\\\" or a drive letter such as "C:") are kept.
resolve_path <- function(path, root) {
  if (is.null(path)) return(NULL)
  if (grepl("^(/|~|\\\\\\\\|[A-Za-z]:)", path)) return(path.expand(path))
  file.path(normalizePath(root, winslash = "/", mustWork = TRUE), path)
}

#' Resolve every file and folder setting in the config against project_dir.
resolve_config_paths <- function(cfg) {
  if (!dir.exists(cfg$project_dir)) {
    stop("project_dir does not exist: ", cfg$project_dir, call. = FALSE)
  }
  for (key in c("vcf_file", "gds_file", "metadata_file",
                "structure_results_dir", "output_dir")) {
    if (!is.null(cfg[[key]])) cfg[[key]] <- resolve_path(cfg[[key]],
                                                         cfg$project_dir)
  }
  cfg
}

#' Print where the script reads and writes, and whether each input exists.
report_paths <- function(cfg) {
  status <- function(p) if (is.null(p)) "(not used)" else
    if (file.exists(p)) "found" else "NOT FOUND"
  message("Working directory: ", getwd())
  message("Project directory: ", normalizePath(cfg$project_dir, winslash = "/"))
  rows <- list(
    c("VCF (input)", cfg$vcf_file, status(cfg$vcf_file)),
    c("GDS (created from VCF)", cfg$gds_file,
      if (file.exists(cfg$gds_file)) "exists" else "will be created"),
    c("Metadata (input)", if (is.null(cfg$metadata_file)) "-" else
      cfg$metadata_file, status(cfg$metadata_file)),
    c("STRUCTURE results (input)", if (is.null(cfg$structure_results_dir)) "-"
      else cfg$structure_results_dir, status(cfg$structure_results_dir)),
    c("Output folder", cfg$output_dir, "")
  )
  for (r in rows) message(sprintf("  %-27s %-11s %s", r[1], r[3], r[2]))
}

#' Stop with a clear message when a required input is missing.
check_inputs <- function(cfg, needs_genotypes) {
  if (needs_genotypes && !file.exists(cfg$gds_file) &&
      !file.exists(cfg$vcf_file)) {
    stop("VCF file not found:\n  ", cfg$vcf_file,
         "\nPut the VCF there, or change config$vcf_file / config$project_dir.",
         call. = FALSE)
  }
  if (needs_genotypes && !is.null(cfg$metadata_file) &&
      !file.exists(cfg$metadata_file)) {
    stop("Metadata file not found:\n  ", cfg$metadata_file,
         "\nCreate it, or set config$metadata_file <- NULL to analyse all ",
         "VCF samples.", call. = FALSE)
  }
}

#' TRUE when the GDS file must be (re)built: it does not exist, a rebuild is
#' forced, or it was built from a different or older VCF. The VCF it was built
#' from is recorded in "<gds_file>.source.txt".
gds_needs_rebuild <- function(cfg) {
  source_record <- paste0(cfg$gds_file, ".source.txt")
  if (!file.exists(cfg$gds_file) || isTRUE(cfg$overwrite_gds)) return(TRUE)
  if (!file.exists(cfg$vcf_file)) return(FALSE)   # keep the existing GDS
  if (!file.exists(source_record) ||
      !identical(readLines(source_record, warn = FALSE),
                 normalizePath(cfg$vcf_file, winslash = "/"))) {
    message("GDS file was built from another VCF; rebuilding.")
    return(TRUE)
  }
  if (file.mtime(cfg$vcf_file) > file.mtime(cfg$gds_file)) {
    message("VCF is newer than the GDS file; rebuilding.")
    return(TRUE)
  }
  FALSE
}

clean_sample_names <- function(x, suffix) {
  if (is.null(suffix) || !nzchar(suffix)) return(x)
  sub(paste0("\\Q", suffix, "\\E$"), "", x, perl = TRUE)
}

#' Decide which VCF samples to analyse. Returns a data frame with one row per
#' VCF sample and a logical `analysed` column, plus the reason for exclusion.
select_samples <- function(vcf_ids, clean_ids, metadata, id_col, exclude) {
  in_metadata <- if (is.null(metadata)) rep(TRUE, length(clean_ids)) else
    clean_ids %in% metadata[[id_col]]
  excluded <- clean_ids %in% exclude
  reason <- ifelse(!in_metadata, "not in metadata",
                   ifelse(excluded, "in exclusion list", ""))
  sel <- data.frame(vcf_sample_id = vcf_ids, sample_id = clean_ids,
                    analysed = in_metadata & !excluded,
                    exclusion_reason = reason)
  if (!is.null(metadata)) {
    missing_in_vcf <- setdiff(metadata[[id_col]], clean_ids)
    if (length(missing_in_vcf) > 0) {
      warning("In metadata but not in VCF: ",
              paste(missing_in_vcf, collapse = ", "))
    }
  }
  unknown_excl <- setdiff(exclude, clean_ids)
  if (length(unknown_excl) > 0) {
    warning("Exclusion list contains IDs not in the VCF: ",
            paste(unknown_excl, collapse = ", "))
  }
  if (!any(sel$analysed)) stop("No samples selected for analysis.", call. = FALSE)
  sel
}

#' KING-robust relationship degree (Manichaikul et al. 2010).
classify_king_degree <- function(kinship) {
  cut(kinship, breaks = c(-Inf, 0.0442, 0.0884, 0.177, 0.354, Inf),
      labels = c("unrelated", "third degree", "second degree",
                 "first degree", "duplicate / MZ twin"), right = FALSE)
}

#' Count SNPs in overlapping windows [start, start + size - 1] along one
#' chromosome; `pos` are SNP positions (bp).
count_snps_in_windows <- function(pos, size_bp, shift_bp) {
  pos <- sort(pos)
  starts <- seq(1, max(pos), by = shift_bp)
  ends <- starts + size_bp - 1
  data.frame(window_start = starts, window_end = ends,
             n_snps = findInterval(ends, pos) - findInterval(starts - 1, pos))
}

#' Write genotypes (samples x SNPs, 0/1/2 copies of the first allele, NA =
#' missing) in two-rows-per-individual STRUCTURE format with a marker-name
#' header row and an optional integer POPDATA column.
write_structure_file <- function(geno, sample_ids, marker_names, path,
                                 popdata = NULL) {
  stopifnot(nrow(geno) == length(sample_ids), ncol(geno) == length(marker_names))
  if (any(!is.na(geno) & !geno %in% 0:2)) {
    stop("Genotype matrix must contain only 0, 1, 2 or NA.", call. = FALSE)
  }
  allele1 <- ifelse(is.na(geno), -9L, ifelse(geno >= 1, 1L, 2L))
  allele2 <- ifelse(is.na(geno), -9L, ifelse(geno == 2, 1L, 2L))
  n <- nrow(geno)
  alleles <- matrix(NA_integer_, nrow = 2 * n, ncol = ncol(geno))
  alleles[seq(1, 2 * n, by = 2), ] <- allele1
  alleles[seq(2, 2 * n, by = 2), ] <- allele2

  body <- data.frame(label = rep(sample_ids, each = 2))
  if (!is.null(popdata)) body$pop <- rep(as.integer(popdata), each = 2)
  body <- cbind(body, as.data.frame(alleles))

  con <- file(path, open = "w")
  on.exit(close(con))
  writeLines(paste(marker_names, collapse = " "), con)
  utils::write.table(body, con, sep = " ", quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
  invisible(path)
}

pairs_table <- function(ibd_obj, display_ids) {
  pairs <- snpgdsIBDSelection(ibd_obj)
  id_map <- stats::setNames(display_ids, ibd_obj$sample.id)
  pairs$ID1 <- unname(id_map[pairs$ID1])
  pairs$ID2 <- unname(id_map[pairs$ID2])
  pairs
}

kinship_heatmap <- function(kin, ids, path) {
  dimnames(kin) <- list(ids, ids)
  pheatmap::pheatmap(kin, display_numbers = FALSE, filename = path,
                     width = 10, height = 9, fontsize = 6)
}

# -----------------------------------------------------------------------------
# STEPS
# -----------------------------------------------------------------------------

step_pca <- function(gds, ids, snp_ids, display_ids, groups, cfg) {
  pca <- snpgdsPCA(gds, sample.id = ids, snp.id = snp_ids,
                   autosome.only = cfg$autosome_only,
                   num.thread = cfg$num_threads)
  var_pct <- 100 * pca$varprop
  scores <- data.frame(sample_id = display_ids[match(pca$sample.id, ids)],
                       group = groups[match(pca$sample.id, ids)],
                       PC1 = pca$eigenvect[, 1], PC2 = pca$eigenvect[, 2],
                       PC3 = pca$eigenvect[, 3])
  utils::write.csv(scores, file.path(cfg$output_dir, "pca_scores.csv"),
                   row.names = FALSE)
  p <- ggplot(scores, aes(x = .data$PC1, y = .data$PC2,
                          colour = .data$group, label = .data$sample_id)) +
    geom_point(size = 2) +
    geom_text(vjust = -0.8, size = 2.5, show.legend = FALSE) +
    labs(x = sprintf("PC1 (%.1f%%)", var_pct[1]),
         y = sprintf("PC2 (%.1f%%)", var_pct[2]),
         colour = cfg$metadata_group_col,
         title = sprintf("PCA of %d LD-pruned SNPs", length(pca$snp.id))) +
    theme_bw()
  ggsave(file.path(cfg$output_dir, "fig_pca.png"), p, width = 9, height = 7,
         dpi = 300)
  pca
}

step_kinship <- function(gds, ids, snp_ids, display_ids, cfg) {
  king <- snpgdsIBDKING(gds, sample.id = ids, snp.id = snp_ids,
                        type = "KING-robust",
                        autosome.only = cfg$autosome_only,
                        num.thread = cfg$num_threads)
  king_ids <- display_ids[match(king$sample.id, ids)]
  king_pairs <- pairs_table(king, king_ids)
  king_pairs$degree <- classify_king_degree(king_pairs$kinship)
  king_pairs <- king_pairs[order(king_pairs$kinship, decreasing = TRUE), ]
  utils::write.csv(king_pairs, file.path(cfg$output_dir,
                                         "king_robust_pairs.csv"),
                   row.names = FALSE)
  print(table(king_pairs$degree))
  kinship_heatmap(king$kinship, king_ids,
                  file.path(cfg$output_dir, "fig_king_heatmap.png"))
  p <- ggplot(king_pairs, aes(x = .data$IBS0, y = .data$kinship)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = c(0.0442, 0.0884, 0.177, 0.354),
               linetype = "dotted", colour = "grey40") +
    labs(x = "Proportion of SNPs with zero IBS",
         y = "Estimated kinship coefficient (KING-robust)") +
    theme_bw()
  ggsave(file.path(cfg$output_dir, "fig_king_ibs0_vs_kinship.png"), p,
         width = 7, height = 5, dpi = 300)

  mle <- NULL
  if (isTRUE(cfg$run_mle)) {
    mle <- snpgdsIBDMLE(gds, sample.id = ids, snp.id = snp_ids,
                        kinship = TRUE, method = "EM",
                        autosome.only = cfg$autosome_only,
                        num.thread = cfg$num_threads)
    mle_ids <- display_ids[match(mle$sample.id, ids)]
    utils::write.csv(pairs_table(mle, mle_ids),
                     file.path(cfg$output_dir, "mle_kinship_pairs.csv"),
                     row.names = FALSE)
    kinship_heatmap(mle$kinship, mle_ids,
                    file.path(cfg$output_dir, "fig_mle_heatmap.png"))
  }
  invisible(list(king = king, mle = mle))
}

step_snp_density <- function(gds, cfg) {
  snps <- data.frame(
    chromosome = read.gdsn(index.gdsn(gds, "snp.chromosome")),
    position   = read.gdsn(index.gdsn(gds, "snp.position"))
  )
  # Remove an accession version suffix such as ".1" for display only
  snps$chromosome <- sub("\\.[0-9]+$", "", as.character(snps$chromosome))

  pos_by_chr <- split(snps$position, snps$chromosome)
  windows <- do.call(rbind, Map(function(chr, pos) {
    cbind(chromosome = chr,
          count_snps_in_windows(pos, cfg$window$size_bp, cfg$window$shift_bp))
  }, names(pos_by_chr), pos_by_chr))
  rownames(windows) <- NULL
  utils::write.csv(windows[, c("chromosome", "window_start", "window_end",
                               "n_snps")],
                   file.path(cfg$output_dir, "snp_density_windows.csv"),
                   row.names = FALSE)
  p <- ggplot(windows, aes(x = .data$window_start / 1e6, y = .data$n_snps)) +
    geom_line() +
    facet_wrap(~ chromosome, scales = "free_x") +
    labs(x = "Window start (Mb)", y = "SNPs per window",
         title = sprintf("SNP density (%g kb windows, %g kb steps)",
                         cfg$window$size_bp / 1e3, cfg$window$shift_bp / 1e3)) +
    theme_bw()
  ggsave(file.path(cfg$output_dir, "fig_snp_density.png"), p, width = 12,
         height = 9, dpi = 300)

  if (isTRUE(cfg$make_chromomap)) {
    if (!requireNamespace("chromoMap", quietly = TRUE) ||
        !requireNamespace("htmlwidgets", quietly = TRUE)) {
      warning("chromoMap/htmlwidgets not installed; skipping SNP map.")
    } else {
      # Chromosome length is approximated by the last SNP position.
      chr_df <- stats::aggregate(position ~ chromosome, data = snps, FUN = max)
      chr_df <- data.frame(chromosome = chr_df$chromosome, start = 1,
                           end = chr_df$position + 10)
      ann_df <- data.frame(snp = paste0("snp", seq_len(nrow(snps))),
                           chromosome = snps$chromosome,
                           start = snps$position, end = snps$position)
      widget <- chromoMap::chromoMap(list(chr_df), list(ann_df),
                                     segment_annotation = TRUE)
      htmlwidgets::saveWidget(widget, file.path(normalizePath(cfg$output_dir),
                                                "snp_map.html"))
    }
  }
  invisible(windows)
}

step_structure_export <- function(gds, ids, snp_ids, display_ids, groups, cfg) {
  g <- snpgdsGetGeno(gds, sample.id = ids, snp.id = snp_ids,
                     snpfirstdim = FALSE, with.id = TRUE)
  g$genotype[!is.na(g$genotype) & g$genotype == 3L] <- NA  # 3 = missing in GDS coding
  chrom <- read.gdsn(index.gdsn(gds, "snp.chromosome"))
  pos   <- read.gdsn(index.gdsn(gds, "snp.position"))
  all_snp_ids <- read.gdsn(index.gdsn(gds, "snp.id"))
  k <- match(g$snp.id, all_snp_ids)
  marker_names <- paste(chrom[k], pos[k], sep = "_")

  sample_order <- match(g$sample.id, ids)
  popdata <- NULL
  if (!all(is.na(groups))) {
    group_factor <- factor(groups[sample_order])
    popdata <- as.integer(group_factor)
    utils::write.csv(data.frame(popdata = seq_along(levels(group_factor)),
                                group = levels(group_factor)),
                     file.path(cfg$output_dir, "structure_population_key.csv"),
                     row.names = FALSE)
  }
  path <- file.path(cfg$output_dir, "structure_input.str")
  write_structure_file(g$genotype, display_ids[sample_order], marker_names,
                       path, popdata)
  message("STRUCTURE input: ", length(g$sample.id), " individuals, ",
          length(g$snp.id), " loci -> ", path)
  invisible(path)
}

step_structure_plot <- function(cfg) {
  if (is.null(cfg$structure_results_dir)) {
    message("No STRUCTURE results folder configured; skipping plots.")
    return(invisible(NULL))
  }
  if (!requireNamespace("pophelper", quietly = TRUE)) {
    warning("pophelper not installed; skipping STRUCTURE plots.")
    return(invisible(NULL))
  }
  files <- list.files(cfg$structure_results_dir,
                      pattern = cfg$structure_file_pattern, full.names = TRUE)
  if (length(files) == 0) stop("No STRUCTURE output files found.", call. = FALSE)

  qlist <- pophelper::readQ(files, filetype = "structure")
  k <- vapply(qlist, ncol, integer(1))
  qlist <- qlist[order(k)]   # order by K instead of by file name
  k <- sort(k)
  out_dir <- file.path(cfg$output_dir, "structure_plots")
  dir.create(out_dir, showWarnings = FALSE)

  utils::write.csv(pophelper::tabulateQ(qlist),
                   file.path(out_dir, "structure_runs.csv"), row.names = FALSE)
  # Evanno deltaK needs >= 3 consecutive K values with replicate runs.
  tryCatch(
    pophelper::evannoMethodStructure(
      pophelper::summariseQ(pophelper::tabulateQ(qlist)),
      exportplot = TRUE, exportpath = out_dir),
    error = function(e) message("Evanno method skipped: ", conditionMessage(e))
  )
  selected <- qlist[k %in% cfg$structure_k_to_plot]
  if (length(selected) == 0) {
    warning("None of the requested K values found: ",
            paste(cfg$structure_k_to_plot, collapse = ", "))
    return(invisible(qlist))
  }
  pophelper::plotQ(selected, imgoutput = "join", exportpath = out_dir)
  invisible(qlist)
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
main <- function(cfg) {
  cfg <- resolve_config_paths(cfg)
  report_paths(cfg)
  needs_genotypes <- any(c("pca", "kinship", "snp_density",
                           "structure_export") %in% cfg$run_steps)
  check_inputs(cfg, needs_genotypes)
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(cfg$seed)

  if (needs_genotypes) {
    if (gds_needs_rebuild(cfg)) {
      dir.create(dirname(cfg$gds_file), recursive = TRUE, showWarnings = FALSE)
      snpgdsVCF2GDS(cfg$vcf_file, cfg$gds_file, method = "biallelic.only",
                    ignore.chr.prefix = cfg$ignore_chr_prefix)
      writeLines(normalizePath(cfg$vcf_file, winslash = "/"),
                 paste0(cfg$gds_file, ".source.txt"))
    }
    gds <- snpgdsOpen(cfg$gds_file)          # read-only
    on.exit(snpgdsClose(gds), add = TRUE)
    snpgdsSummary(gds)

    # Sample selection --------------------------------------------------------
    vcf_ids <- read.gdsn(index.gdsn(gds, "sample.id"))
    clean_ids <- clean_sample_names(vcf_ids, cfg$sample_name_suffix)
    metadata <- NULL
    if (!is.null(cfg$metadata_file)) {
      metadata <- utils::read.csv(cfg$metadata_file, sep = cfg$metadata_sep,
                                  stringsAsFactors = FALSE)
      if (anyDuplicated(metadata[[cfg$metadata_id_col]])) {
        stop("Duplicated sample IDs in metadata.", call. = FALSE)
      }
    }
    selection <- select_samples(vcf_ids, clean_ids, metadata,
                                cfg$metadata_id_col, cfg$exclude_samples)
    utils::write.csv(selection, file.path(cfg$output_dir,
                                          "sample_selection.csv"),
                     row.names = FALSE)
    message(sum(selection$analysed), " of ", nrow(selection),
            " VCF samples selected for analysis.")

    ids <- selection$vcf_sample_id[selection$analysed]
    display_ids <- selection$sample_id[selection$analysed]
    groups <- if (is.null(metadata)) rep(NA_character_, length(ids)) else
      as.character(metadata[[cfg$metadata_group_col]][
        match(display_ids, metadata[[cfg$metadata_id_col]])])

    # LD pruning (random start positions -> seed set above) -------------------
    pruned <- snpgdsLDpruning(gds, sample.id = ids,
                              autosome.only = cfg$autosome_only,
                              maf = cfg$ld_prune$maf,
                              missing.rate = cfg$ld_prune$missing_rate,
                              ld.threshold = cfg$ld_prune$ld_threshold,
                              slide.max.bp = cfg$ld_prune$slide_max_bp,
                              num.thread = cfg$num_threads)
    snp_ids <- unlist(unname(pruned))
    message(length(snp_ids), " SNPs retained after LD pruning.")
    if (length(snp_ids) == 0) stop("No SNPs left after LD pruning.")
  }

  results <- list()
  if ("pca" %in% cfg$run_steps) {
    results$pca <- step_pca(gds, ids, snp_ids, display_ids, groups, cfg)
  }
  if ("kinship" %in% cfg$run_steps) {
    results$kinship <- step_kinship(gds, ids, snp_ids, display_ids, cfg)
  }
  if ("snp_density" %in% cfg$run_steps) {
    results$snp_density <- step_snp_density(gds, cfg)
  }
  if ("structure_export" %in% cfg$run_steps) {
    step_structure_export(gds, ids, snp_ids, display_ids, groups, cfg)
  }
  if ("structure_plot" %in% cfg$run_steps) {
    results$structure <- step_structure_plot(cfg)
  }

  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(cfg$output_dir, "session_info.txt"))
  invisible(results)
}

if (!isTRUE(getOption("cgw.source_only"))) {
  results <- main(config)
}
