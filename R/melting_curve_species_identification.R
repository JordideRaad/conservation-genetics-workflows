# =============================================================================
# melting_curve_species_identification.R
# =============================================================================
#
# PURPOSE
#   Species identification from DNA melting curves: compare high-resolution
#   melting (HRM / qPCR melt) curves of unknown samples with reference species,
#   and compare them with melting curves predicted in silico from haplotype
#   sequences.
#
# WHAT THE SCRIPT DOES
#   In vitro (qPCR melt-curve exports)
#     1. Reads the instrument exports (-dF/dT per temperature; one column per
#        sample x primer set), assigns each curve to a source group (reference
#        species, other species, unknown samples) and parses the sample ID and
#        primer set from the column name. Unparseable columns and unknown
#        primer sets are reported, not silently dropped.
#     2. Splits samples into a "main" set and a "flagged" set (samples listed in
#        config$flagged_sample_patterns, e.g. failed or atypical runs), so both
#        sets are analysed and plotted separately and transparently.
#     3. Plots, per primer set, (a) all curves coloured by source and (b) the
#        unknown samples against the mean curve of each reference species.
#     4. Estimates the melting temperature (Tm = temperature at the highest
#        -dF/dT, optionally within a primer-specific window) for every curve
#        and summarises Tm per source x primer set.
#   In silico
#     5. Predicts melt, derivative and positional helicity profiles for
#        haplotype sequences with DECIPHER::MeltDNA.
#     6. Prepares FASTA files for the uMELT web tool (headers replaced by ",")
#        and, after running uMELT, reads its output, plots the predicted
#        derivative curves and reports the predicted Tm per haplotype.
#
# INPUT (paths in CONFIG)
#   - Tab-separated melt-curve exports with a "Temperature" column followed by
#     one column per curve, named <sample>_<primerset> (e.g. SpeciesA_001_P4),
#     decimal comma by default.
#   - FASTA file(s) with haplotype sequences.
#   - uMELT output CSV (optional).
#
# OUTPUT (in config$output_dir)
#   melt_curves_long.csv          all curves in long format, with flags
#   column_parsing_report.csv     how each export column was interpreted
#   tm_by_curve.csv               Tm per curve (+ flag if the peak is at the window edge)
#   tm_summary.csv                mean, SD and n of Tm per source x primer set
#   fig_<set>_curves.png, fig_<set>_unknown_vs_reference.png
#   insilico_*.png, umelt_*.csv/png, umelt_input/ (prepared FASTA files)
#   session_info.txt
#
# USAGE
#   From the repository root:  Rscript R/melting_curve_species_identification.R
#   Set config$run_steps to run only part of the workflow.
#
# NOTES
#   - Curves are smoothed with LOESS for display only; Tm is estimated from the
#     raw -dF/dT values, so its resolution equals the instrument's temperature
#     step.
#   - Mean reference curves assume all samples of a reference group were
#     measured on the same temperature grid; the script warns if they were not.
#
# REQUIREMENTS
#   R >= 4.1; CRAN: dplyr, tidyr, ggplot2, patchwork, scales, readr;
#   Bioconductor (in silico part only): DECIPHER, Biostrings.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
config <- list(
  run_steps = c("in_vitro", "in_silico_meltdna", "umelt_prepare",
                "umelt_results"),
  output_dir = "results/melting_curves",

  # --- In vitro --------------------------------------------------------------
  invitro_dir = "data/example/melting_curves/in_vitro",
  decimal_mark = ",",
  # Files whose curves all belong to one source group: c(source = "file")
  group_files = c(species_A = "melting_curves_species_A.txt",
                  species_B = "melting_curves_species_B.txt",
                  unknown   = "melting_curves_unknown.txt"),
  # File with several other species; the source is taken from the sample part
  # of each column name. NULL to skip.
  other_species_file = "melting_curves_other_species.txt",
  reference_sources = c("species_A", "species_B"),
  unknown_source = "unknown",
  sources_to_plot = c("species_A", "species_B", "unknown"),
  primer_sets = c("P1", "P2", "P3", "P4"),
  # Regular expressions matched against column names. Matching samples form the
  # "flagged" set (e.g. failed or atypical runs), e.g.
  #   c("^RefA_008_", "^Unknown_\\.001\\._")
  # Prefer anchored, exact sample IDs: a bare "015" matches every sample whose
  # name contains 015. Note that read.table() turns "Unknown_(001)" into the
  # column name "Unknown_.001.". The script prints what each pattern matched.
  # Default: the failed run in the example data (flat curve).
  flagged_sample_patterns = c("^Unknown_008_"),
  plot_temperature_range = c(78, 88),
  # LOESS span for displaying curves (display only; Tm uses the raw values).
  # Large spans (R's default 0.75) flatten and widen sharp melt peaks.
  loess_span = 0.2,
  # Optional Tm search windows per primer set (degrees C); others: full range.
  tm_windows = list(P2 = c(-Inf, 82)),
  source_colours = c(species_A = "#0072B2", species_B = "#D55E00",
                     unknown = "#009E73"),

  # --- In silico (DECIPHER::MeltDNA) ----------------------------------------
  insilico_fasta = "data/example/melting_curves/in_silico/haplotypes_fragment_P1.fasta",
  insilico_title = "Fragment P1 haplotypes",
  insilico_subseq = c(1, 151),       # region used for the derivative curve
  insilico_ions = 0.2,               # molar Na+ equivalent
  insilico_position_temps = c(85, 85.1),

  # --- uMELT ------------------------------------------------------------------
  umelt_fasta_dir = "data/example/melting_curves/in_silico",
  umelt_output_file = "data/example/melting_curves/umelt/umelt_output_fragment_P1.csv",
  umelt_title = "Fragment P1 haplotypes (uMELT prediction)",
  umelt_temperature_range = c(70, 95)
)

# -----------------------------------------------------------------------------
# IN VITRO FUNCTIONS
# -----------------------------------------------------------------------------

#' Read one melt-curve export (Temperature + one column per curve).
read_melt_export <- function(path, decimal_mark) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  df <- utils::read.table(path, sep = "\t", header = TRUE, dec = decimal_mark)
  if (!"Temperature" %in% names(df)) {
    stop(path, ": no 'Temperature' column.", call. = FALSE)
  }
  non_numeric <- names(df)[!vapply(df, is.numeric, logical(1))]
  if (length(non_numeric) > 0) {
    stop(path, ": non-numeric column(s) ", paste(non_numeric, collapse = ", "),
         " — check the decimal mark (config$decimal_mark).", call. = FALSE)
  }
  df
}

#' Split a column name "<sample>_<primerset>" (optionally with R's ".1"
#' suffix for duplicated names) into sample ID and primer set.
parse_curve_column <- function(column) {
  pattern <- "^(.*)_([A-Za-z][A-Za-z0-9]*)(\\.[0-9]+)?$"
  ok <- grepl(pattern, column)
  data.frame(column = column,
             sample_id = ifelse(ok, sub(pattern, "\\1", column), NA_character_),
             primer_set = ifelse(ok, toupper(sub(pattern, "\\2", column)),
                                 NA_character_))
}

#' Long format with source, sample and primer set. If `source` is NULL the
#' sample part of the column name is used as source (multi-species file).
melt_to_long <- function(df, source, dataset) {
  long <- tidyr::pivot_longer(df, -dplyr::all_of("Temperature"),
                              names_to = "column", values_to = "value")
  long <- dplyr::left_join(long, parse_curve_column(unique(long$column)),
                           by = "column")
  long$source <- if (is.null(source)) long$sample_id else source
  long$dataset <- dataset
  dplyr::rename(long, temperature = "Temperature")
}

load_in_vitro_curves <- function(cfg) {
  parts <- lapply(names(cfg$group_files), function(src) {
    melt_to_long(read_melt_export(file.path(cfg$invitro_dir,
                                            cfg$group_files[[src]]),
                                  cfg$decimal_mark),
                 source = src, dataset = cfg$group_files[[src]])
  })
  if (!is.null(cfg$other_species_file)) {
    parts <- c(parts, list(melt_to_long(
      read_melt_export(file.path(cfg$invitro_dir, cfg$other_species_file),
                       cfg$decimal_mark),
      source = NULL, dataset = cfg$other_species_file)))
  }
  dplyr::bind_rows(parts)
}

#' Report columns that could not be parsed or have an unexpected primer set.
check_columns <- function(curves, primer_sets) {
  report <- dplyr::distinct(curves, .data$dataset, .data$column,
                            .data$sample_id, .data$primer_set, .data$source)
  report$status <- dplyr::case_when(
    is.na(report$primer_set) ~ "unparsed column name",
    !report$primer_set %in% primer_sets ~ "unknown primer set",
    TRUE ~ "ok")
  bad <- report[report$status != "ok", ]
  if (nrow(bad) > 0) {
    warning(nrow(bad), " column(s) excluded (see column_parsing_report.csv): ",
            paste(utils::head(bad$column, 10), collapse = ", "))
  }
  report
}

#' TRUE for columns matching any flag pattern; prints what each pattern matched.
flag_columns <- function(columns, patterns) {
  if (length(patterns) == 0) return(rep(FALSE, length(columns)))
  for (p in patterns) {
    hits <- unique(columns[grepl(p, columns)])
    message("Flag pattern '", p, "' matched ", length(hits), " column(s): ",
            paste(hits, collapse = ", "))
  }
  grepl(paste(patterns, collapse = "|"), columns)
}

colour_scale_for <- function(sources, base_colours) {
  extra <- setdiff(sort(unique(sources)), names(base_colours))
  cols <- c(base_colours,
            stats::setNames(scales::hue_pal()(max(length(extra), 1))[
              seq_along(extra)], extra))
  scale_colour_manual(values = cols, name = "Source")
}

melt_plot_base <- function() {
  list(labs(x = "Temperature (°C)", y = "-dF/dT"), theme_minimal(),
       theme(panel.background = element_rect(fill = "white", colour = NA)))
}

#' All curves of one primer set, LOESS-smoothed for display.
plot_all_curves <- function(d, colour_scale, primer, span = 0.2) {
  ggplot(d, aes(x = .data$temperature, y = .data$value,
                group = .data$column, colour = .data$source)) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                span = span, linewidth = 0.6) +
    colour_scale + melt_plot_base() + ggtitle(paste("Primer set", primer))
}

#' Unknown samples (smoothed) against the mean curve of each reference group.
plot_unknown_vs_reference <- function(d, colour_scale, primer, references,
                                      unknown_source, span = 0.2) {
  ref_mean <- d |>
    dplyr::filter(.data$source %in% references) |>
    dplyr::group_by(.data$source, .data$temperature) |>
    dplyr::summarise(value = mean(.data$value, na.rm = TRUE),
                     n_curves = dplyr::n(), .groups = "drop")
  ggplot() +
    geom_smooth(data = dplyr::filter(d, .data$source == unknown_source),
                aes(x = .data$temperature, y = .data$value,
                    group = .data$column, colour = .data$source),
                method = "loess", formula = y ~ x, se = FALSE,
                span = span, linewidth = 0.6) +
    geom_line(data = ref_mean, aes(x = .data$temperature, y = .data$value,
                                   colour = .data$source), linewidth = 1.5) +
    colour_scale + melt_plot_base() + ggtitle(paste("Primer set", primer))
}

#' Warn when curves of a reference group do not share one temperature grid.
check_temperature_grid <- function(curves, references) {
  grid <- curves |>
    dplyr::filter(.data$source %in% references) |>
    dplyr::group_by(.data$source, .data$primer_set) |>
    dplyr::summarise(n_temps_union = dplyr::n_distinct(.data$temperature),
                     n_temps_per_curve = max(table(.data$column)),
                     .groups = "drop")
  bad <- grid[grid$n_temps_union > grid$n_temps_per_curve, ]
  if (nrow(bad) > 0) {
    warning("Reference curves are on different temperature grids for: ",
            paste(bad$source, bad$primer_set, collapse = "; "),
            ". Mean curves will be jagged; consider interpolation.")
  }
  invisible(grid)
}

#' Tm per curve = temperature of the maximum -dF/dT within the primer-specific
#' window. `at_window_edge` = TRUE when the maximum lies on the window boundary
#' (the real peak may lie outside the window).
estimate_tm <- function(curves, tm_windows = list()) {
  windows <- data.frame(primer_set = character(), tm_min = numeric(),
                        tm_max = numeric())
  if (length(tm_windows) > 0) {
    windows <- data.frame(primer_set = names(tm_windows),
                          tm_min = vapply(tm_windows, `[`, numeric(1), 1),
                          tm_max = vapply(tm_windows, `[`, numeric(1), 2),
                          row.names = NULL)
  }
  curves |>
    dplyr::left_join(windows, by = "primer_set") |>
    dplyr::mutate(tm_min = dplyr::coalesce(.data$tm_min, -Inf),
                  tm_max = dplyr::coalesce(.data$tm_max, Inf)) |>
    dplyr::filter(.data$temperature >= .data$tm_min,
                  .data$temperature <= .data$tm_max,
                  !is.na(.data$value)) |>
    dplyr::group_by(.data$source, .data$sample_id, .data$primer_set,
                    .data$column) |>
    dplyr::mutate(t_low = min(.data$temperature),
                  t_high = max(.data$temperature)) |>
    dplyr::slice_max(.data$value, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::transmute(source = .data$source, sample_id = .data$sample_id,
                     primer_set = .data$primer_set, column = .data$column,
                     tm = .data$temperature, peak_value = .data$value,
                     window = ifelse(is.finite(.data$tm_min) |
                                       is.finite(.data$tm_max),
                                     paste0("[", .data$tm_min, ", ",
                                            .data$tm_max, "]"), "full range"),
                     at_window_edge = .data$temperature == .data$t_low |
                       .data$temperature == .data$t_high)
}

summarise_tm <- function(tm) {
  tm |>
    dplyr::group_by(.data$subset, .data$source, .data$primer_set) |>
    dplyr::summarise(n_curves = dplyr::n(), mean_tm = mean(.data$tm),
                     sd_tm = stats::sd(.data$tm), min_tm = min(.data$tm),
                     max_tm = max(.data$tm),
                     n_at_window_edge = sum(.data$at_window_edge),
                     .groups = "drop")
}

run_in_vitro <- function(cfg) {
  curves <- load_in_vitro_curves(cfg)
  report <- check_columns(curves, cfg$primer_sets)
  utils::write.csv(report, file.path(cfg$output_dir,
                                     "column_parsing_report.csv"),
                   row.names = FALSE)
  ok_columns <- report$column[report$status == "ok"]
  curves <- dplyr::filter(curves, .data$column %in% ok_columns)

  curves$flagged <- flag_columns(curves$column, cfg$flagged_sample_patterns)
  curves$subset <- ifelse(curves$flagged, "flagged", "main")
  utils::write.csv(curves, file.path(cfg$output_dir, "melt_curves_long.csv"),
                   row.names = FALSE)

  check_temperature_grid(curves, cfg$reference_sources)

  # Tm for every curve (all sources, both subsets)
  tm <- estimate_tm(curves, cfg$tm_windows)
  tm$subset <- curves$subset[match(tm$column, curves$column)]
  tm_summary <- summarise_tm(tm)
  utils::write.csv(tm, file.path(cfg$output_dir, "tm_by_curve.csv"),
                   row.names = FALSE)
  utils::write.csv(tm_summary, file.path(cfg$output_dir, "tm_summary.csv"),
                   row.names = FALSE)
  print(dplyr::filter(tm_summary, .data$source == cfg$unknown_source))

  # Figures per subset
  plot_data <- curves |>
    dplyr::filter(.data$source %in% cfg$sources_to_plot,
                  .data$temperature >= cfg$plot_temperature_range[1],
                  .data$temperature <= cfg$plot_temperature_range[2])
  colour_scale <- colour_scale_for(plot_data$source, cfg$source_colours)
  for (s in c("main", "flagged")) {
    d_subset <- dplyr::filter(plot_data, .data$subset == s)
    primers <- intersect(cfg$primer_sets, unique(d_subset$primer_set))
    if (length(primers) == 0) next
    all_plots <- lapply(primers, function(p) {
      plot_all_curves(dplyr::filter(d_subset, .data$primer_set == p),
                      colour_scale, p, cfg$loess_span)
    })
    cmp_plots <- lapply(primers, function(p) {
      plot_unknown_vs_reference(dplyr::filter(d_subset, .data$primer_set == p),
                                colour_scale, p, cfg$reference_sources,
                                cfg$unknown_source, cfg$loess_span)
    })
    ggsave(file.path(cfg$output_dir, paste0("fig_", s, "_curves.png")),
           patchwork::wrap_plots(all_plots) +
             patchwork::plot_layout(guides = "collect"),
           width = 12, height = 8, dpi = 300)
    ggsave(file.path(cfg$output_dir,
                     paste0("fig_", s, "_unknown_vs_reference.png")),
           patchwork::wrap_plots(cmp_plots) +
             patchwork::plot_layout(guides = "collect"),
           width = 12, height = 8, dpi = 300)
  }
  invisible(list(curves = curves, tm = tm, tm_summary = tm_summary))
}

# -----------------------------------------------------------------------------
# IN SILICO FUNCTIONS
# -----------------------------------------------------------------------------

save_base_plot <- function(path, plot_fun, width = 2400, height = 1600,
                           res = 300) {
  grDevices::png(path, width = width, height = height, res = res)
  on.exit(grDevices::dev.off())
  plot_fun()
}

run_meltdna <- function(cfg) {
  if (!requireNamespace("DECIPHER", quietly = TRUE) ||
      !requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Install Bioconductor packages DECIPHER and Biostrings for this step.")
  }
  dna <- Biostrings::readDNAStringSet(cfg$insilico_fasta)
  message("Read ", length(dna), " sequences (widths ",
          paste(range(Biostrings::width(dna)), collapse = "-"), " bp).")
  cols <- seq_along(dna)
  out <- cfg$output_dir

  temps <- seq(70, 90, by = 0.1)
  melt <- DECIPHER::MeltDNA(dna, type = "melt", temps = temps,
                            ions = cfg$insilico_ions)
  save_base_plot(file.path(out, "insilico_melt_curves.png"), function() {
    graphics::matplot(temps, melt, type = "l", lty = 1, col = cols,
                      xlab = "Temperature (°C)", ylab = "Average theta",
                      main = cfg$insilico_title)
    graphics::legend("topleft", names(dna), lty = 1, col = cols, cex = 0.6)
  })

  region <- cfg$insilico_subseq
  if (any(Biostrings::width(dna) < region[2])) {
    stop("Some sequences are shorter than insilico_subseq end (", region[2],
         " bp).", call. = FALSE)
  }
  temps_d <- seq(82, 90, by = 0.05)
  deriv <- DECIPHER::MeltDNA(Biostrings::subseq(dna, region[1], region[2]),
                             type = "derivative", temps = temps_d,
                             ions = cfg$insilico_ions)
  save_base_plot(file.path(out, "insilico_derivative_curves.png"), function() {
    graphics::matplot(temps_d, deriv, type = "l", lty = 1, col = cols,
                      xlab = "Temperature (°C)",
                      ylab = "-d(theta)/dTemp",
                      main = sprintf("%s, positions %d-%d", cfg$insilico_title,
                                     region[1], region[2]))
    graphics::legend("topleft", names(dna), lty = 1, col = cols, cex = 0.5)
  })
  predicted_tm <- data.frame(sequence = names(dna),
                             tm = temps_d[apply(deriv, 2, which.max)])
  utils::write.csv(predicted_tm, file.path(out, "insilico_predicted_tm.csv"),
                   row.names = FALSE)

  pos_temps <- cfg$insilico_position_temps
  helicity <- DECIPHER::MeltDNA(dna[1], type = "position", temps = pos_temps,
                                ions = cfg$insilico_ions)[[1]]
  save_base_plot(file.path(out, "insilico_positional_helicity.png"), function() {
    graphics::matplot(seq_len(ncol(helicity)), t(helicity), type = "l",
                      lty = seq_along(pos_temps), col = seq_along(pos_temps),
                      xlab = "Nucleotide position", ylab = "Theta",
                      main = paste("Positional helicity:", names(dna)[1]))
    graphics::legend("topright",
                     legend = paste0(formatC(pos_temps, digits = 1,
                                             format = "f"), " °C"),
                     col = seq_along(pos_temps), lty = seq_along(pos_temps),
                     bg = "white", cex = 0.8)
  })
  invisible(predicted_tm)
}

#' Copy FASTA files into `out_dir`, replacing every header line by "," as
#' required for batch input to uMELT. Previously prepared files ("header_*")
#' are never re-processed.
prepare_umelt_fasta <- function(in_dir, out_dir,
                                pattern = "\\.(fa|fas|fasta)$") {
  files <- list.files(in_dir, pattern = pattern, full.names = TRUE,
                      ignore.case = TRUE)
  files <- files[!startsWith(basename(files), "header_")]
  if (length(files) == 0) stop("No FASTA files found in ", in_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (f in files) {
    lines <- readLines(f)
    lines[startsWith(lines, ">")] <- ","
    writeLines(lines, file.path(out_dir, paste0("header_", basename(f))))
  }
  message("Prepared ", length(files), " FASTA file(s) in ", out_dir)
  invisible(files)
}

#' Read uMELT output: first line is a title, then a header with a temperature
#' column and one "-dF/dT" column per sequence (plus helicity columns and a
#' trailing empty column, which are ignored).
read_umelt_output <- function(path) {
  raw <- readr::read_csv(path, skip = 1, show_col_types = FALSE)
  temp_col <- grep("^Temp", names(raw), value = TRUE)[1]
  deriv_cols <- grep("dF/dT", names(raw), value = TRUE, fixed = TRUE)
  if (is.na(temp_col) || length(deriv_cols) == 0) {
    stop("Unexpected uMELT format: need a 'Temp' column and '-dF/dT' columns.")
  }
  raw[, c(temp_col, deriv_cols)] |>
    dplyr::rename(temperature = dplyr::all_of(temp_col)) |>
    tidyr::pivot_longer(-dplyr::all_of("temperature"),
                        names_to = "column", values_to = "dF_dT") |>
    dplyr::mutate(haplotype = sub(":.*$", "", .data$column))
}

run_umelt_results <- function(cfg) {
  umelt <- read_umelt_output(cfg$umelt_output_file)
  tm <- umelt |>
    dplyr::group_by(.data$haplotype) |>
    dplyr::slice_max(.data$dF_dT, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::select("haplotype", tm = "temperature")
  print(tm)
  utils::write.csv(tm, file.path(cfg$output_dir, "umelt_predicted_tm.csv"),
                   row.names = FALSE)

  base <- ggplot(umelt, aes(x = .data$temperature, y = .data$dF_dT,
                            colour = .data$haplotype)) +
    geom_line() +
    coord_cartesian(xlim = cfg$umelt_temperature_range) +
    labs(x = "Temperature (°C)", y = "-dF/dT", colour = "Haplotype") +
    theme_bw()
  ggsave(file.path(cfg$output_dir, "umelt_curves_overlay.png"),
         base + ggtitle(cfg$umelt_title), width = 8, height = 5, dpi = 300)
  ggsave(file.path(cfg$output_dir, "umelt_curves_by_haplotype.png"),
         base + facet_wrap(~ haplotype) + theme(legend.position = "none") +
           ggtitle(cfg$umelt_title), width = 10, height = 7, dpi = 300)
  invisible(tm)
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
main <- function(cfg) {
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  results <- list()
  if ("in_vitro" %in% cfg$run_steps) results$in_vitro <- run_in_vitro(cfg)
  if ("in_silico_meltdna" %in% cfg$run_steps) results$meltdna <- run_meltdna(cfg)
  if ("umelt_prepare" %in% cfg$run_steps) {
    prepare_umelt_fasta(cfg$umelt_fasta_dir,
                        file.path(cfg$output_dir, "umelt_input"))
  }
  if ("umelt_results" %in% cfg$run_steps) {
    results$umelt <- run_umelt_results(cfg)
  }
  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(cfg$output_dir, "session_info.txt"))
  invisible(results)
}

if (!isTRUE(getOption("cgw.source_only"))) {
  results <- main(config)
}
