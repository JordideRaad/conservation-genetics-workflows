# =============================================================================
# freezer_temperature_log.R
# =============================================================================
#
# PURPOSE
#   Check and visualise a temperature log from a laboratory freezer (e.g. an
#   RTD probe logger in a -80 °C sample freezer).
#
# WHAT THE SCRIPT DOES
#   1. Reads a CSV export with separate date and time columns and a
#      temperature column.
#   2. Combines date and time into one timestamp in an explicit time zone and
#      reports rows whose timestamp or temperature could not be parsed
#      (they are excluded from the plot and summary, never silently).
#   3. Sorts readings by time and reports duplicated timestamps and gaps in
#      logging (intervals longer than config$gap_factor x the typical interval).
#   4. Summarises the record (period, number of readings, min/mean/max) and,
#      if an alarm threshold is set, the number and share of readings above it.
#   5. Plots temperature over time; the line is interrupted at logging gaps so
#      that missing periods are not drawn as straight lines.
#
# INPUT
#   CSV file with (default) columns Date (dd/mm/yyyy), Time (HH:MM:SS) and RTD
#   (temperature in °C). Column names, formats and separators are set in CONFIG.
#
# OUTPUT (in config$output_dir)
#   temperature_summary.csv, logging_gaps.csv, unparsed_rows.csv (if any),
#   fig_temperature_over_time.png
#
# USAGE
#   Rscript R/freezer_temperature_log.R            (uses config$input_file)
#   Rscript R/freezer_temperature_log.R my_log.csv (overrides the input file)
#
# NOTES
#   - Timestamps are interpreted in config$time_zone. Around the autumn
#     daylight-saving change, local clock times between 02:00 and 03:00 occur
#     twice and cannot be ordered unambiguously; loggers set to UTC avoid this.
#
# REQUIREMENTS
#   Base R only (R >= 4.1).
# =============================================================================

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
config <- list(
  input_file        = "data/example/freezer/temperature_log.csv",
  field_sep         = ",",
  decimal_mark      = ".",
  date_col          = "Date",
  time_col          = "Time",
  temperature_col   = "RTD",
  datetime_format   = "%d/%m/%Y %H:%M:%S",
  time_zone         = "Europe/Brussels",
  alarm_threshold_c = -70,        # alarm limit for a -80 °C freezer; NA = none
  gap_factor        = 3,
  plot_title        = "Freezer temperature (RTD probe)",
  output_dir        = "results/freezer_temperature"
)

# -----------------------------------------------------------------------------
# FUNCTIONS
# -----------------------------------------------------------------------------

read_temperature_log <- function(path, cfg) {
  if (!file.exists(path)) stop("Input file not found: ", path, call. = FALSE)
  df <- utils::read.csv(path, sep = cfg$field_sep, dec = cfg$decimal_mark,
                        stringsAsFactors = FALSE, check.names = FALSE)
  needed <- c(cfg$date_col, cfg$time_col, cfg$temperature_col)
  missing_cols <- setdiff(needed, names(df))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found: ", paste(missing_cols, collapse = ", "),
         ". Available: ", paste(names(df), collapse = ", "), call. = FALSE)
  }
  if (nrow(df) == 0) stop("The log file contains no rows.", call. = FALSE)
  df
}

#' Parse date + time columns and the temperature; adds `datetime`,
#' `temperature` and `row_number` columns.
parse_log <- function(df, cfg) {
  df$row_number <- seq_len(nrow(df))
  df$datetime <- as.POSIXct(paste(df[[cfg$date_col]], df[[cfg$time_col]]),
                            format = cfg$datetime_format, tz = cfg$time_zone)
  df$temperature <- suppressWarnings(as.numeric(df[[cfg$temperature_col]]))
  df
}

#' Indices i where the interval between reading i and i + 1 is a gap.
find_gaps <- function(datetime, gap_factor) {
  if (length(datetime) < 3) return(integer(0))
  intervals <- as.numeric(diff(datetime), units = "secs")
  typical <- stats::median(intervals)
  which(intervals > gap_factor * typical)
}

#' Insert NA values after each gap index so a line plot breaks at gaps.
insert_gap_breaks <- function(time, value, gap_idx) {
  if (length(gap_idx) == 0) return(list(time = time, value = value))
  position <- c(seq_along(time), gap_idx + 0.5)
  ord <- order(position)
  list(time = c(time, time[gap_idx])[ord],
       value = c(value, rep(NA_real_, length(gap_idx)))[ord])
}

summarise_log <- function(d, gap_idx, threshold) {
  intervals <- as.numeric(diff(d$datetime), units = "mins")
  out <- data.frame(
    first_reading = format(min(d$datetime), "%Y-%m-%d %H:%M:%S %Z"),
    last_reading  = format(max(d$datetime), "%Y-%m-%d %H:%M:%S %Z"),
    n_readings = nrow(d),
    median_interval_min = if (length(intervals)) stats::median(intervals) else NA,
    n_gaps = length(gap_idx),
    min_c = min(d$temperature), mean_c = round(mean(d$temperature), 2),
    max_c = max(d$temperature)
  )
  if (!is.na(threshold)) {
    out$alarm_threshold_c <- threshold
    out$n_above_threshold <- sum(d$temperature > threshold)
    out$pct_above_threshold <- round(100 * mean(d$temperature > threshold), 2)
  }
  out
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
main <- function(cfg) {
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

  raw <- read_temperature_log(cfg$input_file, cfg)
  d <- parse_log(raw, cfg)

  unparsed <- is.na(d$datetime) | is.na(d$temperature)
  if (any(unparsed)) {
    warning(sum(unparsed), " of ", nrow(d), " rows could not be parsed and ",
            "were excluded (see unparsed_rows.csv). Check datetime_format, ",
            "field_sep and decimal_mark.")
    utils::write.csv(raw[unparsed, ], file.path(cfg$output_dir,
                                                "unparsed_rows.csv"),
                     row.names = FALSE)
  }
  d <- d[!unparsed, ]
  if (nrow(d) == 0) stop("No valid readings left after parsing.", call. = FALSE)

  d <- d[order(d$datetime), ]
  n_dup <- sum(duplicated(d$datetime))
  if (n_dup > 0) warning(n_dup, " duplicated timestamp(s) in the log.")

  gap_idx <- find_gaps(d$datetime, cfg$gap_factor)
  gaps <- data.frame(gap_start = d$datetime[gap_idx],
                     gap_end = d$datetime[gap_idx + 1],
                     duration_hours = round(as.numeric(
                       d$datetime[gap_idx + 1] - d$datetime[gap_idx],
                       units = "hours"), 2))
  utils::write.csv(gaps, file.path(cfg$output_dir, "logging_gaps.csv"),
                   row.names = FALSE)

  summary_table <- summarise_log(d, gap_idx, cfg$alarm_threshold_c)
  print(t(summary_table))
  utils::write.csv(summary_table, file.path(cfg$output_dir,
                                            "temperature_summary.csv"),
                   row.names = FALSE)

  line <- insert_gap_breaks(d$datetime, d$temperature, gap_idx)
  grDevices::png(file.path(cfg$output_dir, "fig_temperature_over_time.png"),
                 width = 3000, height = 1600, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::plot(line$time, line$value, type = "l", col = "#0072B2",
                 main = cfg$plot_title, xlab = paste0("Date-time (",
                                                      cfg$time_zone, ")"),
                 ylab = "Temperature (°C)")
  if (!is.na(cfg$alarm_threshold_c)) {
    graphics::abline(h = cfg$alarm_threshold_c, col = "#D55E00", lty = 2)
  }
  message("Results written to ", normalizePath(cfg$output_dir))
  invisible(list(data = d, gaps = gaps, summary = summary_table))
}

if (!isTRUE(getOption("cgw.source_only"))) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1) config$input_file <- args[1]
  results <- main(config)
}
