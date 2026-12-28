# =============================================================================
# simulate_freezer_log.R
# =============================================================================
#
# PURPOSE
#   Generate the synthetic -80 °C freezer temperature log for
#   R/freezer_temperature_log.R. No real data are used.
#
# WHAT IS BUILT IN
#   30 days (2026-02-01 00:00 to 2026-03-02 23:55, local time; no DST change)
#   of readings every 5 minutes around -80 °C: compressor cycling (~0.4 °C,
#   45-minute period) plus measurement noise (SD 0.15 °C). Events:
#     - door openings: two short spikes (to about -66 and -71 °C) that recover
#       within about 30 minutes;
#     - slow warming: a 20-hour rise to about -64 °C (above a -70 °C alarm
#       threshold for several hours), then recovery over 3 hours;
#     - logging gap: 4 hours with no readings;
#     - duplicated timestamp: one reading written twice (different values);
#     - malformed rows: one bad date format, one "ERR" and one "--.-"
#       temperature.
#   All events are listed in events.csv.
#
# OUTPUT (data/example/freezer/)
#   temperature_log.csv   ","-separated: Date (dd/mm/yyyy), Time (HH:MM:SS), RTD
#   events.csv            what was planted where (for tests and documentation)
#
# USAGE
#   From the repository root:  Rscript data-raw/simulate_freezer_log.R
#   Base R only. The seed is fixed, so the output is identical on every run.
# =============================================================================

SEED     <- 20261224
OUT_DIR  <- "data/example/freezer"
TZ       <- "Europe/Brussels"
START    <- as.POSIXct("2026-02-01 00:00:00", tz = TZ)
N_DAYS   <- 30
STEP_SEC <- 300

set.seed(SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

write_lf <- function(df, path, sep) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  utils::write.table(df, con, sep = sep, quote = FALSE, row.names = FALSE)
}
at <- function(s) as.POSIXct(s, tz = TZ)

time <- seq(START, by = STEP_SEC, length.out = N_DAYS * 86400 / STEP_SEC)
minutes <- as.numeric(time - START, units = "mins")
temp <- -80 + 0.4 * sin(2 * pi * minutes / 45) + stats::rnorm(length(time), 0, 0.15)

# --- Door openings: jump, then exponential recovery (time constant 8 min) -------
door <- function(temp, when, peak) {
  dt <- as.numeric(time - at(when), units = "mins")
  after <- dt >= 0
  temp[after] <- temp[after] + (peak + 80) * exp(-dt[after] / 8)
  temp
}
temp <- door(temp, "2026-02-06 10:35:00", -66)
temp <- door(temp, "2026-02-19 14:10:00", -71)

# --- Slow warming: linear rise over 20 h, plateau 2 h, recovery over 3 h --------
warm_start <- at("2026-02-24 02:00:00")
dt_h <- as.numeric(time - warm_start, units = "hours")
rise <- ifelse(dt_h < 0, 0,
        ifelse(dt_h < 20, dt_h / 20,
        ifelse(dt_h < 22, 1,
        ifelse(dt_h < 25, 1 - (dt_h - 22) / 3, 0))))
temp <- temp + 16 * rise

log <- data.frame(Date = format(time, "%d/%m/%Y"),
                  Time = format(time, "%H:%M:%S"),
                  RTD = sprintf("%.1f", temp))

# --- Logging gap: drop 4 hours of readings ---------------------------------------
gap_start <- at("2026-02-12 01:00:00")
gap_end <- at("2026-02-12 05:00:00")
log <- log[!(time > gap_start & time < gap_end), ]
time <- time[!(time > gap_start & time < gap_end)]

# --- Duplicated timestamp: the logger writes one reading twice -------------------
dup_at <- which(time == at("2026-02-15 08:20:00"))
dup_row <- log[dup_at, ]
dup_row$RTD <- sprintf("%.1f", as.numeric(dup_row$RTD) + 0.2)
log <- rbind(log[seq_len(dup_at), ], dup_row, log[-seq_len(dup_at), ])

# --- Malformed rows (replace existing readings) -----------------------------------
bad_date <- which(log$Date == "03/02/2026" & log$Time == "12:00:00")
log$Date[bad_date] <- "2026-02-03"
bad_err <- which(log$Date == "09/02/2026" & log$Time == "06:30:00")
log$RTD[bad_err] <- "ERR"
bad_dash <- which(log$Date == "27/02/2026" & log$Time == "18:45:00")
log$RTD[bad_dash] <- "--.-"

write_lf(log, file.path(OUT_DIR, "temperature_log.csv"), sep = ",")

events <- data.frame(
  event = c("door opening", "door opening", "slow warming",
            "logging gap", "duplicated timestamp",
            "malformed row: date format", "malformed row: temperature",
            "malformed row: temperature"),
  start = c("2026-02-06 10:35:00", "2026-02-19 14:10:00", "2026-02-24 02:00:00",
            "2026-02-12 01:00:00", "2026-02-15 08:20:00", "2026-02-03 12:00:00",
            "2026-02-09 06:30:00", "2026-02-27 18:45:00"),
  end = c("2026-02-06 11:05:00", "2026-02-19 14:40:00", "2026-02-25 03:00:00",
          "2026-02-12 05:00:00", "", "", "", ""),
  detail = c("peak about -66 C", "peak about -71 C",
             "peak about -64 C; above -70 C for several hours",
             "no readings for 4 hours", "same timestamp written twice",
             "Date written as 2026-02-03", "RTD = ERR", "RTD = --.-")
)
write_lf(events, file.path(OUT_DIR, "events.csv"), sep = ",")

message(sprintf("Wrote %d rows to %s", nrow(log),
                file.path(OUT_DIR, "temperature_log.csv")))
