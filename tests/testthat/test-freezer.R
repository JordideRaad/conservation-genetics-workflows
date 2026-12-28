s <- source_script("freezer_temperature_log.R")

test_that("gaps are detected and line breaks inserted", {
  t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
  times <- t0 + c(0, 60, 120, 180, 1200, 1260)
  expect_equal(s$find_gaps(times, 3), 4L)
  line <- s$insert_gap_breaks(times, 1:6, 4L)
  expect_equal(line$value, c(1, 2, 3, 4, NA, 5, 6))
})

test_that("unparseable rows are excluded and reported", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("Date,Time,RTD",
               "01/01/2025,00:00:00,-80.1",
               "01/01/2025,00:01:00,-80.0",
               "2025-01-01,00:02:00,-79.9",   # wrong date format
               "01/01/2025,00:03:00,error"),   # non-numeric temperature
             f)
  cfg <- s$config
  cfg$input_file <- f
  cfg$output_dir <- file.path(tempdir(), "freezer_test")
  expect_warning(res <- s$main(cfg), "could not be parsed")
  expect_equal(nrow(res$data), 2)
  expect_true(file.exists(file.path(cfg$output_dir, "unparsed_rows.csv")))
})

test_that("summary reports readings above the alarm threshold", {
  t0 <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
  d <- data.frame(datetime = t0 + 60 * 0:3,
                  temperature = c(-80, -79, -69, -65))
  sm <- s$summarise_log(d, integer(0), -70)
  expect_equal(sm$n_above_threshold, 2)
  expect_equal(sm$pct_above_threshold, 50)
  expect_equal(sm$median_interval_min, 1)
  expect_null(s$summarise_log(d, integer(0), NA)$n_above_threshold)
})
