# End-to-end run on data/example/freezer, checked against events.csv
s <- source_script("freezer_temperature_log.R")

cfg <- s$config
cfg$input_file <- example_path("freezer", "temperature_log.csv")
cfg$output_dir <- fresh_output_dir("freezer")
warnings <- character(0)
utils::capture.output(res <- withCallingHandlers(
  suppressMessages(s$main(cfg)),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }))
events <- utils::read.csv(example_path("freezer", "events.csv"))
at <- function(x) as.POSIXct(x, tz = cfg$time_zone)

test_that("the 4-hour logging gap is detected", {
  expect_equal(nrow(res$gaps), 1)
  gap <- events[events$event == "logging gap", ]
  expect_equal(res$gaps$gap_start, at(gap$start))
  expect_equal(res$gaps$duration_hours, 4)
})

test_that("the three malformed rows and the duplicate are reported", {
  expect_true(any(grepl("^3 of .* could not be parsed", warnings)))
  expect_true(any(grepl("1 duplicated timestamp", warnings)))
  unparsed <- utils::read.csv(file.path(cfg$output_dir, "unparsed_rows.csv"))
  expect_equal(nrow(unparsed), 3)
})

test_that("alarm readings fall only within the planted warming events", {
  above <- res$data$datetime[res$data$temperature > cfg$alarm_threshold_c]
  expect_gt(length(above), 0)
  warm <- events[events$event %in% c("slow warming", "door opening"), ]
  inside <- vapply(seq_along(above), function(i) {
    any(above[i] >= at(warm$start) & above[i] <= at(warm$end))
  }, logical(1))
  expect_true(all(inside))
  sw <- warm[warm$event == "slow warming", ]
  expect_gt(sum(above >= at(sw$start) & above <= at(sw$end)), 50)
})
