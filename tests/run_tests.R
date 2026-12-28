# Run the unit tests from the repository root:
#     Rscript tests/run_tests.R
# Tests for a script are skipped when the packages it needs are not installed.
# Set the environment variable CGW_FAIL_ON_SKIP=true (as CI does) to treat any
# skipped test as a failure, so a missing package cannot pass unnoticed.
results <- testthat::test_dir("tests/testthat", reporter = "summary",
                              stop_on_failure = TRUE)

if (identical(tolower(Sys.getenv("CGW_FAIL_ON_SKIP")), "true")) {
  df <- as.data.frame(results)
  skipped <- paste(df$file[df$skipped], df$test[df$skipped], sep = ": ")
  # A skip at file level (e.g. skip_if_not_installed() at the top of a file)
  # leaves no row in the results, so also check that every test file ran.
  test_files <- list.files("tests/testthat", pattern = "^test.*\\.[rR]$")
  not_run <- setdiff(test_files, df$file)
  if (length(skipped) || length(not_run)) {
    message("Skipped (CGW_FAIL_ON_SKIP=true):\n  ",
            paste(c(skipped, if (length(not_run)) paste0(not_run, ": whole file")),
                  collapse = "\n  "))
    quit(status = 1)
  }
  message("No tests skipped.")
}
