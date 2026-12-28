# Source an analysis script from R/ without running its main() function.
source_script <- function(name) {
  old <- options(cgw.source_only = TRUE)
  on.exit(options(old))
  env <- new.env()
  sys.source(testthat::test_path("..", "..", "R", name), envir = env)
  env
}

# Repository root and paths into the synthetic example data (data/example/).
repo_root <- function() {
  normalizePath(testthat::test_path("..", ".."), winslash = "/")
}
example_path <- function(...) {
  file.path(repo_root(), "data", "example", ...)
}

# A fresh, empty output folder for one end-to-end run.
fresh_output_dir <- function(name) {
  path <- file.path(tempdir(), paste0("cgw_e2e_", name))
  unlink(path, recursive = TRUE)
  dir.create(path, recursive = TRUE)
  normalizePath(path, winslash = "/")
}

# Unordered pair key, so (A, B) and (B, A) match.
pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "|")
