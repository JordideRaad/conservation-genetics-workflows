skip_if_not_installed("SNPRelate")
skip_if_not_installed("pheatmap")
s <- source_script("ddrad_pca_kinship_structure.R")

test_that("sample suffix is removed literally, not as a regex", {
  expect_equal(s$clean_sample_names(c("IND001.calmd", "IND002xcalmd"), ".calmd"),
               c("IND001", "IND002xcalmd"))
})

test_that("KING kinship values are classified by degree", {
  expect_equal(as.character(s$classify_king_degree(c(0.01, 0.06, 0.12, 0.25, 0.45))),
               c("unrelated", "third degree", "second degree",
                 "first degree", "duplicate / MZ twin"))
})

test_that("sliding-window SNP counts are correct", {
  w <- s$count_snps_in_windows(c(1, 5, 10, 11, 25), size_bp = 10, shift_bp = 5)
  # windows: [1,10] [6,15] [11,20] [16,25] [21,30]
  expect_equal(w$n_snps, c(3, 2, 1, 1, 1))
})

test_that("STRUCTURE export writes two rows per individual", {
  geno <- matrix(c(0, 1, 2, NA), 2, 2)
  f <- tempfile(fileext = ".str")
  s$write_structure_file(geno, c("a", "b"), c("m1", "m2"), f, popdata = c(1, 2))
  lines <- readLines(f)
  expect_equal(lines[1], "m1 m2")
  expect_equal(lines[2:5], c("a 1 2 1", "a 1 2 1", "b 2 1 -9", "b 2 2 -9"))
})

test_that("sample selection is by ID and reports exclusions", {
  sel <- s$select_samples(c("IND001.calmd", "IND045.calmd", "X9.calmd"),
                          c("IND001", "IND045", "X9"),
                          data.frame(sample_id = c("IND001", "IND045")),
                          "sample_id", exclude = "IND045")
  expect_equal(sel$analysed, c(TRUE, FALSE, FALSE))
  expect_equal(sel$exclusion_reason, c("", "in exclusion list", "not in metadata"))
})

test_that("relative paths resolve against the project dir, absolute ones are kept", {
  root <- tempdir()
  expect_equal(s$resolve_path("data/x.vcf", root),
               file.path(normalizePath(root, winslash = "/"), "data/x.vcf"))
  expect_equal(s$resolve_path("C:/data/x.vcf", root), "C:/data/x.vcf")
  expect_equal(s$resolve_path("/data/x.vcf", root), "/data/x.vcf")
  expect_null(s$resolve_path(NULL, root))
})

test_that("missing inputs stop with a clear message", {
  cfg <- list(vcf_file = tempfile(), gds_file = tempfile(),
              metadata_file = NULL)
  expect_error(s$check_inputs(cfg, TRUE), "VCF file not found")
  expect_silent(s$check_inputs(cfg, FALSE))
})
