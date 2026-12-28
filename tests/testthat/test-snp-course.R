skip_if_not_installed("snpReady")
skip_if_not_installed("adegenet")
s <- source_script("snp_conservation_genetics_course.R")

test_that("PID and PIDsib match the Waits et al. (2001) formulas", {
  pid <- s$compute_pid_table(0.5, 0.5, "m1")
  expect_equal(pid$pid, 0.375)
  expect_equal(pid$pid_sib, 0.59375)
})

test_that("cumulative PIDsib is the product of per-marker PIDsib values", {
  p <- c(0.5, 0.2, 0.1, 0.35)
  pid <- s$compute_pid_table(p, 1 - p, paste0("m", 1:4))
  cum <- s$cumulative_pid(pid)
  last <- function(stat) utils::tail(cum$cumulative[cum$statistic == stat], 1)
  expect_equal(last("PID"), prod(pid$pid))
  expect_equal(last("PIDsib"), prod(pid$pid_sib))
  # curves are monotonically non-increasing
  for (st in c("PID", "PIDsib")) {
    expect_true(all(diff(cum$cumulative[cum$statistic == st]) <= 0))
  }
})

test_that("top_relatives excludes the focal individual", {
  G <- matrix(c(1.0, 0.5, 0.1,
                0.5, 1.0, 0.2,
                0.1, 0.2, 1.0), 3, dimnames = list(c("U", "A", "B"),
                                                   c("U", "A", "B")))
  r <- s$top_relatives(G, "U", 5)
  expect_equal(r$individual, c("A", "B"))
  expect_error(s$top_relatives(G, "X"), "not in relationship matrix")
})

test_that("dosage_to_genind encodes 0/1/2 as allele counts", {
  M <- matrix(c(0, 1, 2, NA), 2, 2, dimnames = list(c("i1", "i2"),
                                                    c("snpA", "snpB")))
  gi <- s$dosage_to_genind(M, c("p1", "p1"))
  counts <- adegenet::tab(gi)
  expect_equal(unname(counts["i1", "snpA.1"]), 2)
  expect_equal(unname(counts["i2", "snpA.1"]), 1)
  expect_equal(unname(counts["i1", "snpB.2"]), 2)
  expect_true(is.na(counts["i2", "snpB.2"]))
  expect_error(s$dosage_to_genind(M * 0.5, c("p1", "p1")), "other than")
})

test_that("HWE summary counts p == 0 as significant and applies BH", {
  markers <- data.frame(chiSq = c(50, 3, 0.1, 0.2), pval = c(0, 0.04, 0.8, 0.6),
                        row.names = paste0("m", 1:4))
  tab <- s$hwe_marker_table(markers, "whole")
  sm <- s$hwe_summary(tab, 0.05)
  expect_equal(sm$n_p_equal_zero, 1)
  expect_equal(sm$n_p_below_alpha, 2)
  expect_equal(sm$n_significant_bh, 1)
})

test_that("only sub-populations with HWE results are tabulated (not F.stats)", {
  hwe_cols <- data.frame(chiSq = 1, pval = 0.3, row.names = "m1")
  bygroup <- list(sub_1 = list(Markers = hwe_cols),
                  sub_2 = list(Markers = hwe_cols),
                  F.stats = list(Markers = data.frame(Fis = 0, Fst = 0.1,
                                                      Fit = 0.1)))
  expect_equal(s$hwe_group_names(bygroup), c("sub_1", "sub_2"))
})

test_that("monomorphic markers (chiSq 0, p 0 from popgen) count as not tested", {
  markers <- data.frame(chiSq = c(50, 0, 3), pval = c(0, 0, 0.04),
                        row.names = paste0("m", 1:3))
  tab <- s$hwe_marker_table(markers, "sub_1")
  expect_true(is.na(tab$p_value[tab$marker == "m2"]))
  sm <- s$hwe_summary(tab, 0.05)
  expect_equal(sm$n_tested, 2)
  expect_equal(sm$n_p_equal_zero, 1)
  expect_equal(sm$n_p_below_alpha, 2)
})

make_long_genotypes <- function(n_ind = 12, n_snp = 30, miss_rate = 0.05) {
  set.seed(1)
  bases <- c("A", "G")
  d <- expand.grid(marker = sprintf("m%02d", seq_len(n_snp)),
                   sample = sprintf("i%02d", seq_len(n_ind)),
                   stringsAsFactors = FALSE)[, c("sample", "marker")]
  d$allele1 <- sample(bases, nrow(d), TRUE)
  d$allele2 <- sample(bases, nrow(d), TRUE)
  miss <- stats::runif(nrow(d)) < miss_rate
  d$allele1[miss] <- NA
  d$allele2[miss] <- NA
  d
}

test_that("SNP QC imputes missing genotypes as 0/1/2 and reports how many", {
  geno <- make_long_genotypes()
  qc <- list(sweep_sample = 1, call_rate = 0.5, maf = 0.01,
             impute = TRUE, impute_type = "wright")
  res <- suppressMessages(s$run_snp_qc(geno, qc, seed = 42))
  expect_false(anyNA(res$M))
  expect_true(all(res$M %in% 0:2))
  expect_gt(res$n_imputed, 0)
  # Same seed, same imputed values
  res2 <- suppressMessages(s$run_snp_qc(geno, qc, seed = 42))
  expect_identical(res$M, res2$M)
})

test_that("SNP QC keeps missing genotypes when imputation is off", {
  geno <- make_long_genotypes()
  qc <- list(sweep_sample = 1, call_rate = 0.5, maf = 0.01, impute = FALSE)
  res <- suppressMessages(s$run_snp_qc(geno, qc))
  expect_true(anyNA(res$M))
  expect_equal(res$n_imputed, 0)
})

test_that("long genotype files with duplicated sample x marker rows stop", {
  f <- tempfile(fileext = ".txt")
  writeLines(c("sample marker allele1 allele2", "i1 m1 A G", "i1 m1 A A"), f)
  expect_error(suppressMessages(s$read_long_genotypes(f)), "duplicated")
})

test_that("metadata is matched by ID and samples without metadata stop", {
  meta <- data.frame(ID = c("b", "a", "c"), Pop = c("p2", "p1", "p3"))
  expect_message(out <- s$align_metadata(c("a", "b"), meta, "ID", "Pop"),
                 "removed by QC .*c")
  expect_equal(out$Pop, c("p1", "p2"))
  expect_error(s$align_metadata(c("a", "z"), meta, "ID", "Pop"),
               "No metadata for: z")
})

test_that("markers_needed returns the first marker count below the threshold", {
  cum <- data.frame(n_markers = rep(1:3, 2),
                    statistic = rep(c("PID", "PIDsib"), each = 3),
                    cumulative = c(0.1, 0.004, 0.001, 0.5, 0.2, 0.1))
  nd <- s$markers_needed(cum, 0.005)
  expect_equal(nd$n_markers_needed, c(2L, NA_integer_))
})
