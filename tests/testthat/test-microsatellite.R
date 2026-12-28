skip_if_not_installed("adegenet")
skip_if_not_installed("hierfstat")
s <- source_script("microsatellite_summary_statistics.R")

test_that("genotype format check accepts only complete diploid genotypes", {
  x <- c("152/156", "152/0", "152/", "/152", "152", "098/102")
  expect_equal(s$is_valid_diploid_genotype(x, "/", c("0", "000")),
               c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
})

test_that("validation stops on duplicated sample IDs and bad genotypes", {
  df <- data.frame(sample_ID = c("A", "A"), Pop = c("p1", "p1"),
                   L1 = c("1/2", "2/2"))
  expect_error(s$validate_genotype_table(df, "sample_ID", "Pop", "/", "0"),
               "Duplicated")
  df$sample_ID <- c("A", "B"); df$L1[2] <- "2/0"
  expect_error(s$validate_genotype_table(df, "sample_ID", "Pop", "/", "0"),
               "not two alleles")
})

test_that("full run on synthetic data writes the expected outputs", {
  set.seed(1)
  n <- 20
  alleles <- c("150", "152", "154", "156")
  geno <- function() paste(sample(alleles, n, TRUE), sample(alleles, n, TRUE),
                           sep = "/")
  df <- data.frame(sample_ID = sprintf("IND%03d", 1:n),
                   Pop = rep(c("North", "South"), each = n / 2),
                   Loc1 = geno(), Loc2 = geno(), Loc3 = geno())
  df$Loc2[3] <- "0/0"   # a missing genotype
  in_file <- tempfile(fileext = ".csv")
  utils::write.table(df, in_file, sep = ";", row.names = FALSE, quote = FALSE)

  cfg <- s$config
  cfg$genotype_file <- in_file
  cfg$output_dir <- file.path(tempdir(), "msat_test")
  res <- s$main(cfg)

  expect_true(file.exists(file.path(cfg$output_dir, "fig_pca.png")))
  expect_equal(nrow(res$pooled), 3)
  expect_equal(res$missing$by_locus$n_missing, c(0, 1, 0))
  observed_alleles <- length(unique(unlist(strsplit(df$Loc1, "/"))))
  expect_equal(res$pooled$n_alleles[res$pooled$locus == "Loc1"],
               observed_alleles)
})

test_that("missing-data summary counts per locus and per individual", {
  geno <- data.frame(L1 = c("1/2", NA, "2/2"), L2 = c(NA, NA, "1/1"))
  m <- s$summarise_missing(geno, c("a", "b", "c"))
  expect_equal(m$by_locus$n_missing, c(1, 2))
  expect_equal(m$by_individual$n_missing, c(1, 2, 0))
  expect_equal(m$by_individual$prop_missing, c(0.5, 1, 0))
})

test_that("leading-zero alleles survive reading", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("sample_ID;Pop;L1", "A;p1;098/102", "B;p1;0/0"), f)
  d <- s$read_genotype_table(f, ";", c("NA", "0/0"))
  expect_equal(d$L1, c("098/102", NA))
})
