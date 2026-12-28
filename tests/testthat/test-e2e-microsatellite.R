# End-to-end run on data/example/microsatellites
skip_if_not_installed("adegenet")
skip_if_not_installed("hierfstat")
s <- source_script("microsatellite_summary_statistics.R")

cfg <- s$config
cfg$genotype_file <- example_path("microsatellites", "genotypes.csv")
cfg$output_dir <- fresh_output_dir("msat")
res <- suppressMessages(s$main(cfg))
by_pop <- res$by_population_mean

test_that("the inbred population (pop_2) has Ho < Hs and positive Fis", {
  p2 <- by_pop[by_pop$population == "pop_2", ]
  expect_lt(p2$ho, p2$hs)
  expect_gt(p2$fis, 0.15)
  others <- by_pop[by_pop$population != "pop_2", ]
  expect_true(all(abs(others$fis) < 0.15))
})

test_that("the differentiated population (pop_3) separates on PCA axis 1", {
  pc1 <- res$pca$li[, 1]
  pop <- adegenet::pop(res$genind)
  m <- tapply(pc1, pop, mean)
  others <- m[names(m) != "pop_3"]
  expect_gt(min(abs(m["pop_3"] - others)), 2 * abs(diff(others)))
})

test_that("leading-zero alleles and both missing codes are read correctly", {
  expect_true("090" %in% adegenet::alleles(res$genind)$Loc03)
  raw <- utils::read.csv(cfg$genotype_file, sep = ";",
                         colClasses = "character", na.strings = character(0))
  n_codes <- sum(as.matrix(raw[, -(1:2)]) %in% c("NA", "0/0"))
  expect_equal(sum(res$missing$by_locus$n_missing), n_codes)
})

test_that("validation stops on a planted half-missing genotype", {
  raw <- utils::read.csv(cfg$genotype_file, sep = ";",
                         colClasses = "character", check.names = FALSE)
  raw$Loc01[5] <- "152/0"
  bad_file <- tempfile(fileext = ".csv")
  utils::write.table(raw, bad_file, sep = ";", quote = FALSE,
                     row.names = FALSE)
  bad_cfg <- cfg
  bad_cfg$genotype_file <- bad_file
  bad_cfg$output_dir <- fresh_output_dir("msat_bad")
  expect_error(utils::capture.output(suppressMessages(s$main(bad_cfg))),
               "not two alleles")
})
