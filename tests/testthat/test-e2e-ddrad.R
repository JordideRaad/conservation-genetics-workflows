# End-to-end run on data/example/ddrad, checked against truth_relationships.csv
skip_if_not_installed("SNPRelate")
skip_if_not_installed("pheatmap")
s <- source_script("ddrad_pca_kinship_structure.R")

out <- fresh_output_dir("ddrad")
cfg <- s$config
cfg$project_dir <- repo_root()
cfg$gds_file <- file.path(out, "genotypes.gds")
cfg$output_dir <- out
cfg$run_mle <- FALSE                       # slow; not needed for these checks
cfg$run_steps <- c("pca", "kinship", "structure_export")
expect_warning(res <- suppressMessages(s$main(cfg)), "IND041")

king <- utils::read.csv(file.path(out, "king_robust_pairs.csv"))
truth <- utils::read.csv(example_path("ddrad", "truth_relationships.csv"))
king$key <- pair_key(king$ID1, king$ID2)
truth$key <- pair_key(truth$ID1, truth$ID2)

test_that("sample selection reports the metadata/VCF mismatches", {
  sel <- utils::read.csv(file.path(out, "sample_selection.csv"))
  expect_equal(nrow(sel), 40)
  expect_equal(sel$exclusion_reason[sel$sample_id == "IND039"],
               "not in metadata")
  expect_equal(sum(sel$analysed), 39)
})

test_that("KING-robust puts the duplicate sample pair in the top class", {
  expect_equal(king$key[1], pair_key("IND007", "IND040"))
  expect_equal(king$degree[1], "duplicate / MZ twin")
  expect_equal(sum(king$degree == "duplicate / MZ twin"), 1)
})

test_that("every parent-offspring pair is classified as first degree", {
  po <- truth$key[truth$relationship == "parent-offspring"]
  expect_length(po, 15)
  expect_true(all(king$degree[match(po, king$key)] == "first degree"))
})

test_that("related pairs have higher kinship than unrelated pairs", {
  related <- king$kinship[king$key %in% truth$key]
  unrelated <- king$kinship[!king$key %in% truth$key]
  expect_gt(stats::median(related), 0.1)
  # No unrelated pair reaches second degree (KING-robust is negative between
  # differentiated pools, so the median of unrelated pairs is below zero)
  expect_lt(max(unrelated), 0.0884)
  expect_lt(stats::median(unrelated), 0)
})

test_that("the three pools separate on PC1-PC2", {
  pca <- utils::read.csv(file.path(out, "pca_scores.csv"))
  centroids <- stats::aggregate(cbind(PC1, PC2) ~ group, data = pca, FUN = mean)
  nearest <- apply(pca[, c("PC1", "PC2")], 1, function(x) {
    d <- (centroids$PC1 - x[1])^2 + (centroids$PC2 - x[2])^2
    centroids$group[which.min(d)]
  })
  expect_gte(mean(nearest == pca$group), 0.9)
})

test_that("STRUCTURE export has two rows per analysed sample", {
  lines <- readLines(file.path(out, "structure_input.str"))
  expect_equal(length(lines), 1 + 2 * 39)
})
