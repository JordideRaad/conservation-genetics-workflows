# End-to-end run on data/example/melting_curves, checked against
# unknown_truth.csv
skip_if_not_installed("dplyr")
skip_if_not_installed("tidyr")
skip_if_not_installed("patchwork")
s <- source_script("melting_curve_species_identification.R")

cfg <- s$config
cfg$invitro_dir <- example_path("melting_curves", "in_vitro")
cfg$insilico_fasta <- example_path("melting_curves", "in_silico",
                                   "haplotypes_fragment_P1.fasta")
cfg$umelt_fasta_dir <- example_path("melting_curves", "in_silico")
cfg$umelt_output_file <- example_path("melting_curves", "umelt",
                                      "umelt_output_fragment_P1.csv")
cfg$output_dir <- fresh_output_dir("melt")
cfg$run_steps <- c("in_vitro", "umelt_prepare", "umelt_results")
utils::capture.output(res <- suppressMessages(s$main(cfg)))
truth <- utils::read.csv(example_path("melting_curves", "unknown_truth.csv"))

# Root-mean-square Tm difference of each unknown to each reference mean
tm <- res$in_vitro$tm
ref <- stats::aggregate(tm ~ source + primer_set, mean,
                        data = tm[tm$source %in% cfg$reference_sources, ])
unk <- tm[tm$source == cfg$unknown_source, ]
rmsd <- t(vapply(split(unk, unk$sample_id), function(d) {
  vapply(cfg$reference_sources, function(r) {
    x <- ref[ref$source == r, ]
    sqrt(mean((d$tm - x$tm[match(d$primer_set, x$primer_set)])^2))
  }, numeric(1))
}, numeric(length(cfg$reference_sources))))

test_that("every unknown of a reference species is closest to that species", {
  known <- truth[truth$true_source %in% cfg$reference_sources, ]
  closest <- colnames(rmsd)[apply(rmsd[known$sample_id, ], 1, which.min)]
  expect_equal(closest, known$true_source)
  expect_true(all(apply(rmsd[known$sample_id, ], 1, min) < 0.3))
})

test_that("the ambiguous unknown is about equally far from both references", {
  d <- rmsd["Unknown_007", ]
  expect_lt(max(d) / min(d), 1.5)
})

test_that("the failed run is flagged and has no real melt peak", {
  failed <- tm[tm$sample_id == "Unknown_008", ]
  expect_true(all(failed$subset == "flagged"))
  expect_true(all(failed$peak_value < 0.2))
  ok <- tm[tm$source != cfg$unknown_source, ]
  expect_true(all(ok$peak_value > 0.8))
})

test_that("uMELT-layout output is read with one Tm per haplotype", {
  expect_equal(nrow(res$umelt), 4)
  tmB <- res$umelt$tm[grepl("species_B", res$umelt$haplotype)]
  tmA <- res$umelt$tm[grepl("species_A", res$umelt$haplotype)]
  expect_gt(min(tmB), max(tmA))
})

test_that("in silico (DECIPHER) predicts a higher Tm for species_B", {
  skip_if_not_installed("DECIPHER")
  cfg2 <- cfg
  cfg2$run_steps <- "in_silico_meltdna"
  cfg2$output_dir <- fresh_output_dir("melt_insilico")
  pred <- suppressMessages(s$main(cfg2))$meltdna
  expect_gt(min(pred$tm[grepl("species_B", pred$sequence)]),
            max(pred$tm[grepl("species_A", pred$sequence)]))
})
