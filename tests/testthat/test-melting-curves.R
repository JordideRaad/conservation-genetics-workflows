skip_if_not_installed("dplyr")
skip_if_not_installed("tidyr")
skip_if_not_installed("patchwork")
s <- source_script("melting_curve_species_identification.R")

test_that("column names are split into sample ID and primer set", {
  p <- s$parse_curve_column(c("SpeciesA_001_P4", "Unknown_.001._P1",
                              "SpeciesB_002_P3.1", "nounderscore",
                              "SpeciesA_001_ef", "Sample_001"))
  expect_equal(p$sample_id, c("SpeciesA_001", "Unknown_.001.", "SpeciesB_002",
                              NA, "SpeciesA_001", NA))
  # primer-set names may contain digits but must start with a letter, so a
  # trailing sample number is not mistaken for a primer set
  expect_equal(p$primer_set, c("P4", "P1", "P3", NA, "EF", NA))
})

test_that("Tm is the temperature of the maximum within the window", {
  temps <- seq(75, 90, by = 0.1)
  curve <- function(tm) exp(-(temps - tm)^2) + 0.6 * exp(-(temps - 87)^2)
  d <- data.frame(temperature = rep(temps, 2), value = c(curve(80), curve(84)),
                  column = rep(c("S1_P2", "S2_P1"), each = length(temps)),
                  sample_id = rep(c("S1", "S2"), each = length(temps)),
                  primer_set = rep(c("P2", "P1"), each = length(temps)),
                  source = "unknown")
  tm <- s$estimate_tm(d, list(P2 = c(-Inf, 82)))
  expect_equal(tm$tm[tm$column == "S1_P2"], 80)
  expect_equal(tm$tm[tm$column == "S2_P1"], 84)
  expect_false(any(tm$at_window_edge))
  tm_edge <- s$estimate_tm(d, list(P2 = c(-Inf, 79)))
  expect_true(tm_edge$at_window_edge[tm_edge$column == "S1_P2"])
})

test_that("flag patterns use regular expressions on column names", {
  expect_equal(s$flag_columns(c("RefA_008_P1", "RefA_018_P1"), "RefA_008"),
               c(TRUE, FALSE))
})

test_that("unparseable columns and unknown primer sets are reported", {
  curves <- data.frame(dataset = "f.txt",
                       column = c("A_001_P1", "nounderscore", "A_001_X"),
                       sample_id = c("A_001", NA, "A_001"),
                       primer_set = c("P1", NA, "X"), source = "species_A")
  expect_warning(rep <- s$check_columns(curves, c("P1", "P2")), "2 column")
  expect_equal(rep$status, c("ok", "unparsed column name",
                             "unknown primer set"))
})

test_that("reference curves on different temperature grids give a warning", {
  curves <- data.frame(source = "species_A", primer_set = "P1",
                       column = rep(c("a_P1", "b_P1"), each = 3),
                       temperature = c(80, 80.1, 80.2, 80.05, 80.15, 80.25))
  expect_warning(s$check_temperature_grid(curves, "species_A"),
                 "different temperature grids")
})

test_that("uMELT input files get ',' headers and are never re-processed", {
  in_dir <- file.path(tempdir(), "umelt_in")
  out_dir <- file.path(tempdir(), "umelt_out")
  unlink(c(in_dir, out_dir), recursive = TRUE)
  dir.create(in_dir)
  writeLines(c(">hap1", "ACGT", ">hap2", "ACGA"), file.path(in_dir, "x.fasta"))
  writeLines(c(",", "ACGT"), file.path(in_dir, "header_old.fasta"))
  suppressMessages(s$prepare_umelt_fasta(in_dir, out_dir))
  expect_equal(list.files(out_dir), "header_x.fasta")
  expect_equal(readLines(file.path(out_dir, "header_x.fasta")),
               c(",", "ACGT", ",", "ACGA"))
})
