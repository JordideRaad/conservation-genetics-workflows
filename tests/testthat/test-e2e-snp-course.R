# End-to-end run of all modules on data/example/snp_course, checked against
# truth.csv
skip_if_not_installed("snpReady")
skip_if_not_installed("adegenet")
s <- source_script("snp_conservation_genetics_course.R")

cfg <- s$config
cfg$data_dir <- example_path("snp_course")
cfg$output_dir <- fresh_output_dir("snp_course")
utils::capture.output(res <- suppressMessages(s$main(cfg)))
truth <- utils::read.csv(example_path("snp_course", "truth.csv"))

test_that("identification: the Unknown sample matches its true individual", {
  expected <- truth$value[truth$dataset == "identification"]
  r <- res$identification$ranking
  expect_equal(r$individual[1], expected)
  expect_gt(r$relationship[1], 0.6)
  expect_lt(r$relationship[2], 0.2)
})

test_that("parentage: the true parents rank in the top 2 for each offspring", {
  t <- truth[truth$dataset == "parentage", ]
  r <- res$parentage$rankings
  for (i in seq_len(nrow(t))) {
    parents <- strsplit(t$value[i], " x ")[[1]]
    top2 <- r$individual[r$focal == t$individual[i] & r$rank <= 2]
    expect_setequal(top2, parents)
  }
})

test_that("captive: QC removes the poor sample and full sibs are related", {
  G <- res$captive$G
  expect_false("IND030" %in% rownames(G))
  expect_false(anyNA(res$captive$M))
  sibs <- c("IND004", "IND005", "IND006")
  sib_values <- G[sibs, sibs][upper.tri(diag(3))]
  expect_true(all(sib_values > 0.2))
  expect_lt(stats::median(G[upper.tri(G)]), 0.05)
})

test_that("diversity: additive variance decreases with drift (pop1 -> pop4)", {
  va <- vapply(res$diversity, function(v) v["Va", 1], numeric(1))
  expect_equal(names(va), paste0("pop", 1:4))
  expect_true(all(diff(va) < 0))
})

test_that("HWE: pooled sample shows a Wahlund excess, sub-populations do not", {
  sm <- res$hwe$summary
  whole <- sm[sm$group == "whole", ]
  subs <- sm[sm$group != "whole", ]
  expect_gt(whole$n_p_below_alpha, 2 * whole$expected_by_chance)
  expect_true(all(subs$n_p_below_alpha < 1.5 * subs$expected_by_chance))
  expect_true(all(subs$n_tested < subs$n_markers))   # monomorphic not tested
})

test_that("HWE: DAPC assigns individuals to their sub-population", {
  expect_gte(mean(res$hwe$dapc$assign == res$hwe$dapc$grp), 0.9)
})

test_that("structure_pca: reads 45 individuals in 3 populations", {
  gi <- res$structure_pca$genind
  expect_equal(adegenet::nInd(gi), 45)
  expect_equal(adegenet::nPop(gi), 3)
})
