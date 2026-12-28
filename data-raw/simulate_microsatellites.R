# =============================================================================
# simulate_microsatellites.R
# =============================================================================
#
# PURPOSE
#   Generate the synthetic microsatellite example data for
#   R/microsatellite_summary_statistics.R. No real data are used.
#
# WHAT IS BUILT IN
#   - 3 populations x 20 diploid individuals (IND001 ... IND060), 10 loci
#     (Loc01 ... Loc10) with 5-10 alleles each. Allele sizes follow the repeat
#     unit of the locus (di- or tetranucleotide), e.g. "152/156".
#   - Population structure: population allele frequencies are drawn around
#     shared ancestral frequencies (multi-allele Balding-Nichols model).
#     pop_1 and pop_2 are close (Fst = 0.02); pop_3 is differentiated
#     (Fst = 0.15) and separates on the PCA.
#   - Inbreeding: in pop_2 each genotype is homozygous identical-by-descent
#     with probability 0.25 (Fis = 0.25), so Ho < Hs there. pop_1 and pop_3
#     are in Hardy-Weinberg proportions (Fis = 0).
#   - Leading-zero allele codes: Loc03 has alleles 090-108 (e.g. "098/102"),
#     which must be read as text to keep the zero.
#   - About 5% missing genotypes, coded as a mix of "NA" and "0/0".
#   The input is valid: the script's validation passes. Tests that need an
#   invalid file (e.g. a half-missing "152/0") build it themselves.
#
# OUTPUT (data/example/microsatellites/)
#   genotypes.csv              ";"-separated: sample_ID;Pop;Loc01;...;Loc10
#   simulation_parameters.csv  target Fst and Fis per population
#
# USAGE
#   From the repository root:  Rscript data-raw/simulate_microsatellites.R
#   Base R only. The seed is fixed, so the output is identical on every run.
# =============================================================================

SEED      <- 20261223
OUT_DIR   <- "data/example/microsatellites"
N_PER_POP <- 20
MISS_RATE <- 0.05
params <- data.frame(population = c("pop_1", "pop_2", "pop_3"),
                     fst_target = c(0.02, 0.02, 0.15),
                     fis_target = c(0, 0.25, 0))

set.seed(SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

write_lf <- function(df, path, sep) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  utils::write.table(df, con, sep = sep, quote = FALSE, row.names = FALSE)
}

rdirichlet <- function(alpha) {
  x <- stats::rgamma(length(alpha), shape = alpha)
  x / sum(x)
}

# --- Loci: repeat unit, smallest allele, number of alleles ----------------------
loci <- data.frame(
  locus  = sprintf("Loc%02d", 1:10),
  unit   = c(2, 4, 2, 2, 4, 2, 4, 2, 2, 4),
  start  = c(152, 201, 90, 118, 236, 174, 305, 140, 260, 188),
  n_all  = c(6, 8, 10, 5, 7, 9, 6, 8, 7, 10)
)

# --- Genotypes -------------------------------------------------------------------
pops <- rep(params$population, each = N_PER_POP)
ids <- sprintf("IND%03d", seq_along(pops))
geno <- data.frame(sample_ID = ids, Pop = pops)

for (i in seq_len(nrow(loci))) {
  alleles <- loci$start[i] + loci$unit[i] * (seq_len(loci$n_all[i]) - 1)
  # Ancestral frequencies, kept away from zero so most alleles are seen
  p_anc <- rdirichlet(rep(2, length(alleles)))
  g <- character(length(pops))
  for (k in seq_len(nrow(params))) {
    fst <- params$fst_target[k]
    p_pop <- rdirichlet(pmax(p_anc * (1 - fst) / fst, 1e-3))
    members <- which(pops == params$population[k])
    for (j in members) {
      a1 <- sample(alleles, 1, prob = p_pop)
      ibd <- stats::runif(1) < params$fis_target[k]
      a2 <- if (ibd) a1 else sample(alleles, 1, prob = p_pop)
      a <- sort(c(a1, a2))
      g[j] <- sprintf("%03d/%03d", a[1], a[2])
    }
  }
  geno[[loci$locus[i]]] <- g
}

# --- Missing data: ~5%, half "NA" and half "0/0" ---------------------------------
locus_cols <- loci$locus
for (col in locus_cols) {
  miss <- stats::runif(nrow(geno)) < MISS_RATE
  geno[[col]][miss] <- ifelse(stats::runif(sum(miss)) < 0.5, "NA", "0/0")
}

write_lf(geno, file.path(OUT_DIR, "genotypes.csv"), sep = ";")
write_lf(params, file.path(OUT_DIR, "simulation_parameters.csv"), sep = ",")

n_miss <- sum(as.matrix(geno[locus_cols]) %in% c("NA", "0/0"))
message(sprintf("Wrote %d individuals x %d loci to %s (%.1f%% missing)",
                nrow(geno), length(locus_cols), file.path(OUT_DIR, "genotypes.csv"),
                100 * n_miss / (nrow(geno) * length(locus_cols))))
