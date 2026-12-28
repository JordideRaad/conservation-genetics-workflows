# =============================================================================
# simulate_snp_course.R
# =============================================================================
#
# PURPOSE
#   Generate synthetic example data for every module of
#   R/snp_conservation_genetics_course.R. No real or course data are used.
#
# WHAT IS BUILT IN (data/example/snp_course/)
#   SNP files are in long format (whitespace-separated unless stated):
#   sample marker allele1 allele2, alleles as nucleotides, NA = missing.
#   Loci are unlinked; offspring receive one random allele per locus from each
#   parent.
#   Missing data: ~1% of genotypes are missing at random in every SNP file;
#   the script imputes those that remain after QC (Wright method).
#
#   captive        captive_population_genotypes.txt, captive_population_metadata.csv
#                  30 individuals in 2 breeding groups, 500 SNPs. Includes a
#                  full-sib family, 20 markers with a low call rate (removed
#                  by QC), one sample with 40% missing data (removed by QC;
#                  reported by the metadata alignment), some low-MAF markers
#                  and ~1% scattered missing genotypes (imputed).
#   identification identification_genotypes.txt
#                  25 reference individuals (REF001-REF025) and "Unknown":
#                  a second sample of REF017 with 1% genotyping errors and
#                  5% missing genotypes.
#   parentage      parentage_genotypes.txt
#                  20 candidate parents (CAND01-CAND20) and three offspring
#                  with known parents; many rare alleles (MAF filter 0.001 in
#                  the config keeps them).
#   diversity      pop1.txt ... pop4.txt
#                  25 individuals each, 300 SNPs; drift from a common
#                  ancestral pool increases from pop1 (F = 0.02) to pop4
#                  (F = 0.35, bottlenecked), so diversity decreases.
#   hwe            hwe_population.csv (";"-separated), hwe_subpopulations.csv
#                  60 individuals in 3 differentiated sub-populations
#                  (Fst = 0.15), each in Hardy-Weinberg proportions. Pooled,
#                  they show a heterozygote deficit (Wahlund effect).
#   structure_pca  wild_population_microsatellites.str
#                  STRUCTURE format, two rows per individual, a marker-name
#                  row, label and integer population columns, -9 = missing.
#                  45 individuals in 3 populations, 8 microsatellite loci.
#
#   truth.csv      the built-in answers (identity of Unknown, true parents,
#                  full sibs, drift per population, sub-population Fst).
#
# USAGE
#   From the repository root:  Rscript data-raw/simulate_snp_course.R
#   Base R only. The seed is fixed, so the output is identical on every run.
# =============================================================================

SEED    <- 20261226
OUT_DIR <- "data/example/snp_course"

set.seed(SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

write_lf <- function(df, file, sep, col_names = TRUE, quote = FALSE) {
  con <- file(file.path(OUT_DIR, file), open = "wb")
  on.exit(close(con))
  utils::write.table(df, con, sep = sep, quote = quote, row.names = FALSE,
                     col.names = col_names)
}

# --- Generic SNP machinery --------------------------------------------------------
# An individual is a 2 x n_snp matrix of allele indices (1 = ref, 2 = alt).

new_snp_panel <- function(n_snp, prefix) {
  bases <- c("A", "C", "G", "T")
  ref <- sample(bases, n_snp, replace = TRUE)
  alt <- vapply(ref, function(r) sample(setdiff(bases, r), 1), character(1))
  data.frame(marker = sprintf("%s%04d", prefix, seq_len(n_snp)),
             ref = ref, alt = unname(alt))
}

#' Population allele frequencies drifted from ancestral ones (Balding-Nichols).
drift <- function(p_anc, f) {
  if (f <= 0) return(p_anc)
  a <- (1 - f) / f
  stats::rbeta(length(p_anc), p_anc * a, (1 - p_anc) * a)
}

founder <- function(p_alt) {
  rbind(1L + stats::rbinom(length(p_alt), 1, p_alt),
        1L + stats::rbinom(length(p_alt), 1, p_alt))
}

child <- function(father, mother) {
  n <- ncol(father)
  pick <- function(parent) parent[cbind(sample(1:2, n, TRUE), seq_len(n))]
  rbind(pick(father), pick(mother))
}

#' Long-format table from a named list of individuals; `missing` is a list of
#' logical vectors (per individual) marking missing genotypes.
to_long <- function(inds, panel, missing = NULL) {
  do.call(rbind, lapply(names(inds), function(id) {
    x <- inds[[id]]
    a1 <- ifelse(x[1, ] == 1, panel$ref, panel$alt)
    a2 <- ifelse(x[2, ] == 1, panel$ref, panel$alt)
    if (!is.null(missing[[id]])) {
      a1[missing[[id]]] <- NA
      a2[missing[[id]]] <- NA
    }
    data.frame(sample = id, marker = panel$marker, allele1 = a1, allele2 = a2)
  }))
}

random_missing <- function(ids, n_snp, rate) {
  stats::setNames(lapply(ids, function(i) stats::runif(n_snp) < rate), ids)
}

truth <- list()
add_truth <- function(dataset, individual, fact, value) {
  truth[[length(truth) + 1]] <<- data.frame(dataset = dataset,
                                            individual = individual,
                                            fact = fact, value = value)
}

# --- captive ------------------------------------------------------------------------
n_snp <- 500
panel <- new_snp_panel(n_snp, "snp_c")
p_anc <- stats::rbeta(n_snp, 0.7, 0.7)
p_anc[sample(n_snp, 40)] <- stats::runif(40, 0, 0.02)     # low-MAF markers
p_grp <- list(group_1 = drift(p_anc, 0.05), group_2 = drift(p_anc, 0.05))

inds <- list()
grp <- character(0)
for (i in 1:30) {
  id <- sprintf("IND%03d", i)
  g <- if (i <= 15) "group_1" else "group_2"
  inds[[id]] <- founder(p_grp[[g]])
  grp[id] <- g
}
# Full-sib family: IND004-IND006 are offspring of IND001 x IND002
for (id in c("IND004", "IND005", "IND006")) {
  inds[[id]] <- child(inds$IND001, inds$IND002)
  add_truth("captive", id, "parents", "IND001 x IND002")
}
miss <- random_missing(names(inds), n_snp, 0.01)
low_call <- sample(n_snp, 20)
for (id in names(miss)) miss[[id]][low_call] <- stats::runif(20) < 0.25
miss$IND030 <- miss$IND030 | stats::runif(n_snp) < 0.4  # poor-quality sample
add_truth("captive", "IND030", "quality", "~40% missing; removed by QC")
write_lf(to_long(inds, panel, miss), "captive_population_genotypes.txt", " ")
write_lf(data.frame(ID = names(grp), Pop = unname(grp)),
         "captive_population_metadata.csv", ";")

# --- identification ------------------------------------------------------------------
n_snp <- 300
panel <- new_snp_panel(n_snp, "snp_i")
p <- stats::rbeta(n_snp, 0.9, 0.9)
inds <- stats::setNames(lapply(1:25, function(i) founder(p)),
                        sprintf("REF%03d", 1:25))
unknown <- inds$REF017
err <- stats::runif(n_snp) < 0.01
unknown[1, err] <- 3L - unknown[1, err]
inds$Unknown <- unknown
miss <- random_missing(names(inds), n_snp, 0.01)
miss$Unknown <- stats::runif(n_snp) < 0.05
add_truth("identification", "Unknown", "same individual as", "REF017")
write_lf(to_long(inds, panel, miss), "identification_genotypes.txt", " ")

# --- parentage --------------------------------------------------------------------------
n_snp <- 400
panel <- new_snp_panel(n_snp, "snp_p")
p <- stats::rbeta(n_snp, 0.5, 2.5)                     # many rare alleles
p[p < 0.005] <- 0.005
inds <- stats::setNames(lapply(1:20, function(i) founder(p)),
                        sprintf("CAND%02d", 1:20))
parents <- list(offspring_1 = c("CAND03", "CAND11"),
                offspring_2 = c("CAND05", "CAND14"),
                offspring_3 = c("CAND08", "CAND17"))
for (o in names(parents)) {
  inds[[o]] <- child(inds[[parents[[o]][1]]], inds[[parents[[o]][2]]])
  add_truth("parentage", o, "parents", paste(parents[[o]], collapse = " x "))
}
miss <- random_missing(names(inds), n_snp, 0.01)
write_lf(to_long(inds, panel, miss), "parentage_genotypes.txt", " ")

# --- diversity ---------------------------------------------------------------------------
n_snp <- 300
panel <- new_snp_panel(n_snp, "snp_d")
p_anc <- stats::rbeta(n_snp, 1, 1)
for (k in 1:4) {
  f <- c(0.02, 0.08, 0.18, 0.35)[k]
  pk <- drift(p_anc, f)
  inds <- stats::setNames(lapply(1:25, function(i) founder(pk)),
                          sprintf("pop%d_%02d", k, 1:25))
  miss <- random_missing(names(inds), n_snp, 0.01)
  write_lf(to_long(inds, panel, miss), sprintf("pop%d.txt", k), " ")
  add_truth("diversity", sprintf("pop%d", k), "drift F from ancestral pool", f)
}

# --- hwe --------------------------------------------------------------------------------
n_snp <- 300
panel <- new_snp_panel(n_snp, "snp_h")
p_anc <- stats::rbeta(n_snp, 1, 1)
inds <- list()
sub <- character(0)
for (k in 1:3) {
  pk <- drift(p_anc, 0.15)
  for (i in 1:20) {
    id <- sprintf("HW%02d_%02d", k, i)
    inds[[id]] <- founder(pk)
    sub[id] <- sprintf("sub_%d", k)
  }
}
miss <- random_missing(names(inds), n_snp, 0.01)
write_lf(to_long(inds, panel, miss), "hwe_population.csv", ";")
write_lf(data.frame(ID = names(sub), Pop = unname(sub)),
         "hwe_subpopulations.csv", ";")
add_truth("hwe", "sub_1, sub_2, sub_3", "Fst from ancestral pool", 0.15)

# --- structure_pca (microsatellites, STRUCTURE format) ---------------------------------
n_loc <- 8
loc_names <- sprintf("MS%02d", seq_len(n_loc))
alleles <- lapply(seq_len(n_loc), function(l) 100 + 20 * (l - 1) + 2 * (0:7))
p_anc <- lapply(seq_len(n_loc), function(l) {
  x <- stats::rgamma(8, 2)
  x / sum(x)
})
# Population frequencies: Dirichlet around the ancestral ones (concentration 6)
p_pop <- lapply(1:3, function(k) lapply(p_anc, function(pa) {
  x <- stats::rgamma(8, pa * 6) + 1e-6
  x / sum(x)
}))
rows <- list()
for (k in 1:3) {
  for (i in 1:15) {
    a <- vapply(seq_len(n_loc), function(l) {
      if (stats::runif(1) < 0.03) return(c(-9L, -9L))
      as.integer(sample(alleles[[l]], 2, replace = TRUE, prob = p_pop[[k]][[l]]))
    }, integer(2))
    rows[[length(rows) + 1]] <- data.frame(sprintf("W%d_%02d", k, i), k, a,
                                           check.names = FALSE)
  }
}
str_body <- do.call(rbind, rows)
con <- file(file.path(OUT_DIR, "wild_population_microsatellites.str"), "wb")
writeLines(paste(loc_names, collapse = " "), con)
utils::write.table(str_body, con, sep = " ", quote = FALSE, row.names = FALSE,
                   col.names = FALSE)
close(con)
add_truth("structure_pca", "W1, W2, W3", "populations", "3 (45 individuals, 8 loci)")

write_lf(do.call(rbind, truth), "truth.csv", ",", quote = TRUE)
message("Wrote SNP course example data to ", OUT_DIR)
