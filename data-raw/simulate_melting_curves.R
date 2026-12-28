# =============================================================================
# simulate_melting_curves.R
# =============================================================================
#
# PURPOSE
#   Generate synthetic melt-curve exports, haplotype sequences and a uMELT-style
#   prediction file for R/melting_curve_species_identification.R. No real data
#   are used.
#
# WHAT IS BUILT IN
#   In vitro (data/example/melting_curves/in_vitro/)
#     -dF/dT curves on a 0.1 °C grid (70-95 °C), tab-separated, decimal comma,
#     one column per <sample>_<primerset> for primer sets P1, P2, P3 and P4.
#     Each curve is a Gaussian-like melt peak on a sloping background with
#     noise; Tm varies a little between samples (SD 0.1 °C).
#       melting_curves_species_A.txt        6 reference samples of species_A
#       melting_curves_species_B.txt        6 reference samples of species_B
#       melting_curves_other_species.txt    one sample each of species_C and
#                                           species_D (source = sample name)
#       melting_curves_unknown.txt          8 unknown samples:
#         Unknown_001-003  species_A
#         Unknown_004-006  species_B
#         Unknown_007      ambiguous (Tm midway between A and B)
#         Unknown_008      failed run (flat curve, noise only)
#     Primer set P2 has a small primer-dimer peak near 87 °C, which is why the
#     script restricts the D Tm search to < 82 °C (config$tm_windows).
#     Reference Tm values are in reference_tm.csv; the true identity of each
#     unknown is in unknown_truth.csv.
#   In silico (data/example/melting_curves/in_silico/)
#     haplotypes_fragment_P1.fasta: 180 bp random sequences; two haplotypes per
#     species differing by 1 SNP, species differing by 6 SNPs (A/T in
#     species_A, G/C in species_B, so species_B has the higher predicted Tm).
#   uMELT (data/example/melting_curves/umelt/)
#     umelt_output_fragment_P1.csv: a file in the layout of uMELT batch output
#     (title line, Temperature, per-sequence helicity and -dF/dT columns and a
#     trailing empty column). The curves are SIMULATED from GC content, not
#     produced by uMELT; the title line says so.
#
# USAGE
#   From the repository root:  Rscript data-raw/simulate_melting_curves.R
#   Base R only. The seed is fixed, so the output is identical on every run.
# =============================================================================

SEED    <- 20261225
OUT_DIR <- "data/example/melting_curves"
TEMPS   <- round(seq(70, 95, by = 0.1), 1)
PRIMERS <- c("P1", "P2", "P3", "P4")

set.seed(SEED)
for (d in c("in_vitro", "in_silico", "umelt")) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

write_lf <- function(df, path, sep, dec = ".") {
  con <- file(path, open = "wb")
  on.exit(close(con))
  utils::write.table(df, con, sep = sep, dec = dec, quote = FALSE,
                     row.names = FALSE)
}

# --- Reference melting temperatures per species x primer set ----------------
ref_tm <- rbind(
  species_A = c(P1 = 83.2, P2 = 80.1, P3 = 84.6, P4 = 85.3),
  species_B = c(P1 = 84.4, P2 = 79.0, P3 = 83.5, P4 = 86.4),
  species_C = c(P1 = 82.1, P2 = 81.0, P3 = 85.8, P4 = 84.2),
  species_D = c(P1 = 85.5, P2 = 78.2, P3 = 82.6, P4 = 87.1)
)

#' One -dF/dT curve: Gaussian melt peak + sloping background + noise.
melt_curve <- function(tm, primer, height = stats::runif(1, 1.0, 1.4),
                       failed = FALSE) {
  background <- 0.15 * exp(-(TEMPS - 70) / 8)
  noise <- stats::rnorm(length(TEMPS), 0, 0.01)
  if (failed) return(round(background * 0.3 + noise, 4))
  peak <- height * exp(-(TEMPS - tm)^2 / (2 * 0.6^2))
  dimer <- if (primer == "P2") 0.35 * exp(-(TEMPS - 87)^2 / (2 * 0.8^2)) else 0
  round(peak + dimer + background + noise, 4)
}

#' Curves for several samples of one species; columns <sample>_<primer>.
species_curves <- function(sample_ids, tm_by_primer, failed = FALSE) {
  cols <- list()
  for (s in sample_ids) {
    for (p in PRIMERS) {
      tm <- tm_by_primer[[p]] + stats::rnorm(1, 0, 0.1)
      cols[[paste0(s, "_", p)]] <- melt_curve(tm, p, failed = failed)
    }
  }
  data.frame(Temperature = TEMPS, cols, check.names = FALSE)
}

write_export <- function(df, file) {
  write_lf(df, file.path(OUT_DIR, "in_vitro", file), sep = "\t", dec = ",")
}

write_export(species_curves(sprintf("SpeciesA_%03d", 1:6), ref_tm["species_A", ]),
             "melting_curves_species_A.txt")
write_export(species_curves(sprintf("SpeciesB_%03d", 1:6), ref_tm["species_B", ]),
             "melting_curves_species_B.txt")
other <- cbind(species_curves("species_C", ref_tm["species_C", ]),
               species_curves("species_D", ref_tm["species_D", ])[, -1])
write_export(other, "melting_curves_other_species.txt")

truth <- data.frame(sample_id = sprintf("Unknown_%03d", 1:8),
                    true_source = c(rep("species_A", 3), rep("species_B", 3),
                                    "ambiguous", "failed run"))
midway <- (ref_tm["species_A", ] + ref_tm["species_B", ]) / 2
unknown <- lapply(seq_len(nrow(truth)), function(i) {
  src <- truth$true_source[i]
  tm <- switch(src, ambiguous = midway, "failed run" = midway, ref_tm[src, ])
  species_curves(truth$sample_id[i], tm, failed = src == "failed run")[, -1]
})
write_export(data.frame(Temperature = TEMPS, do.call(cbind, unknown),
                        check.names = FALSE),
             "melting_curves_unknown.txt")

ref_tm_long <- data.frame(species = rep(rownames(ref_tm), each = length(PRIMERS)),
                          primer_set = rep(PRIMERS, nrow(ref_tm)),
                          tm = as.vector(t(ref_tm)))
write_lf(ref_tm_long, file.path(OUT_DIR, "reference_tm.csv"), sep = ",")
write_lf(truth, file.path(OUT_DIR, "unknown_truth.csv"), sep = ",")

# --- In silico: haplotype sequences ------------------------------------------
bases <- c("A", "C", "G", "T")
base_seq <- sample(bases, 180, replace = TRUE)
mutate_at <- function(x, pos) {
  x[pos] <- ifelse(x[pos] %in% c("G", "C"), sample(c("A", "T"), length(pos), TRUE),
                   sample(c("G", "C"), length(pos), TRUE))
  x
}
# A vs B differences: 6 A/T sites in species_A that are G/C in species_B, so
# species_B has the higher predicted Tm
species_sites <- sort(sample(intersect(10:150, which(base_seq %in% c("A", "T"))), 6))
seq_A1 <- base_seq
seq_A2 <- mutate_at(seq_A1, sample(setdiff(10:150, species_sites), 1))
seq_B1 <- mutate_at(seq_A1, species_sites)
seq_B2 <- mutate_at(seq_B1, sample(setdiff(10:150, species_sites), 1))
haps <- list(species_A_hap1 = seq_A1, species_A_hap2 = seq_A2,
             species_B_hap1 = seq_B1, species_B_hap2 = seq_B2)
fasta <- unlist(lapply(names(haps), function(h) {
  c(paste0(">", h), paste(haps[[h]], collapse = ""))
}))
con <- file(file.path(OUT_DIR, "in_silico", "haplotypes_fragment_P1.fasta"), "wb")
writeLines(fasta, con)
close(con)

# --- uMELT-style output (simulated from GC content) ---------------------------
# Tm by a simple salt-adjusted GC formula; helicity is logistic in temperature.
umelt_temps <- round(seq(65, 95, by = 0.2), 1)
umelt <- data.frame(Temperature = umelt_temps)
for (h in names(haps)) {
  gc <- 100 * mean(haps[[h]] %in% c("G", "C"))
  tm <- 81.5 + 16.6 * log10(0.05) + 0.41 * gc - 675 / length(haps[[h]]) + 10
  helicity <- 1 / (1 + exp((umelt_temps - tm) / 0.5))
  deriv <- c(0, -diff(helicity)) / 0.2
  umelt[[paste0(h, ": Helicity")]] <- round(helicity, 5)
  umelt[[paste0(h, ": -dF/dT")]] <- round(deriv / max(deriv), 5)
}
umelt[[" "]] <- ""
con <- file(file.path(OUT_DIR, "umelt", "umelt_output_fragment_P1.csv"), "wb")
writeLines("SIMULATED uMELT-style output (synthetic example data; not produced by uMELT)",
           con)
utils::write.table(umelt, con, sep = ",", quote = FALSE, row.names = FALSE)
close(con)

message("Wrote melt-curve exports, FASTA and uMELT-style file to ", OUT_DIR)
