# =============================================================================
# simulate_ddrad.R
# =============================================================================
#
# PURPOSE
#   Generate the synthetic ddRAD example data for
#   R/ddrad_pca_kinship_structure.R. No real data are used.
#
# WHAT IS BUILT IN
#   - 40 diploid VCF samples (IND001.calmd ... IND040.calmd) in 3 breeding
#     pools, 5 chromosomes (CM000001.1 ... CM000005.1, 20 Mb each) and ~3,000
#     biallelic SNPs.
#   - Mild pool differentiation: pool allele frequencies are drawn around a
#     shared ancestral frequency (Balding-Nichols model, Fst = 0.05), so the
#     pools separate on the PCA.
#   - LD blocks: about a third of the SNPs sit in short blocks (2-5 SNPs within
#     a few kb) whose alleles copy the block's lead SNP on the same haplotype
#     (95%), so LD pruning has something to remove.
#   - A pedigree in which offspring inherit one recombined gamete from each
#     parent (one crossover per chromosome per meiosis), so every KING class
#     appears:
#       duplicate     IND040 is a re-sequenced copy of IND007 (0.5% errors)
#       first degree  parent-offspring and full sibs (family in pool_1)
#       second degree half sibs (pool_2) and grandparent-grandchild
#       third degree  first cousins (children of two full sibs)
#   - About 0.5% missing genotypes at random.
#   - Sample-selection edge cases in sample_metadata.csv: IND039 is in the
#     VCF but not in the metadata; IND041 is in the metadata but not in the
#     VCF.
#
# OUTPUT (data/example/ddrad/)
#   populations.snps.vcf       VCF 4.2, GT only
#   sample_metadata.csv        ";"-separated: sample_id;Pool
#   truth_relationships.csv    every built-in related pair with the expected
#                              kinship coefficient and KING degree
#
# USAGE
#   From the repository root:  Rscript data-raw/simulate_ddrad.R
#   Base R only. The seed is fixed, so the output is identical on every run.
# =============================================================================

SEED      <- 20261222
OUT_DIR   <- "data/example/ddrad"
N_CHR     <- 5
CHR_LEN   <- 20e6
N_LOCI    <- 2200          # independent loci; LD blocks add extra SNPs
FST       <- 0.05
MISS_RATE <- 0.005
DUP_ERROR <- 0.005

set.seed(SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Write a data frame with LF line endings on every platform
write_lf <- function(df, path, sep) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  utils::write.table(df, con, sep = sep, quote = FALSE, row.names = FALSE)
}

# --- SNP map with LD blocks ---------------------------------------------------
# Each locus is a single SNP or the lead SNP of a block of 2-5 SNPs.
chr_of_locus <- sort(sample(seq_len(N_CHR), N_LOCI, replace = TRUE))
pos_of_locus <- unlist(lapply(seq_len(N_CHR), function(chr) {
  sort(sample.int(CHR_LEN - 10000, sum(chr_of_locus == chr)))
}))
block_size <- ifelse(runif(N_LOCI) < 0.15, sample(2:5, N_LOCI, TRUE), 1L)

snps <- do.call(rbind, lapply(seq_len(N_LOCI), function(i) {
  n <- block_size[i]
  offs <- if (n == 1) 0 else c(0, sort(sample(50:5000, n - 1)))
  data.frame(chr = chr_of_locus[i], pos = pos_of_locus[i] + offs,
             locus = i, lead = c(TRUE, rep(FALSE, n - 1)))
}))
snps <- snps[order(snps$chr, snps$pos), ]
snps <- snps[!duplicated(snps[, c("chr", "pos")]), ]
n_snp <- nrow(snps)

# --- Allele frequencies (ancestral and per pool) -------------------------------
pools <- c("pool_1", "pool_2", "pool_3")
p_anc <- pmin(pmax(rbeta(n_snp, 0.8, 0.8), 0.05), 0.95)
a <- (1 - FST) / FST
p_pool <- sapply(pools, function(k) rbeta(n_snp, p_anc * a, (1 - p_anc) * a))

# --- Haplotypes -----------------------------------------------------------------
# A haplotype is a 0/1 vector over SNPs (1 = ALT). Within a block, non-lead SNPs
# copy the lead SNP's allele with probability 0.95.
lead_index <- match(snps$locus, snps$locus[snps$lead])
lead_row <- which(snps$lead)[lead_index]
founder_haplotype <- function(pool) {
  h <- rbinom(n_snp, 1, p_pool[, pool])
  copy <- !snps$lead & runif(n_snp) < 0.95
  h[copy] <- h[lead_row[copy]]
  h
}
new_founder <- function(pool) {
  list(h1 = founder_haplotype(pool), h2 = founder_haplotype(pool))
}
# A gamete: one crossover per chromosome between the parent's two haplotypes.
gamete <- function(parent) {
  g <- integer(n_snp)
  for (chr in seq_len(N_CHR)) {
    idx <- which(snps$chr == chr)
    cross <- runif(1, 0, CHR_LEN)
    first <- if (runif(1) < 0.5) parent$h1 else parent$h2
    second <- if (identical(first, parent$h1)) parent$h2 else parent$h1
    g[idx] <- ifelse(snps$pos[idx] < cross, first[idx], second[idx])
  }
  g
}
offspring <- function(father, mother) {
  list(h1 = gamete(father), h2 = gamete(mother))
}

# --- Pedigree ---------------------------------------------------------------------
ind <- list()
pool_of <- character(0)
add <- function(id, x, pool) {
  ind[[id]] <<- x
  pool_of[id] <<- pool
}

# pool_1: family with three full sibs, their offspring (first cousins)
add("IND001", new_founder("pool_1"), "pool_1")             # sire
add("IND002", new_founder("pool_1"), "pool_1")             # dam
for (id in c("IND003", "IND004", "IND005")) {
  add(id, offspring(ind$IND001, ind$IND002), "pool_1")     # full sibs
}
add("IND006", new_founder("pool_1"), "pool_1")             # mate of IND003
add("IND007", new_founder("pool_1"), "pool_1")             # mate of IND004
add("IND008", offspring(ind$IND003, ind$IND006), "pool_1") # cousin 1
add("IND009", offspring(ind$IND004, ind$IND007), "pool_1") # cousin 2
for (i in 10:14) add(sprintf("IND%03d", i), new_founder("pool_1"), "pool_1")

# pool_2: one sire with two dams -> half sibs
add("IND015", new_founder("pool_2"), "pool_2")             # sire
add("IND016", new_founder("pool_2"), "pool_2")             # dam 1
add("IND017", new_founder("pool_2"), "pool_2")             # dam 2
add("IND018", offspring(ind$IND015, ind$IND016), "pool_2")
add("IND019", offspring(ind$IND015, ind$IND017), "pool_2")
for (i in 20:27) add(sprintf("IND%03d", i), new_founder("pool_2"), "pool_2")

# pool_3: unrelated founders
for (i in 28:39) add(sprintf("IND%03d", i), new_founder("pool_3"), "pool_3")

# IND040: duplicate (re-sequenced) sample of IND007, with genotyping errors
dup <- ind$IND007
flip <- runif(n_snp) < DUP_ERROR
dup$h1[flip] <- 1L - dup$h1[flip]
add("IND040", dup, "pool_1")

ids <- names(ind)
stopifnot(length(ids) == 40)

# --- Genotype matrix (SNPs x samples) and VCF ------------------------------------
gt_matrix <- sapply(ind, function(x) {
  a1 <- x$h1
  a2 <- x$h2
  gt <- paste0(a1, "/", a2)
  gt[gt == "1/0"] <- "0/1"
  gt
})
gt_matrix[runif(length(gt_matrix)) < MISS_RATE] <- "./."

# Drop SNPs that are monomorphic in the sample (Stacks would not call them)
alt_count <- rowSums(sapply(ind, function(x) x$h1 + x$h2))
keep <- alt_count > 0 & alt_count < 2 * length(ids)
snps <- snps[keep, ]
gt_matrix <- gt_matrix[keep, ]

chr_names <- sprintf("CM%06d.1", seq_len(N_CHR))
bases <- c("A", "C", "G", "T")
ref <- sample(bases, nrow(snps), replace = TRUE)
alt <- vapply(ref, function(r) sample(setdiff(bases, r), 1), character(1))

header <- c(
  "##fileformat=VCFv4.2",
  "##source=simulate_ddrad.R (synthetic data, conservation-genetics-workflows)",
  sprintf("##contig=<ID=%s,length=%d>", chr_names, as.integer(CHR_LEN)),
  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
  paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", paste0(ids, ".calmd")), collapse = "\t")
)
body <- paste(chr_names[snps$chr], snps$pos,
              paste0(chr_names[snps$chr], "_", snps$pos), ref, alt,
              ".", "PASS", ".", "GT",
              apply(gt_matrix, 1, paste, collapse = "\t"), sep = "\t")
vcf_path <- file.path(OUT_DIR, "populations.snps.vcf")
con <- file(vcf_path, open = "wb")   # LF line endings on every platform
writeLines(c(header, body), con)
close(con)

# --- Metadata (with selection edge cases) ----------------------------------------
meta_ids <- c(setdiff(ids, "IND039"), "IND041")
meta <- data.frame(sample_id = meta_ids,
                   Pool = c(pool_of[setdiff(ids, "IND039")], "pool_3"))
write_lf(meta, file.path(OUT_DIR, "sample_metadata.csv"), sep = ";")

# --- Truth table -------------------------------------------------------------------
truth <- data.frame(
  ID1 = c("IND007", "IND001", "IND001", "IND001", "IND002", "IND002", "IND002",
          "IND003", "IND003", "IND004", "IND003", "IND004", "IND006", "IND007",
          "IND015", "IND015", "IND016", "IND017", "IND018",
          "IND001", "IND001", "IND002", "IND002", "IND004", "IND005", "IND003",
          "IND005", "IND008"),
  ID2 = c("IND040", "IND003", "IND004", "IND005", "IND003", "IND004", "IND005",
          "IND004", "IND005", "IND005", "IND008", "IND009", "IND008", "IND009",
          "IND018", "IND019", "IND018", "IND019", "IND019",
          "IND008", "IND009", "IND008", "IND009", "IND008", "IND008", "IND009",
          "IND009", "IND009"),
  relationship = c("duplicate", rep("parent-offspring", 6),
                   rep("full sibs", 3), rep("parent-offspring", 4),
                   rep("parent-offspring", 4), "half sibs",
                   rep("grandparent-grandchild", 4),
                   rep("avuncular", 4), "first cousins")
)
expected <- c("duplicate" = 0.5, "parent-offspring" = 0.25, "full sibs" = 0.25,
              "half sibs" = 0.125, "grandparent-grandchild" = 0.125,
              "avuncular" = 0.125, "first cousins" = 0.0625)
degree <- c("duplicate" = "duplicate / MZ twin",
            "parent-offspring" = "first degree", "full sibs" = "first degree",
            "half sibs" = "second degree",
            "grandparent-grandchild" = "second degree",
            "avuncular" = "second degree", "first cousins" = "third degree")
truth$expected_kinship <- unname(expected[truth$relationship])
truth$expected_degree <- unname(degree[truth$relationship])
# IND040 is a copy of IND007, so it shares IND007's relatives
dup_rows <- truth[(truth$ID1 == "IND007" | truth$ID2 == "IND007") &
                    truth$relationship != "duplicate", ]
dup_rows$ID1[dup_rows$ID1 == "IND007"] <- "IND040"
dup_rows$ID2[dup_rows$ID2 == "IND007"] <- "IND040"
truth <- rbind(truth, dup_rows)
write_lf(truth, file.path(OUT_DIR, "truth_relationships.csv"), sep = ",")

message(sprintf("Wrote %d SNPs x %d samples to %s (%.0f kB)", nrow(snps),
                length(ids), vcf_path, file.size(vcf_path) / 1024))
message("Related pairs in truth table: ", nrow(truth))
