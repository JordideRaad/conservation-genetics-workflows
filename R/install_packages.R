# =============================================================================
# install_packages.R
# =============================================================================
# Fallback installer for users who do not use renv. The recommended route is
#     Rscript -e "renv::restore()"
# which installs the exact versions in renv.lock. Otherwise run once:
#     Rscript R/install_packages.R
# Packages that are already installed are skipped. Keep this list in sync with
# the Imports field of DESCRIPTION.
#
# snpReady was archived on CRAN (2025-06-17). Version 0.9.6 is installed from
# the CRAN archive with remotes::install_version(). It is pure R (no compiler
# needed) but depends on 'rgl'; on Windows, install the rgl binary.
# =============================================================================

cran_packages <- c(
  "adegenet", "ade4", "hierfstat", "dplyr", "tidyr", "ggplot2", "patchwork",
  "scales", "readr", "pheatmap", "testthat",
  "matrixcalc", "stringr", "rgl",   # dependencies of snpReady
  "chromoMap", "htmlwidgets"   # optional (interactive SNP map)
)
archived_packages <- c(snpReady = "0.9.6")  # archived on CRAN 2025-06-17
bioc_packages <- c("impute", "SNPRelate", "gdsfmt", "DECIPHER", "Biostrings")
github_packages <- c(pophelper = "royfrancis/pophelper")  # optional

missing_pkgs <- function(pkgs) pkgs[!vapply(pkgs, requireNamespace,
                                            logical(1), quietly = TRUE)]

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
# Bioconductor first: snpReady depends on 'impute'
to_install <- missing_pkgs(bioc_packages)
if (length(to_install)) BiocManager::install(to_install, update = FALSE)

to_install <- missing_pkgs(cran_packages)
if (length(to_install)) {
  # Prefer binaries on Windows/macOS (rgl from source needs a compiler)
  install.packages(to_install,
                   type = if (.Platform$pkgType == "source") "source" else "binary")
  still_missing <- missing_pkgs(to_install)
  if (length(still_missing)) {
    message("Not installed from CRAN: ", paste(still_missing, collapse = ", "),
            ". If a package was archived, install a specific version with ",
            "remotes::install_version() or from its source repository.")
  }
}

to_install <- archived_packages[missing_pkgs(names(archived_packages))]
if (length(to_install)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  for (pkg in names(to_install)) {
    remotes::install_version(pkg, version = to_install[[pkg]],
                             upgrade = "never")
  }
}

to_install <- github_packages[missing_pkgs(names(github_packages))]
if (length(to_install)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  for (repo in to_install) remotes::install_github(repo, upgrade = "never")
}
