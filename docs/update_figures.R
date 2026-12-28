# =============================================================================
# docs/update_figures.R
# =============================================================================
# Copies the key figures used in the documentation from results/ to
# docs/figures/. Run every workflow on the example data first, then, from the
# repository root:
#     Rscript docs/update_figures.R
# =============================================================================

figures <- c(
  "ddrad_pca.png"                    = "results/ddrad/fig_pca.png",
  "ddrad_king_ibs0_vs_kinship.png"   = "results/ddrad/fig_king_ibs0_vs_kinship.png",
  "microsat_ho_vs_hs.png"            = "results/microsatellite_summary/fig_ho_vs_hs_by_population.png",
  "microsat_pca.png"                 = "results/microsatellite_summary/fig_pca.png",
  "freezer_temperature.png"          = "results/freezer_temperature/fig_temperature_over_time.png",
  "melt_unknown_vs_reference.png"    = "results/melting_curves/fig_main_unknown_vs_reference.png",
  "melt_insilico_derivative.png"     = "results/melting_curves/insilico_derivative_curves.png",
  "snp_course_parentage_heatmap.png" = "results/snp_course/parentage/offspring_1_heatmap.png",
  "snp_course_pid_cumulative.png"    = "results/snp_course/captive/pid_cumulative.png"
)

missing <- figures[!file.exists(figures)]
if (length(missing) > 0) {
  stop("Not found (run the workflows first): ",
       paste(missing, collapse = ", "), call. = FALSE)
}
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)
ok <- file.copy(figures, file.path("docs/figures", names(figures)),
                overwrite = TRUE)
message("Copied ", sum(ok), " figure(s) to docs/figures/")
