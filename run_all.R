# Full, authorized analysis from the repository root. To reuse existing
# bootstrap results instead, follow the recovery instructions in README.md.
if (identical(Sys.getenv("HSI_CATEGORICAL_CHECK_ONLY"), "1")) {
  stop("Unset HSI_CATEGORICAL_CHECK_ONLY before a full run.", call. = FALSE)
}
hsi_scripts <- file.path("analysis", c(
  "00_setup.R", "01_prepare_data.R", "02_descriptive_tables.R",
  "03_cluster_bootstrap.R", "04_model_helpers.R", "05_models.R",
  "06_figure2.R", "07_subgroups.R", "08_review_order.R", "09_diagnostics.R"
))
stopifnot(all(file.exists(c(hsi_scripts, "checks/check_reported_counts.R"))))
for (hsi_step in hsi_scripts) {
  message("Running ", hsi_step)
  source(hsi_step)
}
source("checks/check_reported_counts.R")
writeLines(capture.output(sessionInfo()), file.path(derived_dir, "sessionInfo_run.txt"))
message("Analysis complete. Review the checks and diagnostics locally.")
