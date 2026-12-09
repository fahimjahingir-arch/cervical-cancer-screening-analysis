# Installs the R packages R/analysis.R needs. Run once:  Rscript scripts/setup_r.R
# The analysis was originally produced on R 4.3.3 with ggplot2 3.4.4 and re-verified on
# R 4.6.1 with ggplot2 4.0.3; see REPRODUCIBILITY.md for the one statistic that differs.
needed <- c("ggplot2", "systemfonts")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required R packages are already installed: ", paste(needed, collapse = ", "))
}
