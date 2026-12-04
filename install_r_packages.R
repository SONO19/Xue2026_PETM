packages <- c(
  "readr", "dplyr", "tidyr", "ggplot2", "patchwork",
  "dtw", "zoo", "scales", "changepoint", "rioja", "RRatepol"
)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required R packages are already installed.")
}
