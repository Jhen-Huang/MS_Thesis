# =============================================================================
# 00_Setup.R
# Install the R packages used by the analysis scripts and check that the
# dataset is in place. Run this once, with the working directory set to the
# repository root (open `sweeping-vs-imputation.Rproj` in RStudio).
# =============================================================================

required_packages <- c(
  "mice",    # Multiple imputation by chained equations
  "mipred",  # MI prediction with prediction averaging
  "pROC",    # AUC
  "MASS",    # Multivariate normal data generation (simulation)
  "dplyr",   # Data manipulation
  "tidyr",   # Reshaping
  "ggplot2"  # Figures
)

missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

# The analysis scripts read the data from this path
DATA_FILE <- file.path("Stroke", "healthcare-dataset-stroke-data.csv")

if (!file.exists(DATA_FILE)) {
  stop(
    "Dataset not found at '", DATA_FILE, "'.\n",
    "Download it from https://www.kaggle.com/datasets/fedesoriano/stroke-prediction-dataset ",
    "and place the CSV in the Stroke/ folder (see Stroke/README.md)."
  )
}
