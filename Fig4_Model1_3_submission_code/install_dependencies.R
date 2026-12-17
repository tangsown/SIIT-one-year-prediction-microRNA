# Run explicitly if the required CRAN packages are not already installed.
required <- c("ggplot2", "pROC", "rms", "riskRegression", "rmda", "regplot",
              "patchwork", "openxlsx")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
# No private R libraries, GitHub credentials, or machine-specific paths are used.
# The threshold figure uses an explicit Wilson-interval implementation to avoid
# dependence on the non-CRAN runway package. See README for the distinction.

