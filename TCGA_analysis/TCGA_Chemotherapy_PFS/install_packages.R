#!/usr/bin/env Rscript

# Function to check and install packages if needed
install_if_missing <- function(packages) {
  for (pkg in packages) {
    cat("Checking package:", pkg, "... ")
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("Installing...\n")
      tryCatch({
        install.packages(pkg, repos = "https://cloud.r-project.org", dependencies = TRUE)
        if (!requireNamespace(pkg, quietly = TRUE)) {
          cat("Failed to install package:", pkg, "\n")
        } else {
          cat("Successfully installed package:", pkg, "\n")
        }
      }, error = function(e) {
        cat("Error installing package:", pkg, "-", e$message, "\n")
      })
    } else {
      cat("Already installed.\n")
    }
  }
}

# List of required packages for the entire project
required_packages <- c(
  # Data manipulation and visualization
  "tidyverse",
  "dplyr",
  
  # Missing value handling
  "mice",
  "missForest",
  
  # Machine learning and modeling
  "caret",
  "glmnet",
  "grf",      # Generalized Random Forests for causal inference
  
  # Survival analysis
  "survival",
  "survminer",
  
  # Interpretability
  "fastshap", # For SHAP values
  "corrplot"  # For correlation plots
)

# Install missing packages
cat("Installing required packages for the Gliomas-CUMC project...\n")
install_if_missing(required_packages)

# Print confirmation message
cat("\nAll required packages have been checked and installed if needed.\n")
cat("You can now run the analysis with:\n")
cat("1. First clean the data: Rscript analyze_missing_values.R\n")
cat("2. Then run the analysis: Rscript run_analysis_with_cleaned_data.R\n")
