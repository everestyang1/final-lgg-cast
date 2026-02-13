# Function to check and install packages if needed
install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("Installing package:", pkg, "\n")
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

# List of required packages
required_packages <- c(
  "caret",        # For data splitting and preprocessing
  "tidyverse",    # For data manipulation and visualization
  "survival",     # For survival analysis
  "survminer",    # For survival plots
  "glmnet",       # For regularized regression
  "grf",          # For causal forests
  "corrplot",     # For correlation plots
  "dplyr",        # For data manipulation
  "mice",         # For multiple imputation
  "missForest",   # For random forest imputation
  "gridExtra",    # For arranging multiple plots
  "psych"         # For correlation tests
)

# Install missing packages
install_if_missing(required_packages)

# Load required libraries
library(caret)
library(tidyverse)
library(survival)
library(survminer)
library(glmnet)
library(grf)
library(corrplot)

# Try to load psych, but continue if it fails
tryCatch({
  library(psych)
}, error = function(e) {
  cat("Warning: psych package could not be loaded. Some correlation tests will not be available.\n")
})

# Try to load mice and missForest, but continue if they fail
tryCatch({
  library(mice)
}, error = function(e) {
  cat("Warning: mice package could not be loaded. Some imputation methods will not be available.\n")
})

tryCatch({
  library(missForest)
}, error = function(e) {
  cat("Warning: missForest package could not be loaded. Some imputation methods will not be available.\n")
})

# Ensure consistent contrast coding across environments for model.matrix()
options(contrasts = c("contr.treatment", "contr.poly"))
