# Propensity Score Trimming Sensitivity Analysis
# This script tests different propensity score clipping thresholds to assess robustness
# Run this from within a scenario folder (e.g., TCGA_analysis/TCGA_Radiotherapy_PFS/)

# Load required libraries
library(grf)
library(survival)

# Prevent Rplots.pdf generation
suppress_pdf <- function() {
  while (dev.cur() > 1) {
    dev.off()
  }
  pdf(NULL)
}
suppress_pdf()

# Configuration - Auto-detect scenario folder
MAIN_DIR <- getwd()
SCENARIO_DIR <- NULL

# Check if we're in a scenario folder (has cleaned_data_output subfolder)
if (dir.exists(file.path(MAIN_DIR, "cleaned_data_output", "propensity_score_output"))) {
  SCENARIO_DIR <- MAIN_DIR
  cat("Running from scenario folder:", SCENARIO_DIR, "\n")
} else {
  # Look for scenario folders in TCGA_analysis and CGGA_analysis
  scenario_folders <- c(
    list.files("TCGA_analysis", full.names = TRUE, include.dirs = TRUE),
    list.files("CGGA_analysis", full.names = TRUE, include.dirs = TRUE)
  )
  
  # Filter to only folders that have propensity_score_output
  valid_scenarios <- c()
  for (folder in scenario_folders) {
    prop_dir <- file.path(folder, "cleaned_data_output", "propensity_score_output")
    if (dir.exists(prop_dir)) {
      valid_scenarios <- c(valid_scenarios, folder)
    }
  }
  
  if (length(valid_scenarios) == 0) {
    stop(paste(
      "Cannot find any scenario folders with propensity scores.\n",
      "Please either:\n",
      "1. Run this script from within a scenario folder (e.g., TCGA_analysis/TCGA_Radiotherapy_PFS/),\n",
      "2. Or ensure you've run the main analysis first to generate propensity scores."
    ))
  }
  
  cat("Found", length(valid_scenarios), "scenario(s) with propensity scores:\n")
  for (i in seq_along(valid_scenarios)) {
    cat("  ", i, ":", basename(valid_scenarios[i]), "\n")
  }
  
  # For now, run for all scenarios (can be modified to ask user)
  cat("\nRunning sensitivity analysis for all scenarios...\n\n")
  
  # Note: We'll define the analysis function below, then call it for each scenario
  # For now, just set SCENARIO_DIR to first scenario and continue
  # (The analysis code below will be executed for each scenario in the loop)
  
  # Actually, let's just process the first scenario for now to test
  # User can run from individual scenario folders for others
  cat("Note: When run from main directory, processing first scenario only.\n")
  cat("To process all scenarios, run this script from each scenario folder individually.\n\n")
  
  SCENARIO_DIR <- valid_scenarios[1]
  cat("Processing:", basename(SCENARIO_DIR), "\n\n")
}

# If we reach here, we're running in a single scenario folder
PROPENSITY_DIR <- file.path(SCENARIO_DIR, "cleaned_data_output", "propensity_score_output")
OUTPUT_DIR <- file.path(SCENARIO_DIR, "cleaned_data_output", "propensity_trimming_sensitivity")

# Create output directory
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat(rep("=", 80), "\n", sep = "")
cat("PROPENSITY SCORE TRIMMING SENSITIVITY ANALYSIS\n")
cat(rep("=", 80), "\n", sep = "")
cat("Scenario directory:", SCENARIO_DIR, "\n")
cat("Propensity scores from:", PROPENSITY_DIR, "\n")
cat("Results will be saved to:", OUTPUT_DIR, "\n\n")

# Test different trimming thresholds
# Based on Igor's code: TCGA uses 0.3, CGGA uses 0.1
# Current implementation uses 0.02
trimming_thresholds <- c(0.02, 0.05, 0.1, 0.2, 0.3)

cat("Testing trimming thresholds:", paste(trimming_thresholds, collapse = ", "), "\n\n")

# Load the preprocessed data
# We need to load the data structures that were used for causal forest analysis
# These should be available from the main analysis run

# Try to load from saved RDS files if they exist, otherwise reconstruct from CSV
load_or_reconstruct_data <- function() {
  # Check if RDS files exist (these would need to be saved in the main analysis)
  rds_path <- file.path(SCENARIO_DIR, "cleaned_data_output", "analysis_data.rds")
  
  if (file.exists(rds_path)) {
    cat("Loading data from RDS file...\n")
    data_list <- readRDS(rds_path)
    return(data_list)
  } else {
    cat("RDS file not found. Attempting to reconstruct from CSV files...\n")
    
    # Load train/test sets with propensity scores
    train_file <- file.path(PROPENSITY_DIR, "trainSet_with_scores.csv")
    test_file <- file.path(PROPENSITY_DIR, "testSet_with_scores.csv")
    
    if (!file.exists(train_file) || !file.exists(test_file)) {
      stop("Cannot find train/test sets with propensity scores. Please run the main analysis first.")
    }
    
    trainSet_with_scores <- read.csv(train_file, stringsAsFactors = FALSE)
    testSet_with_scores <- read.csv(test_file, stringsAsFactors = FALSE)
    
    # Extract propensity scores (assuming they're in a column called "W_hat")
    if (!"W_hat" %in% names(trainSet_with_scores)) {
      stop("Cannot find W_hat column in trainSet_with_scores.csv")
    }
    
    W_hat_train_original <- trainSet_with_scores$W_hat
    W_hat_test_original <- testSet_with_scores$W_hat
    
    # Identify outcome columns
    outcome_cols <- c("PFSmonths", "PFSre", "OSmonths", "OSre")
    available_outcomes <- outcome_cols[outcome_cols %in% names(trainSet_with_scores)]
    
    # Determine which outcome to use based on scenario folder name
    # Check folder name to determine if this is OS or PFS scenario
    scenario_name <- basename(SCENARIO_DIR)
    if (grepl("_OS", scenario_name)) {
      # OS scenario - prefer OS
      if ("OSmonths" %in% names(trainSet_with_scores) && "OSre" %in% names(trainSet_with_scores)) {
        times_col <- "OSmonths"
        events_col <- "OSre"
        outcome_type <- "OS"
      } else if ("PFSmonths" %in% names(trainSet_with_scores) && "PFSre" %in% names(trainSet_with_scores)) {
        times_col <- "PFSmonths"
        events_col <- "PFSre"
        outcome_type <- "PFS"
      } else {
        stop("Cannot determine outcome type from available columns")
      }
    } else if (grepl("_PFS", scenario_name)) {
      # PFS scenario - prefer PFS
      if ("PFSmonths" %in% names(trainSet_with_scores) && "PFSre" %in% names(trainSet_with_scores)) {
        times_col <- "PFSmonths"
        events_col <- "PFSre"
        outcome_type <- "PFS"
      } else if ("OSmonths" %in% names(trainSet_with_scores) && "OSre" %in% names(trainSet_with_scores)) {
        times_col <- "OSmonths"
        events_col <- "OSre"
        outcome_type <- "OS"
      } else {
        stop("Cannot determine outcome type from available columns")
      }
    } else {
      # Default: prefer OS, then PFS
      if ("OSmonths" %in% names(trainSet_with_scores) && "OSre" %in% names(trainSet_with_scores)) {
        times_col <- "OSmonths"
        events_col <- "OSre"
        outcome_type <- "OS"
      } else if ("PFSmonths" %in% names(trainSet_with_scores) && "PFSre" %in% names(trainSet_with_scores)) {
        times_col <- "PFSmonths"
        events_col <- "PFSre"
        outcome_type <- "PFS"
      } else {
        stop("Cannot determine outcome type from available columns")
      }
    }
    
    # Identify treatment column - check Chemotherapy first if the scenario
    # directory name contains "Chemotherapy", otherwise default order
    scenario_is_chemo <- grepl("Chemotherapy", SCENARIO_DIR, ignore.case = TRUE)
    if (scenario_is_chemo && "Chemotherapy" %in% names(trainSet_with_scores)) {
      treatment_col <- "Chemotherapy"
    } else if ("Radiotherapy" %in% names(trainSet_with_scores)) {
      treatment_col <- "Radiotherapy"
    } else if ("Chemotherapy" %in% names(trainSet_with_scores)) {
      treatment_col <- "Chemotherapy"
    } else {
      stop("Cannot find treatment column (Radiotherapy or Chemotherapy)")
    }
    
    # Extract data components
    trainSet_times <- trainSet_with_scores[[times_col]]
    trainSet_events <- trainSet_with_scores[[events_col]]
    trainSet_W <- trainSet_with_scores[[treatment_col]]
    
    testSet_times <- testSet_with_scores[[times_col]]
    testSet_events <- testSet_with_scores[[events_col]]
    testSet_W <- testSet_with_scores[[treatment_col]]
    
    # Extract covariates (everything except outcome, treatment, and propensity score)
    exclude_cols <- c(times_col, events_col, treatment_col, "W_hat", "Patient", "Study")
    covariate_cols <- setdiff(names(trainSet_with_scores), exclude_cols)
    
    trainSet_X <- trainSet_with_scores[, covariate_cols, drop = FALSE]
    testSet_X <- testSet_with_scores[, covariate_cols, drop = FALSE]
    
    # Convert to data frames and ensure all columns are properly converted to numeric
    # Use model.matrix for proper one-hot encoding of factors
    trainSet_X_df <- as.data.frame(trainSet_X)
    testSet_X_df <- as.data.frame(testSet_X)
    
    # Convert character columns to factors first, ensuring test set has same levels as train set
    for (col in names(trainSet_X_df)) {
      if (is.character(trainSet_X_df[[col]])) {
        trainSet_X_df[[col]] <- as.factor(trainSet_X_df[[col]])
        # Ensure test set has same factor levels as training set
        testSet_X_df[[col]] <- factor(testSet_X_df[[col]], levels = levels(trainSet_X_df[[col]]))
      } else if (is.factor(trainSet_X_df[[col]])) {
        # If already a factor, ensure test set has same levels
        testSet_X_df[[col]] <- factor(testSet_X_df[[col]], levels = levels(trainSet_X_df[[col]]))
      }
    }
    
    # Use model.matrix to properly encode factors (one-hot encoding)
    # This ensures all features are numeric
    tryCatch({
      # Create formula for model matrix
      formula_str <- paste("~", paste(names(trainSet_X_df), collapse = " + "))
      
      # Create a combined dataset to ensure consistent factor levels between train and test
      combined_df <- rbind(trainSet_X_df, testSet_X_df)
      combined_X_matrix <- model.matrix(as.formula(formula_str), data = combined_df)
      
      # Remove intercept column if present (before splitting)
      if ("(Intercept)" %in% colnames(combined_X_matrix)) {
        combined_X_matrix <- combined_X_matrix[, -which(colnames(combined_X_matrix) == "(Intercept)"), drop = FALSE]
      }
      
      # Split back into train and test
      trainSet_X <- combined_X_matrix[1:nrow(trainSet_X_df), , drop = FALSE]
      testSet_X <- combined_X_matrix[(nrow(trainSet_X_df)+1):nrow(combined_df), , drop = FALSE]
    }, error = function(e) {
      # Fallback: manual conversion
      cat("Warning: model.matrix failed, using manual conversion\n")
      trainSet_X <- as.matrix(trainSet_X_df)
      testSet_X <- as.matrix(testSet_X_df)
      
      # Convert each column to numeric
      for (j in 1:ncol(trainSet_X)) {
        if (!is.numeric(trainSet_X[, j])) {
          # Convert to numeric via factor levels
          trainSet_X[, j] <- as.numeric(as.factor(trainSet_X[, j]))
          testSet_X[, j] <- as.numeric(as.factor(testSet_X[, j]))
        } else {
          # Ensure numeric columns stay numeric
          trainSet_X[, j] <- as.numeric(trainSet_X[, j])
          testSet_X[, j] <- as.numeric(testSet_X[, j])
        }
      }
    })
    
    # Final check: ensure all columns are numeric
    if (!all(sapply(1:ncol(trainSet_X), function(j) is.numeric(trainSet_X[, j])))) {
      stop("Failed to convert all covariates to numeric")
    }
    if (!all(sapply(1:ncol(testSet_X), function(j) is.numeric(testSet_X[, j])))) {
      stop("Failed to convert all covariates to numeric")
    }
    
    return(list(
      trainSet_X = trainSet_X,
      trainSet_W = trainSet_W,
      trainSet_times = trainSet_times,
      trainSet_events = trainSet_events,
      W_hat_train_original = W_hat_train_original,
      testSet_X = testSet_X,
      testSet_W = testSet_W,
      testSet_times = testSet_times,
      testSet_events = testSet_events,
      W_hat_test_original = W_hat_test_original,
      outcome_type = outcome_type
    ))
  }
}

# Load data
data_list <- load_or_reconstruct_data()

# Extract data components
trainSet_X <- data_list$trainSet_X
trainSet_W <- data_list$trainSet_W
trainSet_times <- data_list$trainSet_times
trainSet_events <- data_list$trainSet_events
W_hat_train_original <- data_list$W_hat_train_original

testSet_X <- data_list$testSet_X
testSet_W <- data_list$testSet_W
testSet_times <- data_list$testSet_times
testSet_events <- data_list$testSet_events
W_hat_test_original <- data_list$W_hat_test_original

cat("Data loaded successfully:\n")
cat("  Training set:", nrow(trainSet_X), "observations,", ncol(trainSet_X), "covariates\n")
cat("  Test set:", nrow(testSet_X), "observations\n")
cat("  Outcome type:", data_list$outcome_type, "\n")
cat("  Original propensity score range (train):", 
    round(range(W_hat_train_original, na.rm = TRUE), 3), "\n")
cat("  Original propensity score range (test):", 
    round(range(W_hat_test_original, na.rm = TRUE), 3), "\n\n")

# Define horizons (matching Igor's analysis)
horizons <- c(12, 24, 36, 48, 60, 72, 84, 96, 120, 144, 168)
n_trees_val <- 3000  # Match Igor's setting

# Store results for all thresholds
all_results_SP <- list()
all_results_RMST <- list()

# Run analysis for each trimming threshold
for (pp in trimming_thresholds) {
  cat("\n", rep("=", 80), "\n", sep = "")
  cat("Testing trimming threshold pp =", pp, "\n")
  cat("Clipping propensity scores to [", pp, ", ", 1-pp, "]\n", sep = "")
  cat(rep("=", 80), "\n\n", sep = "")
  
  # Clip propensity scores (matching Igor's approach: pmax(pmin(ps, 1-pp), pp))
  W_hat_train_clipped <- pmax(pmin(W_hat_train_original, 1-pp), pp)
  W_hat_test_clipped <- pmax(pmin(W_hat_test_original, 1-pp), pp)
  
  cat("Clipped propensity score range (train):", 
      round(range(W_hat_train_clipped, na.rm = TRUE), 3), "\n")
  cat("Clipped propensity score range (test):", 
      round(range(W_hat_test_clipped, na.rm = TRUE), 3), "\n")
  
  # Initialize results data frames
  results_SP <- data.frame(
    Threshold = numeric(),
    Horizon = numeric(),
    ATE_Estimate = numeric(),
    ATE_StdErr = numeric(),
    Mean_Prediction = numeric(),
    Mean_SE = numeric()
  )
  
  results_RMST <- data.frame(
    Threshold = numeric(),
    Horizon = numeric(),
    ATE_Estimate = numeric(),
    ATE_StdErr = numeric(),
    Mean_Prediction = numeric(),
    Mean_SE = numeric()
  )
  
  # Run causal forest for each horizon
  for (horizon in horizons) {
    cat("  Horizon:", horizon, "months...")
    
    # Survival Probability (SP) model
    tryCatch({
      csf_model_SP <- causal_survival_forest(
        X = trainSet_X,
        Y = trainSet_times,
        W = trainSet_W,
        D = trainSet_events,
        W.hat = as.vector(W_hat_train_clipped),
        num.trees = n_trees_val,
        target = "survival.probability",
        horizon = horizon,
        seed = 123,
        num.threads = max(1, parallel::detectCores() - 2)
      )
      
      ate_train_SP <- average_treatment_effect(csf_model_SP)
      csf_pred_test_SP <- predict(csf_model_SP, testSet_X,
                                   W.hat = as.vector(W_hat_test_clipped),
                                   estimate.variance = TRUE)
      
      # Calculate test set ATE and its standard error correctly
      # ATE is the mean of predictions (correct)
      ate_test_SP <- mean(csf_pred_test_SP$predictions)
      # SE of ATE = sqrt(mean(variance_estimates) / n), not mean of individual SEs
      n_test <- length(csf_pred_test_SP$predictions)
      se_test_SP <- sqrt(mean(csf_pred_test_SP$variance.estimates) / n_test)
      
      results_SP <- rbind(results_SP, data.frame(
        Threshold = pp,
        Horizon = horizon,
        ATE_Estimate = ate_train_SP[1],
        ATE_StdErr = ate_train_SP[2],
        Mean_Prediction = ate_test_SP,
        Mean_SE = se_test_SP
      ))
      
      cat(" SP ✓")
    }, error = function(e) {
      cat(" SP ✗ (", e$message, ")", sep = "")
      results_SP <- rbind(results_SP, data.frame(
        Threshold = pp,
        Horizon = horizon,
        ATE_Estimate = NA,
        ATE_StdErr = NA,
        Mean_Prediction = NA,
        Mean_SE = NA
      ))
    })
    
    # RMST model
    tryCatch({
      csf_model_RMST <- causal_survival_forest(
        X = trainSet_X,
        Y = trainSet_times,
        W = trainSet_W,
        D = trainSet_events,
        W.hat = as.vector(W_hat_train_clipped),
        num.trees = n_trees_val,
        target = "RMST",
        horizon = horizon,
        seed = 123,
        num.threads = max(1, parallel::detectCores() - 2)
      )
      
      ate_train_RMST <- average_treatment_effect(csf_model_RMST)
      csf_pred_test_RMST <- predict(csf_model_RMST, testSet_X,
                                     W.hat = as.vector(W_hat_test_clipped),
                                     estimate.variance = TRUE)
      
      # Calculate test set ATE and its standard error correctly
      # ATE is the mean of predictions (correct)
      ate_test_RMST <- mean(csf_pred_test_RMST$predictions)
      # SE of ATE = sqrt(mean(variance_estimates) / n), not mean of individual SEs
      n_test <- length(csf_pred_test_RMST$predictions)
      se_test_RMST <- sqrt(mean(csf_pred_test_RMST$variance.estimates) / n_test)
      
      results_RMST <- rbind(results_RMST, data.frame(
        Threshold = pp,
        Horizon = horizon,
        ATE_Estimate = ate_train_RMST[1],
        ATE_StdErr = ate_train_RMST[2],
        Mean_Prediction = ate_test_RMST,
        Mean_SE = se_test_RMST
      ))
      
      cat(" RMST ✓")
    }, error = function(e) {
      cat(" RMST ✗ (", e$message, ")", sep = "")
      results_RMST <- rbind(results_RMST, data.frame(
        Threshold = pp,
        Horizon = horizon,
        ATE_Estimate = NA,
        ATE_StdErr = NA,
        Mean_Prediction = NA,
        Mean_SE = NA
      ))
    })
    
    cat("\n")
  }
  
  # Store results for this threshold
  all_results_SP[[as.character(pp)]] <- results_SP
  all_results_RMST[[as.character(pp)]] <- results_RMST
}

# Combine all results
all_results_SP_df <- do.call(rbind, all_results_SP)
all_results_RMST_df <- do.call(rbind, all_results_RMST)

# Save results
write.csv(all_results_SP_df,
          file.path(OUTPUT_DIR, "sensitivity_analysis_SP.csv"),
          row.names = FALSE)
write.csv(all_results_RMST_df,
          file.path(OUTPUT_DIR, "sensitivity_analysis_RMST.csv"),
          row.names = FALSE)

cat("\n", rep("=", 80), "\n", sep = "")
cat("SENSITIVITY ANALYSIS COMPLETE\n")
cat(rep("=", 80), "\n\n", sep = "")
cat("Results saved to:\n")
cat("  SP:", file.path(OUTPUT_DIR, "sensitivity_analysis_SP.csv"), "\n")
cat("  RMST:", file.path(OUTPUT_DIR, "sensitivity_analysis_RMST.csv"), "\n\n")

# Create summary table comparing thresholds at key horizon (60 months)
key_horizon <- 60
cat("Summary at", key_horizon, "month horizon:\n")
cat(rep("-", 80), "\n")

summary_SP <- all_results_SP_df[all_results_SP_df$Horizon == key_horizon, ]
summary_RMST <- all_results_RMST_df[all_results_RMST_df$Horizon == key_horizon, ]

cat("\nSurvival Probability (SP) Results:\n")
print(summary_SP[, c("Threshold", "ATE_Estimate", "ATE_StdErr")])

cat("\nRMST Results:\n")
print(summary_RMST[, c("Threshold", "ATE_Estimate", "ATE_StdErr")])

# Save summary
write.csv(summary_SP,
          file.path(OUTPUT_DIR, "summary_SP_60months.csv"),
          row.names = FALSE)
write.csv(summary_RMST,
          file.path(OUTPUT_DIR, "summary_RMST_60months.csv"),
          row.names = FALSE)

cat("\nSummary tables saved to:\n")
cat("  SP:", file.path(OUTPUT_DIR, "summary_SP_60months.csv"), "\n")
cat("  RMST:", file.path(OUTPUT_DIR, "summary_RMST_60months.csv"), "\n\n")

cat("Analysis complete!\n")

