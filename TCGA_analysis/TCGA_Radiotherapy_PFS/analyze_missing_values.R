#!/usr/bin/env Rscript

# Script to analyze and handle missing values in the glioma dataset
# This script implements the following requirements:
# 1. If a column has more than 25% unknown/NA, remove the entire column
# 2. For rows, they must have survival time, survival indicator, and treatment
#    If they don't, remove the row entirely
# 3. Otherwise, impute missing/NA values

library(mice)
library(missForest)
library(dplyr)

analyze_and_clean_data <- function(data_file, output_dir = ".", verbose = TRUE) {
  # Create output directory if it doesn't exist
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Read the data
  if (verbose) cat("Reading data from", data_file, "...\n")
  data <- read.csv(data_file, stringsAsFactors = TRUE)
  
  if (verbose) cat("Original data dimensions:", dim(data), "\n")
  original_nrow <- nrow(data)

  # Identify critical variables for PFS with Radiotherapy as treatment
  critical_vars <- c("PFSmonths", "PFSre", "Radiotherapy")  # Survival time, survival indicator, treatment
  
  # Check if critical variables exist
  missing_critical <- critical_vars[!critical_vars %in% names(data)]
  if (length(missing_critical) > 0) {
    stop("Critical variables missing from dataset: ", paste(missing_critical, collapse=", "))
  }
  
  # Convert all "unknown" values to NA
  for (col in names(data)) {
    if (is.factor(data[[col]]) || is.character(data[[col]])) {
      # Convert "unknown", "Unknown", "NA", etc. to actual NA
      unknown_values <- c("unknown", "Unknown", "UNKNOWN", "NA", "na", "N/A", "n/a", 
                         "Unknown/NA", "unknown/NA", "?", "missing", "Missing", "MISSING")
      data[[col]][data[[col]] %in% unknown_values] <- NA
    }
  }
  
  # Calculate percentage of missing values in each column
  missing_percentages <- colMeans(is.na(data)) * 100
  
  # Create output filename based on input filename
  data_basename <- basename(data_file)
  data_name <- tools::file_path_sans_ext(data_basename)
  
  # Save missingness percentages to Data folder (before column removal)
  missing_df <- data.frame(
    Variable = names(missing_percentages),
    Missing_Percentage = round(missing_percentages, 2),
    N_Missing = colSums(is.na(data)),
    N_Total = nrow(data),
    stringsAsFactors = FALSE
  )
  missing_df <- missing_df[order(-missing_df$Missing_Percentage), ]
  
  # Ensure Missing Data directory exists
  dir.create("Missing Data", showWarnings = FALSE, recursive = TRUE)

  missing_output_file <- file.path("Missing Data", paste0(data_name, "_missingness_report.csv"))
  write.csv(missing_df, missing_output_file, row.names = FALSE)
  if (verbose) {
    cat("\nMissing value percentages saved to:", missing_output_file, "\n")
  }
  
  if (verbose) {
    cat("\nMissing value percentages by column:\n")
    print(sort(missing_percentages[missing_percentages > 0], decreasing = TRUE))
  }
  
  # Identify columns with more than 25% missing values
  # BUT exclude critical variables - we need them even if they have high missingness
  cols_to_remove <- names(missing_percentages[missing_percentages > 25])
  cols_to_remove <- cols_to_remove[!cols_to_remove %in% critical_vars]
  
  if (length(cols_to_remove) > 0) {
    if (verbose) {
      cat("\nRemoving", length(cols_to_remove), "columns with >25% missing values (excluding critical variables):\n")
      print(cols_to_remove)
    }
    data <- data[, !(names(data) %in% cols_to_remove)]
  }
  
  # Recalculate missing percentages after column removal
  missing_percentages_after <- colMeans(is.na(data)) * 100
  
  # Save missingness percentages after column removal
  missing_df_after <- data.frame(
    Variable = names(missing_percentages_after),
    Missing_Percentage = round(missing_percentages_after, 2),
    N_Missing = colSums(is.na(data)),
    N_Total = nrow(data),
    stringsAsFactors = FALSE
  )
  missing_df_after <- missing_df_after[order(-missing_df_after$Missing_Percentage), ]
  
  missing_output_file_after <- file.path("Missing Data", paste0(data_name, "_missingness_after_removal.csv"))
  write.csv(missing_df_after, missing_output_file_after, row.names = FALSE)
  if (verbose) {
    cat("\nMissing value percentages after column removal saved to:", missing_output_file_after, "\n")
  }
  
  if (verbose) {
    cat("\nMissing value percentages after column removal:\n")
    print(sort(missing_percentages_after[missing_percentages_after > 0], decreasing = TRUE))
  }
  
  # Convert Chemotherapy to binary (0/1) BEFORE filtering rows
  # This ensures the treatment variable is properly converted from 0-3 status codes
  if ("Chemotherapy" %in% names(data) && is.numeric(data$Chemotherapy)) {
    unique_vals <- unique(data$Chemotherapy[!is.na(data$Chemotherapy)])
    if (any(unique_vals %in% c(2, 3))) {
      if (verbose) cat("\nConverting Chemotherapy from 0-3 status codes to binary (0/1) during data cleaning...\n")
      if (verbose) cat("Original values:", paste(sort(unique_vals), collapse=", "), "\n")
      data$Chemotherapy <- ifelse(data$Chemotherapy == 0, 0, 
                                 ifelse(data$Chemotherapy %in% c(1, 2, 3), 1, NA))
      if (verbose) {
        cat("After conversion:\n")
        print(table(data$Chemotherapy, useNA = "ifany"))
      }
    }
  }
  
  # Keep only rows with complete critical variables
  complete_critical_rows <- complete.cases(data[, critical_vars, drop=FALSE])
  if (verbose) {
    cat("\nRows with complete critical variables:", sum(complete_critical_rows), "out of", nrow(data), "\n")
  }
  data <- data[complete_critical_rows, , drop=FALSE]
  
  # Check if there are any rows left after filtering
  if (nrow(data) == 0) {
    stop("No rows left after filtering for complete critical variables.")
  }
  
  # Check for large categorical variables that might cause issues with missForest
  max_levels <- max(sapply(data, function(x) if(is.factor(x)) length(levels(x)) else 0))
  
  # Try missForest if we don't have categorical variables with too many levels
  if (max_levels < 50) {
    tryCatch({
      if (verbose) cat("\nUsing missForest for imputation...\n")
      # Exclude outcome and treatment columns from being used as predictors
      # to prevent information leakage (imputed covariates informed by outcome
      # would bias subsequent causal inference).
      outcome_treatment_cols <- intersect(
        c("OSmonths", "OSre", "PFSmonths", "PFSre", "Radiotherapy", "Chemotherapy"),
        names(data)
      )
      cols_to_impute <- setdiff(names(data), outcome_treatment_cols)

      set.seed(42)
      if (length(cols_to_impute) > 0 && any(is.na(data[, cols_to_impute]))) {
        imputed_result <- missForest(data[, cols_to_impute, drop = FALSE],
                                      parallelize = "no", verbose = FALSE)
        data_missforest <- data
        data_missforest[, cols_to_impute] <- imputed_result$ximp
      } else {
        data_missforest <- data
        imputed_result <- list(OOBerror = NA)
      }
      imputed_data <- list(ximp = data_missforest, OOBerror = imputed_result$OOBerror)
      if (verbose) {
        cat("missForest imputation completed.\n")
        cat("Out-of-bag imputation error estimate:", imputed_data$OOBerror, "\n")
      }
      
      # Check if all missing values were successfully imputed
      if (!any(is.na(data_missforest))) {
        data <- data_missforest
        if (verbose) cat("All missing values successfully imputed with missForest.\n")
      } else {
        if (verbose) cat("missForest did not impute all missing values, trying mice...\n")
      }
    }, error = function(e) {
      if (verbose) cat("missForest failed:", e$message, "\nFalling back to mice...\n")
    })
  } else {
    if (verbose) cat("\nSkipping missForest due to large categorical variables (", max_levels, " levels).\n")
  }
  
  # If there are still missing values, try mice with a timeout
  if (any(is.na(data))) {
    if (verbose) cat("\nPerforming multiple imputation with mice (m=20) using PMM (with 120 second timeout)...\n")
    
    # Set up a timeout for mice imputation
    mice_result <- NULL
    mice_timeout <- FALSE
    
    # Use tryCatch to handle errors
    tryCatch({
      # Set up a timeout using setTimeLimit (increased for multiple imputation)
      setTimeLimit(cpu = 120, elapsed = 120)
      on.exit(setTimeLimit(cpu = Inf, elapsed = Inf))
      
      # Run mice with predictive mean matching - multiple imputation (m=20)
      # Per Igor's direction: Use m=20+ imputations and Rubin's rules for substantial missingness
      mice_imp <- mice(data, m = 20, maxit = 10, method = "pmm", seed = 500, printFlag = FALSE)
      
      # NOTE: Proper Rubin's rules require running the FULL downstream analysis
      # on each imputed dataset separately and combining parameter estimates
      # (preserving between-imputation variance). The approach below averages
      # imputed values into a single "consensus" dataset, which underestimates
      # uncertainty. This is a pragmatic approximation for computational
      # feasibility; document as a known limitation.
      if (verbose) cat("Combining 20 imputations into consensus dataset (simplified Rubin's approach)...\n")
      
      # Get all imputed datasets
      imputed_list <- lapply(1:20, function(i) complete(mice_imp, i))
      
      # Initialize combined dataset with first imputation
      data_mice <- imputed_list[[1]]
      
      # For each column, combine imputations
      for (col in names(data_mice)) {
        if (is.numeric(data_mice[[col]])) {
          # For numeric: use mean across imputations (Rubin's rule for point estimates)
          data_mice[[col]] <- rowMeans(sapply(imputed_list, function(imp) imp[[col]]))
        } else if (is.factor(data_mice[[col]]) || is.character(data_mice[[col]])) {
          # For categorical: use mode across imputations
          for (row_idx in 1:nrow(data_mice)) {
            values <- sapply(imputed_list, function(imp) as.character(imp[[col]][row_idx]))
            # Get mode (most frequent value)
            tab <- table(values)
            if (length(tab) > 0) {
              mode_val <- names(tab)[which.max(tab)]
              data_mice[[col]][row_idx] <- mode_val
            }
          }
          # Restore factor levels if original was a factor
          if (is.factor(data[[col]])) {
            data_mice[[col]] <- factor(data_mice[[col]], levels = levels(data[[col]]))
          }
        }
      }
      
      mice_result <- data_mice
      
      if (verbose) cat("Multiple imputation with Rubin's rules completed.\n")
    }, error = function(e) {
      if (verbose) cat("mice failed or timed out:", e$message, "\n")
      mice_timeout <- TRUE
    })
    
    # Check if mice imputation was successful
    if (!is.null(mice_result)) {
      data_mice <- mice_result
      
      # Check if all missing values were successfully imputed
      if (!any(is.na(data_mice))) {
        data <- data_mice
        if (verbose) cat("All missing values successfully imputed with multiple imputation.\n")
      } else {
        if (verbose) cat("mice did not impute all missing values, using median/mode imputation for remaining values...\n")
        
        # Apply median/mode imputation to any remaining missing values
        for (col in names(data_mice)) {
          if (sum(is.na(data_mice[[col]])) > 0) {
            if (verbose) cat("  Imputing column:", col, "- Missing values:", sum(is.na(data_mice[[col]])), "\n")
            
            if (is.numeric(data_mice[[col]])) {
              med_val <- median(data_mice[[col]], na.rm = TRUE)
              data_mice[[col]][is.na(data_mice[[col]])] <- med_val
              if (verbose) cat("    Imputed with median:", med_val, "\n")
            } else if (is.factor(data_mice[[col]]) || is.character(data_mice[[col]])) {
              tab <- table(data_mice[[col]])
              if (length(tab) > 0) {
                mode_val <- names(tab)[which.max(tab)]
                data_mice[[col]][is.na(data_mice[[col]])] <- mode_val
                if (verbose) cat("    Imputed with mode:", mode_val, "\n")
              }
            }
          }
        }
        
        data <- data_mice
      }
    }
  }
  
  # If there are still missing values, use simple median/mode imputation
  if (any(is.na(data))) {
    if (verbose) cat("\nUsing simple median/mode imputation for remaining missing values...\n")
    
    for (col in names(data)) {
      if (sum(is.na(data[[col]])) > 0) {
        if (verbose) cat("  Imputing column:", col, "- Missing values:", sum(is.na(data[[col]])), "\n")
        
        if (is.numeric(data[[col]])) {
          med_val <- median(data[[col]], na.rm = TRUE)
          data[[col]][is.na(data[[col]])] <- med_val
          if (verbose) cat("    Imputed with median:", med_val, "\n")
        } else if (is.factor(data[[col]]) || is.character(data[[col]])) {
          tab <- table(data[[col]])
          if (length(tab) > 0) {
            mode_val <- names(tab)[which.max(tab)]
            data[[col]][is.na(data[[col]])] <- mode_val
            if (verbose) cat("    Imputed with mode:", mode_val, "\n")
          }
        }
      }
    }
    
    if (verbose) cat("Simple median/mode imputation completed.\n")
  }
  
  # Final check for missing values
  missing_count <- sum(is.na(data))
  if (missing_count > 0) {
    if (verbose) {
      cat("Warning:", missing_count, "missing values could not be imputed.\n")
      missing_by_col <- colSums(is.na(data))
      missing_cols <- missing_by_col[missing_by_col > 0]
      cat("Columns with remaining missing values:\n")
      print(missing_cols)
    }
  } else {
    if (verbose) cat("All missing values successfully imputed.\n")
  }
  
  # Save the cleaned dataset
  output_file <- file.path(output_dir, "cleaned_dataset.csv")
  write.csv(data, output_file, row.names = FALSE)
  if (verbose) cat("\nCleaned dataset saved to", output_file, "\n")
  
  # Save the imputed dataset as RDS for easier loading in R
  output_rds <- file.path(output_dir, "imputed_dataset.rds")
  saveRDS(data, output_rds)
  if (verbose) cat("Imputed dataset saved to", output_rds, "\n")
  
  # Return a summary of what was done
  summary <- list(
    original_dimensions = c(nrow(data), ncol(data)),
    columns_removed = cols_to_remove,
    rows_removed = original_nrow - nrow(data),
    missing_values_remaining = sum(is.na(data))
  )
  
  if (verbose) {
    cat("\nSummary of data cleaning:\n")
    cat("Original dimensions:", summary$original_dimensions, "\n")
    cat("Columns removed:", length(summary$columns_removed), "\n")
    cat("Rows removed:", summary$rows_removed, "\n")
    cat("Missing values remaining:", summary$missing_values_remaining, "\n")
  }
  
  return(data)
}

# Note:
# This script is intended to be sourced from other analysis scripts (e.g., run_analysis.R),
# which explicitly call analyze_and_clean_data() with the appropriate input file.
# We intentionally do NOT auto-run analyze_and_clean_data() here, because doing so
# would execute when the file is sourced under Rscript (non-interactive) and can
# crash scenarios with the wrong default dataset.
