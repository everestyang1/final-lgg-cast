# Causal forests implementation for glioma analysis

# Note: Using convert_to_numeric function from data_preparation.R
# This function is defined in data_preparation.R

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Open a null PDF device to absorb plotting output.
  pdf(NULL)
}

# Function to calculate E-value from risk ratio
# E-value quantifies the minimum strength of association an unmeasured confounder
# would need to have with both treatment and outcome to explain away the observed effect
# Formula from VanderWeele & Ding (2017): E = RR + sqrt(RR * (RR - 1)) for RR >= 1
calculate_evalue <- function(rr) {
  # Handle edge cases
  if (is.na(rr) || !is.finite(rr) || rr <= 0) {
    return(NA)
  }
  
  # For RR >= 1: E-value = RR + sqrt(RR * (RR - 1))
  # For RR < 1: Calculate for 1/RR (since E-value is symmetric)
  if (rr >= 1) {
    evalue <- rr + sqrt(rr * (rr - 1))
  } else {
    # For RR < 1, calculate E-value for 1/RR
    rr_inv <- 1 / rr
    evalue <- rr_inv + sqrt(rr_inv * (rr_inv - 1))
  }
  
  return(evalue)
}

# Function to convert RMST ATE to approximate risk ratio
# Uses baseline RMST from control group predictions
convert_rmst_to_risk_ratio <- function(ate_rmst, baseline_rmst) {
  if (is.na(ate_rmst) || is.na(baseline_rmst) || baseline_rmst <= 0) {
    return(NA)
  }
  # Risk ratio = (baseline + ATE) / baseline = 1 + ATE/baseline
  rr <- 1 + (ate_rmst / baseline_rmst)
  return(rr)
}

# Function to convert SP ATE to approximate risk ratio (for death)
# Uses baseline survival probability from control group predictions
convert_sp_to_risk_ratio <- function(ate_sp, baseline_sp) {
  if (is.na(ate_sp) || is.na(baseline_sp) || baseline_sp <= 0 || baseline_sp >= 1) {
    return(NA)
  }
  # For survival probability: ATE is increase in survival
  # Risk of death = 1 - survival probability
  # Risk ratio for death = (1 - (baseline_sp + ate_sp)) / (1 - baseline_sp)
  death_risk_control <- 1 - baseline_sp
  death_risk_treatment <- 1 - (baseline_sp + ate_sp)
  
  # Ensure valid probabilities
  if (death_risk_control <= 0 || death_risk_treatment <= 0) {
    return(NA)
  }
  
  rr_death <- death_risk_treatment / death_risk_control
  return(rr_death)
}

# Function to plot distribution of treatment effects
plot_effects_distribution <- function(model_results, target_type, horizon) {
  # Prevent Rplots.pdf generation
  suppress_pdf()
  
  # Create a basic histogram of the predictions
  hist(model_results$predictions, 
       main = paste("Distribution of", target_type, "Effects at Horizon", horizon),
       xlab = paste("Treatment Effect (", target_type, ")"),
       col = "lightblue",
       border = "white")
  
  # Add a vertical line for the ATE
  abline(v = model_results$ate[1], col = "red", lwd = 2)
  
  # Add text annotation for ATE
  text(x = model_results$ate[1], 
       y = par("usr")[4] * 0.9, 
       labels = paste("ATE =", round(model_results$ate[1], 3)),
       pos = 4,
       col = "red")
  
  # Close the device to prevent too many open devices
  while (dev.cur() > 1) {
    dev.off()
  }
}

implement_causal_forests <- function(m_trainSet_X, m_trainSet_W, m_trainSet_times, m_trainSet_events,
                                     m_testSet_X, m_testSet_W, m_testSet_times, m_testSet_events,
                                     m_W_hat_train_adj2, m_W_hat_test_adj2,
                                     m_overlap_weights_train = NULL, m_overlap_weights_test = NULL,
                                     n_trees_val = 5000,
                                     horizons = seq(12, 120, by=12),
                                     output_dir = ".",
                                     verbose = TRUE,
                                     # NOTE: detectCores() is machine-dependent; for strict cross-platform
                                     # reproducibility set num_threads = 1.  The default trades a small
                                     # amount of floating-point non-determinism for faster execution.
                                     num_threads = max(1, parallel::detectCores() - 2)) {
  
  # ============================================================================
  # IMPLEMENTING IGOR'S DIRECTIONS: Use Overlap Weights
  # ============================================================================
  # Per Igor's email (Nov 6, 2025): Use overlap weights in causal_survival_forest
  # via sample.weights parameter to focus on regions with better overlap
  # ============================================================================
  
  if (verbose) {
    cat("\n🔧 Parallel processing: using", num_threads, "threads (of", parallel::detectCores(), "available)\n")
  }

  if (verbose && !is.null(m_overlap_weights_train)) {
    cat("\n📊 USING OVERLAP WEIGHTS (Igor's Direction)\n")
    cat("============================================\n")
    cat("Overlap weights provided - will use sample.weights parameter\n")
    cat("Train weights: mean =", round(mean(m_overlap_weights_train), 4), 
        ", range = [", round(min(m_overlap_weights_train), 4), ",", 
        round(max(m_overlap_weights_train), 4), "]\n")
    if (!is.null(m_overlap_weights_test)) {
      cat("Test weights: mean =", round(mean(m_overlap_weights_test), 4), 
          ", range = [", round(min(m_overlap_weights_test), 4), ",", 
          round(max(m_overlap_weights_test), 4), "]\n")
    }
  } else if (verbose) {
    cat("\n⚠️  No overlap weights provided - using unweighted analysis\n")
  }
  
  # Input validation
  if (!is.matrix(m_trainSet_X) || !is.matrix(m_testSet_X)) {
    cat("Error: m_trainSet_X and m_testSet_X must be matrices\n")
    cat("m_trainSet_X is", class(m_trainSet_X), "with dimensions", dim(m_trainSet_X), "\n")
    cat("m_testSet_X is", class(m_testSet_X), "with dimensions", dim(m_testSet_X), "\n")
    stop("m_trainSet_X and m_testSet_X must be matrices")
  }
  
  # Check column types if verbose
  if (verbose) {
    cat("Column types before conversion:\n")
    for (col in 1:ncol(m_trainSet_X)) {
      cat("Column", col, ":", class(m_trainSet_X[,col]), "\n")
    }
  }
    
  # Convert non-numeric features to numeric
  cat("Converting non-numeric features to numeric for causal forest...\n")
  
  # Check if inputs are already matrices and numeric
  if (!is.matrix(m_trainSet_X) || !all(apply(m_trainSet_X, 2, is.numeric))) {
    # If m_trainSet_X is a data frame, convert it to numeric matrix
    if (is.data.frame(m_trainSet_X)) {
      if (verbose) cat("Converting training set features from data frame to numeric matrix...\n")
      
      # Check for factor columns and convert them properly
      factor_cols <- sapply(m_trainSet_X, is.factor)
      if (any(factor_cols)) {
        if (verbose) cat("Converting", sum(factor_cols), "factor columns to numeric using model.matrix...\n")
        
        # Create a formula for model.matrix that includes all columns
        formula_str <- paste("~", paste(names(m_trainSet_X), collapse = " + "))
        
        # Use model.matrix to convert factors to dummy variables
        tryCatch({
          mm <- model.matrix(as.formula(formula_str), data = m_trainSet_X)
          # Remove the intercept column if it exists
          if (colnames(mm)[1] == "(Intercept)") {
            mm <- mm[, -1, drop = FALSE]
          }
          m_trainSet_X <- mm
          if (verbose) cat("Model matrix created with dimensions:", dim(m_trainSet_X), "\n")
        }, error = function(e) {
          cat("Error in model.matrix:", e$message, "\n")
          cat("Falling back to manual conversion...\n")
          
          # Manual conversion of each column
          result <- matrix(0, nrow = nrow(m_trainSet_X), ncol = 0)
          
          for (col_name in names(m_trainSet_X)) {
            col <- m_trainSet_X[[col_name]]
            if (is.factor(col)) {
              # Create dummy variables for factor
              dummies <- model.matrix(~ col - 1)
              result <- cbind(result, dummies)
            } else if (is.numeric(col)) {
              # For numeric columns, just add them directly
              result <- cbind(result, col)
              colnames(result)[ncol(result)] <- col_name
            } else {
              # For other types, convert to numeric
              result <- cbind(result, as.numeric(col))
              colnames(result)[ncol(result)] <- col_name
            }
          }
          
          m_trainSet_X <- result
          if (verbose) cat("Manual conversion completed with dimensions:", dim(m_trainSet_X), "\n")
        })
      } else {
        # If no factor columns, just convert to matrix
        m_trainSet_X <- as.matrix(m_trainSet_X)
      }
    } else {
      # If it's already a matrix but not numeric, convert to numeric
      if (verbose) cat("Converting training set feature matrix to numeric...\n")
      
      # Check for NA values before conversion
      na_count_before <- sum(is.na(m_trainSet_X))
      if (verbose) cat("NA values before conversion:", na_count_before, "\n")
      
      # Convert to numeric safely, preserving column names
      saved_colnames <- colnames(m_trainSet_X)
      m_trainSet_X_numeric <- matrix(0, nrow = nrow(m_trainSet_X), ncol = ncol(m_trainSet_X))
      for (j in 1:ncol(m_trainSet_X)) {
        m_trainSet_X_numeric[, j] <- as.numeric(m_trainSet_X[, j])
      }
      colnames(m_trainSet_X_numeric) <- saved_colnames
      m_trainSet_X <- m_trainSet_X_numeric
      
      # Check for NA values after conversion
      na_count_after <- sum(is.na(m_trainSet_X))
      if (verbose) cat("NA values after conversion:", na_count_after, "\n")
      
      # If NAs were introduced, impute them with column means
      if (na_count_after > na_count_before) {
        if (verbose) cat("Imputing", na_count_after - na_count_before, "NAs introduced during conversion...\n")
        for (j in 1:ncol(m_trainSet_X)) {
          if (any(is.na(m_trainSet_X[, j]))) {
            col_mean <- mean(m_trainSet_X[, j], na.rm = TRUE)
            if (is.na(col_mean)) col_mean <- 0  # In case all values are NA
            m_trainSet_X[is.na(m_trainSet_X[, j]), j] <- col_mean
          }
        }
      }
    }
    if (verbose) cat("Training set features converted to numeric matrix with dimensions:", dim(m_trainSet_X), "\n")
  }
  
  # Do the same for test set
  if (!is.matrix(m_testSet_X) || !all(apply(m_testSet_X, 2, is.numeric))) {
    # If m_testSet_X is a data frame, convert it to numeric matrix
    if (is.data.frame(m_testSet_X)) {
      if (verbose) cat("Converting test set features from data frame to numeric matrix...\n")
      
      # Check for factor columns and convert them properly
      factor_cols <- sapply(m_testSet_X, is.factor)
      if (any(factor_cols)) {
        if (verbose) cat("Converting", sum(factor_cols), "factor columns to numeric using model.matrix...\n")
        
        # Create a formula for model.matrix that includes all columns
        formula_str <- paste("~", paste(names(m_testSet_X), collapse = " + "))
        
        # Use model.matrix to convert factors to dummy variables
        tryCatch({
          mm <- model.matrix(as.formula(formula_str), data = m_testSet_X)
          # Remove the intercept column if it exists
          if (colnames(mm)[1] == "(Intercept)") {
            mm <- mm[, -1, drop = FALSE]
          }
          m_testSet_X <- mm
          if (verbose) cat("Model matrix created with dimensions:", dim(m_testSet_X), "\n")
        }, error = function(e) {
          cat("Error in model.matrix:", e$message, "\n")
          cat("Falling back to manual conversion...\n")
          
          # Manual conversion of each column
          result <- matrix(0, nrow = nrow(m_testSet_X), ncol = 0)
          
          for (col_name in names(m_testSet_X)) {
            col <- m_testSet_X[[col_name]]
            if (is.factor(col)) {
              # Create dummy variables for factor
              dummies <- model.matrix(~ col - 1)
              result <- cbind(result, dummies)
            } else if (is.numeric(col)) {
              # For numeric columns, just add them directly
              result <- cbind(result, col)
              colnames(result)[ncol(result)] <- col_name
            } else {
              # For other types, convert to numeric
              result <- cbind(result, as.numeric(col))
              colnames(result)[ncol(result)] <- col_name
            }
          }
          
          m_testSet_X <- result
          if (verbose) cat("Manual conversion completed with dimensions:", dim(m_testSet_X), "\n")
        })
      } else {
        # If no factor columns, just convert to matrix
        m_testSet_X <- as.matrix(m_testSet_X)
      }
    } else {
      # If it's already a matrix but not numeric, convert to numeric
      if (verbose) cat("Converting test set feature matrix to numeric...\n")
      
      # Check for NA values before conversion
      na_count_before <- sum(is.na(m_testSet_X))
      if (verbose) cat("NA values before conversion:", na_count_before, "\n")
      
      # Convert to numeric safely, preserving column names
      saved_colnames_test <- colnames(m_testSet_X)
      m_testSet_X_numeric <- matrix(0, nrow = nrow(m_testSet_X), ncol = ncol(m_testSet_X))
      for (j in 1:ncol(m_testSet_X)) {
        m_testSet_X_numeric[, j] <- as.numeric(m_testSet_X[, j])
      }
      colnames(m_testSet_X_numeric) <- saved_colnames_test
      m_testSet_X <- m_testSet_X_numeric
      
      # Check for NA values after conversion
      na_count_after <- sum(is.na(m_testSet_X))
      if (verbose) cat("NA values after conversion:", na_count_after, "\n")
      
      # If NAs were introduced, impute them with column means
      if (na_count_after > na_count_before) {
        if (verbose) cat("Imputing", na_count_after - na_count_before, "NAs introduced during conversion...\n")
        for (j in 1:ncol(m_testSet_X)) {
          if (any(is.na(m_testSet_X[, j]))) {
            col_mean <- mean(m_testSet_X[, j], na.rm = TRUE)
            if (is.na(col_mean)) col_mean <- 0  # In case all values are NA
            m_testSet_X[is.na(m_testSet_X[, j]), j] <- col_mean
          }
        }
      }
    }
    if (verbose) cat("Test set features converted to numeric matrix with dimensions:", dim(m_testSet_X), "\n")
  }
  
  # Verify that we have matrices and handle NA values
  if (verbose) {
    cat("m_trainSet_X is matrix:", is.matrix(m_trainSet_X), "\n")
    cat("m_testSet_X is matrix:", is.matrix(m_testSet_X), "\n")
    
    cat("Checking for NA values...\n")
    na_count_X <- sum(is.na(m_trainSet_X))
    na_count_W <- sum(is.na(m_trainSet_W))
    na_count_times <- sum(is.na(m_trainSet_times))
    na_count_events <- sum(is.na(m_trainSet_events))
    na_count_W_hat <- sum(is.na(m_W_hat_train_adj2))
    
    cat("NA values in X:", na_count_X, "\n")
    cat("NA values in W:", na_count_W, "\n")
    cat("NA values in times:", na_count_times, "\n")
    cat("NA values in events:", na_count_events, "\n")
    cat("NA values in W_hat:", na_count_W_hat, "\n")
    
    cat("Checking each vector individually for NAs...\n")
    cat("m_trainSet_W has NAs:", any(is.na(m_trainSet_W)), "\n")
    cat("m_trainSet_times has NAs:", any(is.na(m_trainSet_times)), "\n")
    cat("m_trainSet_events has NAs:", any(is.na(m_trainSet_events)), "\n")
    cat("m_W_hat_train_adj2 has NAs:", any(is.na(m_W_hat_train_adj2)), "\n")
  }
  
  # Create a logical vector indicating complete cases
  valid_idx <- complete.cases(m_trainSet_X)
  
  # Check if other vectors are not NULL before checking for NAs
  if (!is.null(m_trainSet_W)) {
    valid_idx <- valid_idx & !is.na(m_trainSet_W)
  } else {
    cat("Warning: m_trainSet_W is NULL\n")
    m_trainSet_W <- rep(0, nrow(m_trainSet_X))
  }
  
  if (!is.null(m_trainSet_times)) {
    valid_idx <- valid_idx & !is.na(m_trainSet_times)
  } else {
    cat("Warning: m_trainSet_times is NULL\n")
    m_trainSet_times <- rep(0, nrow(m_trainSet_X))
  }
  
  if (!is.null(m_trainSet_events)) {
    valid_idx <- valid_idx & !is.na(m_trainSet_events)
  } else {
    cat("Warning: m_trainSet_events is NULL\n")
    m_trainSet_events <- rep(0, nrow(m_trainSet_X))
  }
  
  if (!is.null(m_W_hat_train_adj2)) {
    valid_idx <- valid_idx & !is.na(m_W_hat_train_adj2)
  } else {
    cat("Warning: m_W_hat_train_adj2 is NULL\n")
    # If W_hat is NULL, use a default value of 0.5 (no propensity information)
    m_W_hat_train_adj2 <- rep(0.5, nrow(m_trainSet_X))
  }
  
  if (verbose) {
    cat("Number of complete cases:", sum(valid_idx), "out of", length(valid_idx), "\n")
  }
  
  # Filter out rows with NA values
  m_trainSet_X <- m_trainSet_X[valid_idx, ]
  m_trainSet_W <- as.numeric(m_trainSet_W[valid_idx])
  m_trainSet_times <- as.numeric(m_trainSet_times[valid_idx])
  m_trainSet_events <- as.numeric(m_trainSet_events[valid_idx])
  m_W_hat_train_adj2 <- as.numeric(m_W_hat_train_adj2[valid_idx])

  # Filter overlap weights by the same valid_idx to keep alignment
  if (!is.null(m_overlap_weights_train)) {
    m_overlap_weights_train <- as.numeric(m_overlap_weights_train[valid_idx])
  }

  # Verify dimensions after NA removal
  if (verbose) {
    cat("After removing NAs - X dimensions:", nrow(m_trainSet_X), "rows,", ncol(m_trainSet_X), "columns\n")
    cat("After removing NAs - W length:", length(m_trainSet_W), "\n")
    cat("After removing NAs - times length:", length(m_trainSet_times), "\n")
    cat("After removing NAs - events length:", length(m_trainSet_events), "\n")
    cat("After removing NAs - W_hat length:", length(m_W_hat_train_adj2), "\n")
  }

  # Verify all inputs have the same number of rows
  if (length(m_trainSet_W) != nrow(m_trainSet_X) ||
      length(m_trainSet_times) != nrow(m_trainSet_X) ||
      length(m_trainSet_events) != nrow(m_trainSet_X) ||
      length(m_W_hat_train_adj2) != nrow(m_trainSet_X)) {
    stop("Input dimensions don't match after NA removal")
  }

  # Ensure all inputs are matrices/vectors
  m_trainSet_W <- as.numeric(m_trainSet_W)
  m_trainSet_times <- as.numeric(m_trainSet_times)
  m_trainSet_events <- as.numeric(m_trainSet_events)
  m_W_hat_train_adj2 <- as.numeric(m_W_hat_train_adj2)
  
  # Do the same for test set
  if (verbose) {
    cat("Checking for NA values in test set...\n")
    na_count_X_test <- sum(is.na(m_testSet_X))
    na_count_W_test <- sum(is.na(m_testSet_W))
    na_count_times_test <- sum(is.na(m_testSet_times))
    na_count_events_test <- sum(is.na(m_testSet_events))
    na_count_W_hat_test <- sum(is.na(m_W_hat_test_adj2))
    
    cat("NA values in test X:", na_count_X_test, "\n")
    cat("NA values in test W:", na_count_W_test, "\n")
    cat("NA values in test times:", na_count_times_test, "\n")
    cat("NA values in test events:", na_count_events_test, "\n")
    cat("NA values in test W_hat:", na_count_W_hat_test, "\n")
  }
  
  # Create a logical vector indicating complete cases for test set
  valid_idx_test <- complete.cases(m_testSet_X)
  
  # Check if other vectors are not NULL before checking for NAs
  if (!is.null(m_testSet_W)) {
    valid_idx_test <- valid_idx_test & !is.na(m_testSet_W)
  } else {
    cat("Warning: m_testSet_W is NULL\n")
    m_testSet_W <- rep(0, nrow(m_testSet_X))
  }
  
  if (!is.null(m_testSet_times)) {
    valid_idx_test <- valid_idx_test & !is.na(m_testSet_times)
  } else {
    cat("Warning: m_testSet_times is NULL\n")
    m_testSet_times <- rep(0, nrow(m_testSet_X))
  }
  
  if (!is.null(m_testSet_events)) {
    valid_idx_test <- valid_idx_test & !is.na(m_testSet_events)
  } else {
    cat("Warning: m_testSet_events is NULL\n")
    m_testSet_events <- rep(0, nrow(m_testSet_X))
  }
  
  if (!is.null(m_W_hat_test_adj2)) {
    valid_idx_test <- valid_idx_test & !is.na(m_W_hat_test_adj2)
  } else {
    cat("Warning: m_W_hat_test_adj2 is NULL\n")
    # If W_hat is NULL, use a default value of 0.5 (no propensity information)
    m_W_hat_test_adj2 <- rep(0.5, nrow(m_testSet_X))
  }
  
  # Filter out rows with NA values
  m_testSet_X <- m_testSet_X[valid_idx_test, ]
  m_testSet_W <- as.numeric(m_testSet_W[valid_idx_test])
  m_testSet_times <- as.numeric(m_testSet_times[valid_idx_test])
  m_testSet_events <- as.numeric(m_testSet_events[valid_idx_test])
  m_W_hat_test_adj2 <- as.numeric(m_W_hat_test_adj2[valid_idx_test])

  # Filter overlap weights by the same valid_idx_test to keep alignment
  if (!is.null(m_overlap_weights_test)) {
    m_overlap_weights_test <- as.numeric(m_overlap_weights_test[valid_idx_test])
  }

  # Verify dimensions after NA removal
  if (verbose) {
    cat("After removing NAs - test X dimensions:", nrow(m_testSet_X), "rows,", ncol(m_testSet_X), "columns\n")
    cat("After removing NAs - test W length:", length(m_testSet_W), "\n")
    cat("After removing NAs - test times length:", length(m_testSet_times), "\n")
    cat("After removing NAs - test events length:", length(m_testSet_events), "\n")
    cat("After removing NAs - test W_hat length:", length(m_W_hat_test_adj2), "\n")
  }

  # Verify all inputs have the same number of rows
  if (length(m_testSet_W) != nrow(m_testSet_X) ||
      length(m_testSet_times) != nrow(m_testSet_X) ||
      length(m_testSet_events) != nrow(m_testSet_X) ||
      length(m_W_hat_test_adj2) != nrow(m_testSet_X)) {
    stop("Test input dimensions don't match after NA removal")
  }

  # Ensure all inputs are matrices/vectors
  m_testSet_W <- as.numeric(m_testSet_W)
  m_testSet_times <- as.numeric(m_testSet_times)
  m_testSet_events <- as.numeric(m_testSet_events)
  m_W_hat_test_adj2 <- as.numeric(m_W_hat_test_adj2)
  
  # Print column types after conversion if verbose
  if (verbose) {
    cat("Column types after conversion:\n")
    if (is.matrix(m_trainSet_X)) {
      cat("m_trainSet_X is a matrix with", ncol(m_trainSet_X), "columns\n")
      cat("First few values of first column:", head(m_trainSet_X[,1]), "\n")
      cat("All columns are numeric:", all(apply(m_trainSet_X, 2, is.numeric)), "\n")
      cat("W is numeric:", is.numeric(m_trainSet_W), "\n")
      cat("times is numeric:", is.numeric(m_trainSet_times), "\n")
      cat("events is numeric:", is.numeric(m_trainSet_events), "\n")
      cat("W_hat is numeric:", is.numeric(m_W_hat_train_adj2), "\n")
    } else {
      cat("m_trainSet_X is not a matrix, it's a", class(m_trainSet_X), "\n")
    }
  }
  
  if (any(m_W_hat_train_adj2 < 0) || any(m_W_hat_train_adj2 > 1))
    stop("W_hat probabilities must be between 0 and 1")
  
  if (any(horizons <= 0))
    stop("Horizons must be positive")
  
  # Create output directory safely
  output_dir <- normalizePath(output_dir, mustWork = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Check treatment variable
  if (verbose) {
    cat("Treatment variable (W) summary:\n")
    cat("Training set W values:", table(m_trainSet_W), "\n")
    cat("Test set W values:", table(m_testSet_W), "\n")
  }
  
  # Check if treatment variable is binary
  if (length(unique(m_trainSet_W)) != 2) {
    cat("Warning: Treatment variable (W) is not binary. Values:", unique(m_trainSet_W), "\n")
    cat("Converting treatment variable to binary (0/1)...\n")
    m_trainSet_W <- as.numeric(m_trainSet_W > 0)
    m_testSet_W <- as.numeric(m_testSet_W > 0)
    cat("After conversion - Training set W values:", table(m_trainSet_W), "\n")
    cat("After conversion - Test set W values:", table(m_testSet_W), "\n")
  }
  
  # Pre-allocate results data frames
  # Per Igor's direction: Store both evaluation forest SE and conservative SE
  # Per Igor's direction: Store both evaluation forest SE and conservative SE
  results_SP <- data.frame(
    horizon_sel = integer(length(horizons)),
    ATE_estimate_train_SP = numeric(length(horizons)),
    ATE_se_train_SP = numeric(length(horizons)),
    ATE_estimate_test_pred_SP = numeric(length(horizons)),  # NEW: Primary ATE based on predictions from train forest
    ATE_se_test_variance_SP = numeric(length(horizons)),    # NEW: SE based on aggregated variance estimates from predictions
    ATE_se_test_conservative_SP = numeric(length(horizons)),  # Primary SE (conservative, preferred)
    ATE_estimate_test_eval_SP = numeric(length(horizons)),  # NEW: Reference ATE from evaluation forest on test set
    ATE_se_test_eval_SP = numeric(length(horizons)),        # NEW: Reference SE from evaluation forest on test set
    n_test = integer(length(horizons)),
    E_value_test_SP = numeric(length(horizons))  # NEW: E-value for test set ATE
  )
  
  results_RMST <- data.frame(
    horizon_sel = integer(length(horizons)),
    ATE_estimate_train_RMST = numeric(length(horizons)),
    ATE_se_train_RMST = numeric(length(horizons)),
    ATE_estimate_test_pred_RMST = numeric(length(horizons)),  # NEW: Primary ATE based on predictions from train forest
    ATE_se_test_variance_RMST = numeric(length(horizons)),    # NEW: SE based on aggregated variance estimates from predictions
    ATE_se_test_conservative_RMST = numeric(length(horizons)),  # Primary SE (conservative, preferred)
    ATE_estimate_test_eval_RMST = numeric(length(horizons)),  # NEW: Reference ATE from evaluation forest on test set
    ATE_se_test_eval_RMST = numeric(length(horizons)),        # NEW: Reference SE from evaluation forest on test set
    n_test = integer(length(horizons)),
    E_value_test_RMST = numeric(length(horizons))  # NEW: E-value for test set ATE
  )
  
  # Lists to store forest models
  forest_models_SP <- list()
  forest_models_RMST <- list()
  
  # Set seed for reproducibility
  set.seed(123)
  
  for (i in seq_along(horizons)) {
    horizon <- horizons[i]

    # Initialize default values at each iteration to prevent stale variable reuse
    # (R tryCatch error handlers have local scope; assignments inside them do not
    #  propagate to the loop scope, causing previous iteration values to persist)
    ate_train_SP <- c(0, 0)
    csf_pred_test_SP <- list(predictions = rep(0, nrow(m_testSet_X)),
                             variance.estimates = rep(0, nrow(m_testSet_X)))
    csf_model_SP <- NULL

    tryCatch({
      # Survival Probability model
      if (verbose) {
        cat("Running causal_survival_forest for horizon", horizon, "with target survival.probability\n")
        cat("X dimensions:", dim(m_trainSet_X)[1], "x", dim(m_trainSet_X)[2], "\n")
        cat("Y length:", length(m_trainSet_times), "\n")
        cat("W length:", length(m_trainSet_W), "\n")
        cat("D length:", length(m_trainSet_events), "\n")
        cat("W.hat length:", length(m_W_hat_train_adj2), "\n")
        cat("Sample of X:", m_trainSet_X[1:5, 1:5], "\n")
        cat("Sample of Y:", m_trainSet_times[1:5], "\n")
        cat("Sample of W:", m_trainSet_W[1:5], "\n")
        cat("Sample of D:", m_trainSet_events[1:5], "\n")
        cat("Sample of W.hat:", m_W_hat_train_adj2[1:5], "\n")
      }
      
      tryCatch({
        if (verbose) {
          cat("\nRunning causal_survival_forest for horizon", horizon, "with target survival.probability\n")
          cat("Input dimensions:\n")
          cat("X:", dim(m_trainSet_X)[1], "x", dim(m_trainSet_X)[2], "\n")
          cat("Y (times) length:", length(m_trainSet_times), "\n")
          cat("W (treatment) length:", length(m_trainSet_W), "\n")
          cat("D (events) length:", length(m_trainSet_events), "\n")
          cat("W.hat (propensity) length:", length(m_W_hat_train_adj2), "\n")
          
          # Check for NA values
          cat("NA check:\n")
          cat("NA in X:", sum(is.na(m_trainSet_X)), "\n")
          cat("NA in Y:", sum(is.na(m_trainSet_times)), "\n")
          cat("NA in W:", sum(is.na(m_trainSet_W)), "\n")
          cat("NA in D:", sum(is.na(m_trainSet_events)), "\n")
          cat("NA in W.hat:", sum(is.na(m_W_hat_train_adj2)), "\n")
          
          # Check data types
          cat("Data types:\n")
          cat("X is numeric:", is.numeric(m_trainSet_X), "\n")
          cat("Y is numeric:", is.numeric(m_trainSet_times), "\n")
          cat("W is numeric:", is.numeric(m_trainSet_W), "\n")
          cat("D is numeric:", is.numeric(m_trainSet_events), "\n")
          cat("W.hat is numeric:", is.numeric(m_W_hat_train_adj2), "\n")
          
          # Check for valid values
          cat("Value ranges:\n")
          cat("Y range:", range(m_trainSet_times, na.rm = TRUE), "\n")
          cat("W values:", table(m_trainSet_W), "\n")
          cat("D values:", table(m_trainSet_events), "\n")
          cat("W.hat range:", range(m_W_hat_train_adj2, na.rm = TRUE), "\n")
        }
        
        # Additional check for NA values and handle them
        if (any(is.na(m_trainSet_times)) || any(is.na(m_trainSet_W)) || any(is.na(m_trainSet_events))) {
          cat("Found NA values in critical vectors:\n")
          cat("NA in times:", sum(is.na(m_trainSet_times)), "out of", length(m_trainSet_times), "\n")
          cat("NA in W:", sum(is.na(m_trainSet_W)), "out of", length(m_trainSet_W), "\n")
          cat("NA in events:", sum(is.na(m_trainSet_events)), "out of", length(m_trainSet_events), "\n")
          
          # Instead of removing rows, impute NA values
          cat("Imputing NA values in critical vectors...\n")
          
          # Impute times with median
          if (any(is.na(m_trainSet_times))) {
            median_time <- median(m_trainSet_times, na.rm = TRUE)
            m_trainSet_times[is.na(m_trainSet_times)] <- median_time
            cat("Imputed", sum(is.na(m_trainSet_times)), "NA values in times with median:", median_time, "\n")
          }
          
          # Impute W with mode (most common value)
          if (any(is.na(m_trainSet_W))) {
            w_table <- table(m_trainSet_W, useNA = "no")
            if (length(w_table) > 0) {
              mode_w <- as.numeric(names(w_table)[which.max(w_table)])
              na_count_before <- sum(is.na(m_trainSet_W))
              m_trainSet_W[is.na(m_trainSet_W)] <- mode_w
              cat("Imputed", na_count_before, "NA values in W with mode:", mode_w, "\n")
            } else {
              stop("Cannot impute W: all values are NA. This indicates a data preparation issue with the treatment variable.")
            }
          }
          
          # Impute events with mode (most common value)
          if (any(is.na(m_trainSet_events))) {
            events_table <- table(m_trainSet_events, useNA = "no")
            if (length(events_table) > 0) {
              mode_events <- as.numeric(names(events_table)[which.max(events_table)])
              na_count_before <- sum(is.na(m_trainSet_events))
              m_trainSet_events[is.na(m_trainSet_events)] <- mode_events
              cat("Imputed", na_count_before, "NA values in events with mode:", mode_events, "\n")
            } else {
              stop("Cannot impute events: all values are NA.")
            }
          }
          
          cat("After imputing NA values:\n")
          cat("NA in times:", sum(is.na(m_trainSet_times)), "\n")
          cat("NA in W:", sum(is.na(m_trainSet_W)), "\n")
          cat("NA in events:", sum(is.na(m_trainSet_events)), "\n")
        }
        
        # Check if we have enough data left
        if (nrow(m_trainSet_X) == 0 || length(m_trainSet_times) == 0) {
          cat("Error: No data left after removing NA values\n")
          stop("No data left after removing NA values")
        }
        
        # Check if we have both treatment groups
        if (length(unique(m_trainSet_W)) < 2) {
          cat("Error: Need both treatment groups (0 and 1) in the data\n")
          stop("Need both treatment groups (0 and 1) in the data")
        }
        
        # Check if we have both event types
        if (length(unique(m_trainSet_events)) < 2) {
          cat("Warning: All events are of the same type. This may affect the analysis.\n")
        }
        
        # Build argument list for causal_survival_forest
        csf_args <- list(
          X = m_trainSet_X,
          Y = m_trainSet_times,
          W = m_trainSet_W,
          D = m_trainSet_events,
          W.hat = as.vector(m_W_hat_train_adj2),
          num.trees = n_trees_val,
          target = "survival.probability",
          horizon = horizon,
          tune.parameters = "all",
          seed = 123,
          num.threads = num_threads
        )
        
        # Add sample.weights if overlap weights are provided (Igor's direction)
        if (!is.null(m_overlap_weights_train)) {
          csf_args$sample.weights <- as.vector(m_overlap_weights_train)
          if (verbose) cat("Using overlap weights for SP model at horizon", horizon, "\n")
        }
        
        csf_model_SP <- do.call(causal_survival_forest, csf_args)
        if (verbose) cat("Successfully created causal_survival_forest model\n")
        
        # Store the model in the list
        forest_models_SP[[i]] <- csf_model_SP
        
        # Check if csf_model_SP exists and is valid
        if (!is.null(csf_model_SP) && class(csf_model_SP)[1] == "causal_survival_forest") {
        if (verbose) cat("Calculating average treatment effect for SP model...\n")
        
        tryCatch({
          ate_train_SP <- average_treatment_effect(csf_model_SP)
          if (verbose) cat("ATE for SP model:", ate_train_SP, "\n")
          
          csf_pred_test_SP <- predict(csf_model_SP, m_testSet_X, 
                                    W.hat = as.vector(m_W_hat_test_adj2), 
                                    estimate.variance = TRUE)
          
          if (verbose) cat("Generated predictions for test set with SP model\n")
          
          plot_effects_distribution(
            list(
                predictions = csf_pred_test_SP$predictions,
                ate = ate_train_SP
            ),
            "SP",
            horizon
          )
        }, error = function(e) {
          cat("Error in calculating ATE or predictions for SP model:", e$message, "\n")
          # Use <<- to propagate fallbacks to loop scope
          ate_train_SP <<- c(0, 0)
          csf_pred_test_SP <<- list(predictions = rep(0, nrow(m_testSet_X)),
                                   variance.estimates = rep(0, nrow(m_testSet_X)))
        })
      } else {
        cat("Warning: SP model not created successfully for horizon", horizon, "\n")
        ate_train_SP <- c(0, 0)
        csf_pred_test_SP <- list(predictions = rep(0, nrow(m_testSet_X)),
                               variance.estimates = rep(0, nrow(m_testSet_X)))
      }
    }, error = function(e) {
      cat("Error in causal_survival_forest for horizon", horizon, ":", e$message, "\n")
      cat("Error occurred in causal_survival_forest with target survival.probability\n")
      # Use <<- to propagate fallbacks to loop scope
      ate_train_SP <<- c(0, 0)
      csf_pred_test_SP <<- list(predictions = rep(0, nrow(m_testSet_X)),
                               variance.estimates = rep(0, nrow(m_testSet_X)))
    })
      
      # Store results
      tryCatch({
        n_test <- length(csf_pred_test_SP$predictions)
        
        # Always compute preferred/primary values based on predictions from train forest
        ate_test_pred_SP <- mean(csf_pred_test_SP$predictions, na.rm = TRUE)
        if (is.na(ate_test_pred_SP) || !is.finite(ate_test_pred_SP)) ate_test_pred_SP <- 0
        
        se_test_variance_SP <- sqrt(mean(csf_pred_test_SP$variance.estimates, na.rm = TRUE) / n_test)  # Proper SE from variance estimates
        if (is.na(se_test_variance_SP) || !is.finite(se_test_variance_SP)) se_test_variance_SP <- 0
        
        conservative_se_SP <- sd(csf_pred_test_SP$predictions, na.rm = TRUE) / sqrt(max(n_test, 1))      # Preferred conservative SE
        if (is.na(conservative_se_SP) || !is.finite(conservative_se_SP)) conservative_se_SP <- 0
        
        # Pre-initialize eval variables in case evaluation forest fails
        ate_test_eval_SP <- NA
        se_test_eval_SP <- NA

        # Method 1: Separate evaluation forest on test data (for reference only)
        eval_forest_SP <- tryCatch({
          eval_args <- list(
            X = m_testSet_X,
            Y = m_testSet_times,
            W = m_testSet_W,
            D = m_testSet_events,
            W.hat = m_W_hat_test_adj2,
            target = "survival.probability",
            horizon = horizon,
            num.trees = min(5000, n_trees_val),
            ci.group.size = 4,
            seed = 123,
            num.threads = num_threads
          )

          # Add sample.weights if overlap weights are provided for test set
          if (!is.null(m_overlap_weights_test)) {
            eval_args$sample.weights <- as.vector(m_overlap_weights_test)
          }

          do.call(causal_survival_forest, eval_args)
        }, error = function(e) {
          if (verbose) cat("Warning: Could not create evaluation forest for SP:", e$message, "\n")
          NULL
        })
        
        # Get ATE from evaluation forest (for reference)
        if (!is.null(eval_forest_SP)) {
          tryCatch({
            eval_ate_SP <- average_treatment_effect(eval_forest_SP)
            ate_test_eval_SP <- as.numeric(eval_ate_SP[1])
            se_test_eval_SP <- as.numeric(eval_ate_SP[2])
            if (is.na(ate_test_eval_SP) || !is.finite(ate_test_eval_SP)) ate_test_eval_SP <- NA
            if (is.na(se_test_eval_SP) || !is.finite(se_test_eval_SP)) se_test_eval_SP <- NA
          }, error = function(e) {
            if (verbose) cat("Warning: Error calculating eval forest ATE:", e$message, "\n")
            ate_test_eval_SP <- NA
            se_test_eval_SP <- NA
          })
        } else {
          ate_test_eval_SP <- NA
          se_test_eval_SP <- NA
        }
        
        # Add warning if methods disagree substantially
        if (!is.null(eval_forest_SP) && se_test_eval_SP > 0) {
          se_disagreement <- abs(se_test_eval_SP - conservative_se_SP) / se_test_eval_SP
          if (se_disagreement > 0.5) {
            cat(sprintf("Warning: SE methods disagree by >50%% at horizon %d (SP)\n", horizon))
            cat(sprintf("  Evaluation forest SE: %.4f\n", se_test_eval_SP))
            cat(sprintf("  Conservative SE: %.4f\n", conservative_se_SP))
          }
        }
        
        # Calculate E-value for SP
        # Get baseline survival probability from control group in test set
        control_idx <- which(m_testSet_W == 0)
        if (length(control_idx) > 0) {
          # Calculate baseline survival probability from control group
          # Use Kaplan-Meier estimate at horizon for control group
          control_times <- m_testSet_times[control_idx]
          control_events <- m_testSet_events[control_idx]
          
          # Calculate survival probability at horizon for control group
          # Use Kaplan-Meier estimate for proper handling of censoring
          n_control <- length(control_times)
          baseline_sp <- tryCatch({
            km_fit <- survival::survfit(survival::Surv(control_times, control_events) ~ 1)
            # Get survival probability at the horizon
            km_summary <- summary(km_fit, times = horizon)
            if (length(km_summary$surv) > 0) km_summary$surv[1] else 0.5
          }, error = function(e) {
            # Fallback: use proportion of events beyond horizon (less accurate)
            sum(control_times > horizon) / n_control
          })
          
          # Ensure valid probability
          if (is.na(baseline_sp) || baseline_sp <= 0 || baseline_sp >= 1) {
            baseline_sp <- 0.5  # Fallback to conservative approximation
          }
          
          # Convert SP ATE to risk ratio for death
          # Risk ratio for death = (1 - (baseline + ATE)) / (1 - baseline)
          rr_death_sp <- convert_sp_to_risk_ratio(ate_test_pred_SP, baseline_sp)
          evalue_sp <- calculate_evalue(rr_death_sp)
        } else {
          evalue_sp <- NA
        }
        
        results_SP[i, ] <- c(
          as.numeric(horizon),
          as.numeric(ate_train_SP[1]),           # Training ATE
          as.numeric(ate_train_SP[2]),           # Training SE
          as.numeric(ate_test_pred_SP),          # Primary test ATE (from predictions)
          as.numeric(se_test_variance_SP),       # Test SE from variance estimates
          as.numeric(conservative_se_SP),        # Primary test SE (conservative)
          as.numeric(ate_test_eval_SP),          # Reference test ATE (eval forest)
          as.numeric(se_test_eval_SP),           # Reference test SE (eval forest)
          as.numeric(n_test),                     # Sample size
          as.numeric(evalue_sp)                   # E-value
        )
        if (verbose) cat("Stored SP results for horizon", horizon, "\n")
      }, error = function(e) {
        cat("Error storing SP results for horizon", horizon, ":", e$message, "\n")
        results_SP[i, ] <<- c(horizon, 0, 0, 0, 0, 0, 0, 0, 0, NA)
      })
      
      # Initialize default RMST values (mirrors SP pre-initialization above)
      ate_train_RMST <- c(0, 0)
      csf_pred_test_RMST <- list(predictions = rep(0, nrow(m_testSet_X)),
                                  variance.estimates = rep(0, nrow(m_testSet_X)))
      csf_model_RMST <- NULL

      # Similar block for RMST model
      if (verbose) cat("Running causal_survival_forest for horizon", horizon, "with target RMST\n")

      tryCatch({
        if (verbose) cat("\nRunning causal_survival_forest for horizon", horizon, "with target RMST\n")
        
        # Additional check for NA values and handle them
        if (any(is.na(m_trainSet_times)) || any(is.na(m_trainSet_W)) || any(is.na(m_trainSet_events))) {
          cat("Found NA values in critical vectors for RMST model:\n")
          cat("NA in times:", sum(is.na(m_trainSet_times)), "out of", length(m_trainSet_times), "\n")
          cat("NA in W:", sum(is.na(m_trainSet_W)), "out of", length(m_trainSet_W), "\n")
          cat("NA in events:", sum(is.na(m_trainSet_events)), "out of", length(m_trainSet_events), "\n")
          
          # Instead of removing rows, impute NA values
          cat("Imputing NA values in critical vectors for RMST model...\n")
          
          # Impute times with median
          if (any(is.na(m_trainSet_times))) {
            median_time <- median(m_trainSet_times, na.rm = TRUE)
            m_trainSet_times[is.na(m_trainSet_times)] <- median_time
            cat("Imputed", sum(is.na(m_trainSet_times)), "NA values in times with median:", median_time, "\n")
          }
          
          # Impute W with mode (most common value)
          if (any(is.na(m_trainSet_W))) {
            w_table <- table(m_trainSet_W, useNA = "no")
            if (length(w_table) > 0) {
              mode_w <- as.numeric(names(w_table)[which.max(w_table)])
              na_count_before <- sum(is.na(m_trainSet_W))
              m_trainSet_W[is.na(m_trainSet_W)] <- mode_w
              cat("Imputed", na_count_before, "NA values in W with mode:", mode_w, "\n")
            } else {
              stop("Cannot impute W: all values are NA. This indicates a data preparation issue with the treatment variable.")
            }
          }
          
          # Impute events with mode (most common value)
          if (any(is.na(m_trainSet_events))) {
            events_table <- table(m_trainSet_events, useNA = "no")
            if (length(events_table) > 0) {
              mode_events <- as.numeric(names(events_table)[which.max(events_table)])
              na_count_before <- sum(is.na(m_trainSet_events))
              m_trainSet_events[is.na(m_trainSet_events)] <- mode_events
              cat("Imputed", na_count_before, "NA values in events with mode:", mode_events, "\n")
            } else {
              stop("Cannot impute events: all values are NA.")
            }
          }
          
          cat("After imputing NA values for RMST model:\n")
          cat("NA in times:", sum(is.na(m_trainSet_times)), "\n")
          cat("NA in W:", sum(is.na(m_trainSet_W)), "\n")
          cat("NA in events:", sum(is.na(m_trainSet_events)), "\n")
        }
        
        # Check if we have enough data left
        if (nrow(m_trainSet_X) == 0 || length(m_trainSet_times) == 0) {
          cat("Error: No data left after removing NA values for RMST model\n")
          stop("No data left after removing NA values for RMST model")
        }
        
        # Check if we have both treatment groups
        if (length(unique(m_trainSet_W)) < 2) {
          cat("Error: Need both treatment groups (0 and 1) in the data for RMST model\n")
          stop("Need both treatment groups (0 and 1) in the data for RMST model")
        }
        
        # Build argument list for causal_survival_forest
        csf_args_rmst <- list(
          X = m_trainSet_X,
          Y = m_trainSet_times,
          W = m_trainSet_W,
          D = m_trainSet_events,
          W.hat = as.vector(m_W_hat_train_adj2),
          num.trees = n_trees_val,
          target = "RMST",
          horizon = horizon,
          tune.parameters = "all",
          seed = 123,
          num.threads = num_threads
        )
        
        # Add sample.weights if overlap weights are provided (Igor's direction)
        if (!is.null(m_overlap_weights_train)) {
          csf_args_rmst$sample.weights <- as.vector(m_overlap_weights_train)
          if (verbose) cat("Using overlap weights for RMST model at horizon", horizon, "\n")
        }
        
        csf_model_RMST <- do.call(causal_survival_forest, csf_args_rmst)
        if (verbose) cat("Successfully created RMST causal_survival_forest model\n")
        
        # Store the model in the list
        forest_models_RMST[[i]] <- csf_model_RMST
        
        # Check if csf_model_RMST exists and is valid
        if (!is.null(csf_model_RMST) && class(csf_model_RMST)[1] == "causal_survival_forest") {
        if (verbose) cat("Calculating average treatment effect for RMST model...\n")
        
        tryCatch({
          ate_train_RMST <- average_treatment_effect(csf_model_RMST)
          if (verbose) cat("ATE for RMST model:", ate_train_RMST, "\n")
          
          csf_pred_test_RMST <- predict(csf_model_RMST, m_testSet_X, 
                                      W.hat = as.vector(m_W_hat_test_adj2), 
                                      estimate.variance = TRUE)
          
          if (verbose) cat("Generated predictions for test set with RMST model\n")
          
          plot_effects_distribution(
            list(
                predictions = csf_pred_test_RMST$predictions,
                ate = ate_train_RMST
            ),
            "RMST",
            horizon
          )
          
          # Per Igor's direction: Use predictions from train forest for primary estimates
          n_test <- length(csf_pred_test_RMST$predictions)
          
          # Always compute preferred/primary values based on predictions from train forest
          ate_test_pred_RMST <- mean(csf_pred_test_RMST$predictions, na.rm = TRUE)
          if (is.na(ate_test_pred_RMST) || !is.finite(ate_test_pred_RMST)) ate_test_pred_RMST <- 0
          
          se_test_variance_RMST <- sqrt(mean(csf_pred_test_RMST$variance.estimates, na.rm = TRUE) / n_test)  # Proper SE from variance estimates
          if (is.na(se_test_variance_RMST) || !is.finite(se_test_variance_RMST)) se_test_variance_RMST <- 0
          
          conservative_se_RMST <- sd(csf_pred_test_RMST$predictions, na.rm = TRUE) / sqrt(max(n_test, 1))      # Preferred conservative SE
          if (is.na(conservative_se_RMST) || !is.finite(conservative_se_RMST)) conservative_se_RMST <- 0
          
          # Pre-initialize RMST eval variables to NA (mirrors SP block at lines 807-808)
          ate_test_eval_RMST <- NA
          se_test_eval_RMST <- NA

          # Method 1: Separate evaluation forest on test data (for reference only)
          eval_forest_RMST <- tryCatch({
            eval_args <- list(
              X = m_testSet_X,
              Y = m_testSet_times,
              W = m_testSet_W,
              D = m_testSet_events,
              W.hat = m_W_hat_test_adj2,
              target = "RMST",
              horizon = horizon,
              num.trees = min(5000, n_trees_val),
              ci.group.size = 4,
              seed = 123,
              num.threads = num_threads
            )

            # Add sample.weights if overlap weights are provided for test set
            if (!is.null(m_overlap_weights_test)) {
              eval_args$sample.weights <- as.vector(m_overlap_weights_test)
            }

            do.call(causal_survival_forest, eval_args)
          }, error = function(e) {
            if (verbose) cat("Warning: Could not create evaluation forest for RMST:", e$message, "\n")
            NULL
          })
          
          # Get ATE from evaluation forest (for reference)
          if (!is.null(eval_forest_RMST)) {
            tryCatch({
              eval_ate_RMST <- average_treatment_effect(eval_forest_RMST)
              ate_test_eval_RMST <- as.numeric(eval_ate_RMST[1])
              se_test_eval_RMST <- as.numeric(eval_ate_RMST[2])
              if (is.na(ate_test_eval_RMST) || !is.finite(ate_test_eval_RMST)) ate_test_eval_RMST <- NA
              if (is.na(se_test_eval_RMST) || !is.finite(se_test_eval_RMST)) se_test_eval_RMST <- NA
            }, error = function(e) {
              if (verbose) cat("Warning: Error calculating eval forest ATE:", e$message, "\n")
              ate_test_eval_RMST <- NA
              se_test_eval_RMST <- NA
            })
          } else {
            ate_test_eval_RMST <- NA
            se_test_eval_RMST <- NA
          }
          
          # Add warning if methods disagree substantially
          if (!is.null(eval_forest_RMST) && se_test_eval_RMST > 0) {
            se_disagreement <- abs(se_test_eval_RMST - conservative_se_RMST) / se_test_eval_RMST
            if (se_disagreement > 0.5) {
              cat(sprintf("Warning: SE methods disagree by >50%% at horizon %d (RMST)\n", horizon))
              cat(sprintf("  Evaluation forest SE: %.4f\n", se_test_eval_RMST))
              cat(sprintf("  Conservative SE: %.4f\n", conservative_se_RMST))
            }
          }
          
          # Calculate E-value for RMST
          # Get baseline RMST from control group in test set
          # Calculate RMST for control group as baseline
          control_idx_rmst <- which(m_testSet_W == 0)
          if (length(control_idx_rmst) > 0) {
            # Calculate baseline RMST from control group survival data
            # RMST = integral of survival function from 0 to horizon
            # Approximate: use mean of min(time, horizon) for control group
            control_times <- m_testSet_times[control_idx_rmst]
            control_events <- m_testSet_events[control_idx_rmst]
            
            # Calculate RMST for control group: mean of min(time, horizon)
            # For censored observations, use observed time; for events, use min(time, horizon)
            rmst_control <- mean(pmin(control_times, horizon), na.rm = TRUE)
            
            # If RMST calculation fails, use horizon as proxy
            if (is.na(rmst_control) || rmst_control <= 0) {
              rmst_control <- horizon * 0.7  # Conservative approximation: 70% of horizon
            }
            
            # Convert RMST ATE to risk ratio
            rr_rmst <- convert_rmst_to_risk_ratio(ate_test_pred_RMST, rmst_control)
            evalue_rmst <- calculate_evalue(rr_rmst)
          } else {
            evalue_rmst <- NA
          }
          
          results_RMST[i, ] <- c(
            as.numeric(horizon),
            as.numeric(ate_train_RMST[1]),           # Training ATE
            as.numeric(ate_train_RMST[2]),           # Training SE
            as.numeric(ate_test_pred_RMST),          # Primary test ATE (from predictions)
            as.numeric(se_test_variance_RMST),       # Test SE from variance estimates
            as.numeric(conservative_se_RMST),        # Primary test SE (conservative)
            as.numeric(ate_test_eval_RMST),          # Reference test ATE (eval forest)
            as.numeric(se_test_eval_RMST),           # Reference test SE (eval forest)
            as.numeric(n_test),                       # Sample size
            as.numeric(evalue_rmst)                   # E-value
          )
          
          if (verbose) cat("Stored RMST results for horizon", horizon, "\n")
        }, error = function(e) {
          cat("Error in calculating ATE or predictions for RMST model:", e$message, "\n")
          results_RMST[i, ] <<- c(horizon, 0, 0, 0, 0, 0, 0, 0, 0, NA)
        })
      } else {
        cat("Warning: RMST model not created successfully for horizon", horizon, "\n")
        results_RMST[i, ] <- c(horizon, 0, 0, 0, 0, 0, 0, 0, 0, NA)
      }
    }, error = function(e) {
      cat("Error in RMST causal_survival_forest for horizon", horizon, ":", e$message, "\n")
      cat("Error occurred in causal_survival_forest with target RMST\n")
      # Use <<- to propagate fallbacks to loop scope
      ate_train_RMST <<- c(0, 0)
      csf_pred_test_RMST <<- list(predictions = rep(0, nrow(m_testSet_X)),
                                  variance.estimates = rep(0, nrow(m_testSet_X)))
      results_RMST[i, ] <<- c(horizon, 0, 0, 0, 0, 0, 0, 0, 0, NA)
    })
      
      
    }, error = function(e) {
      warning(sprintf("Error in horizon %d: %s", horizon, e$message))
    })
  }
  
  # Extract and aggregate variable importance across horizons
  tryCatch({
    feature_names <- colnames(m_trainSet_X)
    n_features <- ncol(m_trainSet_X)
    if (is.null(feature_names)) feature_names <- paste0("V", seq_len(n_features))

    # Helper: build importance matrix from model list, handling NULLs
    extract_vi <- function(model_list, n_horizons, n_feat) {
      valid_idx <- which(!sapply(model_list, is.null))
      if (length(valid_idx) == 0) return(NULL)
      vi_mat <- matrix(NA_real_, nrow = n_horizons, ncol = n_feat)
      for (k in valid_idx) {
        vi_mat[k, ] <- as.vector(variable_importance(model_list[[k]]))
      }
      return(vi_mat)
    }

    # SP variable importance
    vi_matrix_SP <- extract_vi(forest_models_SP, length(horizons), n_features)
    if (!is.null(vi_matrix_SP)) {
      colnames(vi_matrix_SP) <- feature_names
      vi_mean_SP <- colMeans(vi_matrix_SP, na.rm = TRUE)
      vi_df_SP <- data.frame(Feature = feature_names, Mean_Importance = vi_mean_SP, stringsAsFactors = FALSE)
      for (j in seq_along(horizons)) {
        vi_df_SP[[paste0("Horizon_", horizons[j])]] <- vi_matrix_SP[j, ]
      }
      vi_df_SP <- vi_df_SP[order(-vi_df_SP$Mean_Importance), ]
      write.csv(vi_df_SP, file.path(output_dir, "feature_importance_SP.csv"), row.names = FALSE)
      cat("Feature importance (SP) saved\n")
    }

    # RMST variable importance
    vi_matrix_RMST <- extract_vi(forest_models_RMST, length(horizons), n_features)
    if (!is.null(vi_matrix_RMST)) {
      colnames(vi_matrix_RMST) <- feature_names
      vi_mean_RMST <- colMeans(vi_matrix_RMST, na.rm = TRUE)
      vi_df_RMST <- data.frame(Feature = feature_names, Mean_Importance = vi_mean_RMST, stringsAsFactors = FALSE)
      for (j in seq_along(horizons)) {
        vi_df_RMST[[paste0("Horizon_", horizons[j])]] <- vi_matrix_RMST[j, ]
      }
      vi_df_RMST <- vi_df_RMST[order(-vi_df_RMST$Mean_Importance), ]
      write.csv(vi_df_RMST, file.path(output_dir, "feature_importance_RMST.csv"), row.names = FALSE)
      cat("Feature importance (RMST) saved\n")
    }
  }, error = function(e) {
    warning("Could not extract feature importance: ", e$message)
  })

  tryCatch({
    write.csv(results_SP,
              file.path(output_dir, "train_and_test_ATE_SP.csv"),
              row.names = FALSE)
    write.csv(results_RMST,
              file.path(output_dir, "train_and_test_ATE_RMST.csv"),
              row.names = FALSE)
  }, error = function(e) {
    warning("Error saving results: ", e$message)
  })

  return(list(
    results_SP = results_SP,
    results_RMST = results_RMST,
    forest_models_SP = forest_models_SP,
    forest_models_RMST = forest_models_RMST,
    feature_importance_SP = if (exists("vi_df_SP")) vi_df_SP else NULL,
    feature_importance_RMST = if (exists("vi_df_RMST")) vi_df_RMST else NULL
  ))
}
