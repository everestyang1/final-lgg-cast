# Time-varying treatment effects modeling for glioma analysis

# This function models the trajectory of treatment effects over time
# It captures the rising and diminishing patterns observed in radiotherapy outcomes

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Set null PDF device to prevent Rplots.pdf generation
  pdf(NULL)
}

# Predict method for simple_interp (needs to be at top level for S3 dispatch)
predict.simple_interp <- function(object, x, deriv = 0, ...) {
  if (deriv == 0) {
    result <- approx(object$x, object$y, xout = x, rule = 2)
    return(list(x = result$x, y = result$y))
  } else {
    return(list(x = x, y = rep(0, length(x))))
  }
}

# Predict method for GLS model (needs to be defined at top level for method dispatch)
predict.gls_model <- function(object, newdata, se.fit = FALSE, ...) {
  if (missing(newdata)) {
    fitted <- object$fitted.values
    X_pred <- cbind(1, object$model$horizons, object$model$horizons^2)
  } else {
    X_pred <- cbind(1, newdata$horizons, newdata$horizons^2)
    fitted <- as.vector(X_pred %*% object$coefficients)
  }
  
  if (se.fit) {
    # Calculate standard errors for predictions
    se_fit <- sqrt(diag(X_pred %*% object$var_beta %*% t(X_pred)))
    return(list(fit = fitted, se.fit = se_fit))
  } else {
    return(fitted)
  }
}

# Summary method for GLS model (needs to be defined at top level for method dispatch)
summary.gls_model <- function(object, ...) {
  # Create a minimal summary object that works with existing code
  coef_se <- sqrt(diag(object$var_beta))
  t_values <- object$coefficients / coef_se
  p_values <- 2 * (1 - pnorm(abs(t_values)))
  
  coef_table <- cbind(
    Estimate = object$coefficients,
    `Std. Error` = coef_se,
    `t value` = t_values,
    `Pr(>|t|)` = p_values
  )
  
  result <- list(
    call = object$call,
    coefficients = coef_table,
    df.residual = object$df.residual,
    sigma = sqrt(sum(object$residuals^2) / object$df.residual),
    r.squared = 1 - sum(object$residuals^2) / sum((object$model$estimates - mean(object$model$estimates))^2),
    adj.r.squared = 1 - (1 - (1 - sum(object$residuals^2) / sum((object$model$estimates - mean(object$model$estimates))^2))) * 
                     (length(object$fitted.values) - 1) / object$df.residual
  )
  class(result) <- "summary.gls_model"
  return(result)
}

# Ledoit-Wolf shrinkage estimator for covariance matrices
# Shrinks sample covariance toward scaled identity target to improve conditioning
# Reference: Ledoit & Wolf (2004) "A well-conditioned estimator for large-dimensional covariance matrices"
ledoit_wolf_shrinkage <- function(X, verbose = FALSE) {
  # X: n x p matrix of observations (rows = samples, cols = variables)
  n <- nrow(X)
  p <- ncol(X)

  # Sample covariance matrix
  S <- cov(X)

  # Target: scaled identity matrix F = mu * I_p
  mu <- sum(diag(S)) / p

  # Compute optimal shrinkage intensity using Ledoit-Wolf formula
  # Center the data
  X_centered <- scale(X, center = TRUE, scale = FALSE)

  # Compute sum of squared differences between sample second moments and S
  # This is the numerator of the shrinkage formula
  sum_sq <- 0
  for (i in 1:n) {
    x_i <- X_centered[i, , drop = FALSE]
    outer_prod <- t(x_i) %*% x_i
    sum_sq <- sum_sq + sum((outer_prod - S)^2)
  }
  beta_numerator <- sum_sq / (n^2)

  # Denominator: squared Frobenius norm of (S - F)
  delta <- S - mu * diag(p)
  beta_denominator <- sum(delta^2)

  # Optimal shrinkage intensity
  if (beta_denominator < 1e-20) {
    # S is already close to scaled identity
    alpha <- 0
  } else {
    alpha <- min(1, max(0, beta_numerator / beta_denominator))
  }

  # Shrunk covariance matrix
  S_shrunk <- alpha * mu * diag(p) + (1 - alpha) * S

  if (verbose) {
    cond_before <- kappa(S, exact = TRUE)
    cond_after <- kappa(S_shrunk, exact = TRUE)
    cat("  Ledoit-Wolf shrinkage applied: alpha =", round(alpha, 4), "\n")
    cat("  Condition number before shrinkage:", format(cond_before, scientific = TRUE), "\n")
    cat("  Condition number after shrinkage:", format(cond_after, scientific = TRUE), "\n")
  }

  return(list(cov = S_shrunk, shrinkage = alpha, target_scale = mu, sample_cov = S))
}

# Function to estimate covariance matrix between effect estimates at different horizons via bootstrapping
# Accounts for the fact that effect estimates at different horizons are not independent since they
# come from the same patients. Improves CAST curve fitting by estimating covariance via bootstrapping.
estimate_covariance_bootstrap <- function(forest_models, testSet_X, testSet_W, W_hat_test,
                                          horizons, n_bootstrap = 200, seed = 42, verbose = FALSE) {
  # forest_models: list of causal_survival_forest models (one per horizon)
  # testSet_X: test set covariates (should be numeric matrix, but we'll ensure it)
  # testSet_W: test set treatment
  # W_hat_test: test set propensity scores
  # horizons: vector of horizon values
  # n_bootstrap: number of bootstrap samples
  
  if (verbose) cat("Estimating covariance matrix via bootstrapping (", n_bootstrap, " samples)...\n", sep="")
  
  # Ensure testSet_X is a numeric matrix (GRF requires numeric features)
  if (is.data.frame(testSet_X)) {
    # Convert data frame to numeric matrix
    factor_cols <- sapply(testSet_X, is.factor)
    if (any(factor_cols)) {
      mm <- model.matrix(~ . - 1, data = testSet_X)
      testSet_X <- mm
    } else {
      testSet_X <- as.matrix(testSet_X)
    }
  }
  if (is.matrix(testSet_X)) {
    # Ensure matrix is numeric
    if (!is.numeric(testSet_X)) {
      testSet_X <- matrix(as.numeric(testSet_X), nrow = nrow(testSet_X), ncol = ncol(testSet_X))
    }
  }
  
  # Handle any NA/Inf values
  if (any(is.na(testSet_X)) || any(!is.finite(testSet_X))) {
    testSet_X[is.na(testSet_X) | !is.finite(testSet_X)] <- 0
  }
  
  set.seed(seed)
  n_test <- nrow(testSet_X)
  
  # Matrix to store bootstrap estimates: rows = bootstrap samples, cols = horizons
  bootstrap_estimates <- matrix(NA, nrow = n_bootstrap, ncol = length(horizons))
  
  for (b in 1:n_bootstrap) {
    if (verbose && b %% 10 == 0) cat("  Bootstrap sample", b, "of", n_bootstrap, "\n")
    
    # Bootstrap sample indices (with replacement)
    boot_indices <- sample(1:n_test, size = n_test, replace = TRUE)
    testSet_X_boot <- testSet_X[boot_indices, , drop = FALSE]
    testSet_W_boot <- testSet_W[boot_indices]
    W_hat_test_boot <- W_hat_test[boot_indices]
    
    # Ensure bootstrap sample is numeric matrix
    if (!is.numeric(testSet_X_boot)) {
      testSet_X_boot <- matrix(as.numeric(testSet_X_boot), nrow = nrow(testSet_X_boot), ncol = ncol(testSet_X_boot))
    }
    
    # Get predictions for each horizon
    for (h_idx in 1:length(horizons)) {
      if (!is.null(forest_models[[h_idx]])) {
        tryCatch({
          pred_boot <- predict(forest_models[[h_idx]], testSet_X_boot, 
                              W.hat = as.vector(W_hat_test_boot), 
                              estimate.variance = TRUE)
          # ATE is mean of predictions
          bootstrap_estimates[b, h_idx] <- mean(pred_boot$predictions, na.rm = TRUE)
        }, error = function(e) {
          if (verbose) cat("    Error in bootstrap", b, "horizon", horizons[h_idx], ":", e$message, "\n")
          bootstrap_estimates[b, h_idx] <- NA
        })
      } else {
        bootstrap_estimates[b, h_idx] <- NA
      }
    }
  }
  
  # Calculate covariance matrix (only use complete bootstrap samples)
  complete_rows <- complete.cases(bootstrap_estimates)
  if (sum(complete_rows) < 10) {
    warning("Too few complete bootstrap samples (", sum(complete_rows), "), using sample covariance anyway")
    complete_rows <- rep(TRUE, n_bootstrap)
  }
  
  # Apply Ledoit-Wolf shrinkage to improve conditioning
  # The raw bootstrap covariance is often ill-conditioned because estimates at
  # neighboring horizons are extremely correlated (same patients, similar forests)
  lw_result <- ledoit_wolf_shrinkage(bootstrap_estimates[complete_rows, , drop = FALSE], verbose = verbose)
  cov_matrix <- lw_result$cov

  # Safety check: if still poorly conditioned after shrinkage, add relative diagonal nudge
  cond_after <- tryCatch(kappa(cov_matrix, exact = TRUE), error = function(e) Inf)
  if (is.infinite(cond_after) || cond_after > 1e10) {
    nudge <- max(diag(cov_matrix)) * 1e-4
    if (verbose) cat("  Post-shrinkage condition number still high (", format(cond_after, scientific = TRUE),
                     "), adding diagonal nudge:", nudge, "\n")
    cov_matrix <- cov_matrix + diag(rep(nudge, ncol(cov_matrix)))
  }

  # Final positive-definiteness check
  eigen_vals <- eigen(cov_matrix, only.values = TRUE)$values
  if (any(eigen_vals <= 0)) {
    if (verbose) cat("  Fixing non-positive-definite matrix via eigenvalue floor\n")
    eig <- eigen(cov_matrix)
    eig$values[eig$values <= 0] <- min(eig$values[eig$values > 0]) * 1e-3
    cov_matrix <- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)
  }

  if (verbose) {
    final_cond <- tryCatch(kappa(cov_matrix, exact = TRUE), error = function(e) Inf)
    cat("Covariance matrix estimated successfully (final condition number:",
        format(final_cond, scientific = TRUE), ")\n")
  }

  return(cov_matrix)
}

model_temporal_treatment_effects <- function(results_df, 
                                           method = c("parametric", "nonparametric"),
                                           output_dir = ".",
                                           result_type = "SP",
                                           covariance_matrix = NULL,
                                           verbose = FALSE) {
  # Prevent Rplots.pdf generation
  suppress_pdf()
  
  # Create output directory if it doesn't exist
  dir.create(output_dir, showWarnings = FALSE)
  
  # Add diagnostic information if verbose
  if (verbose) {
    cat("Input dataframe dimensions:", dim(results_df), "\n")
    cat("Column names:", paste(colnames(results_df), collapse=", "), "\n")
  }
  
  # Dynamically set the column names based on result_type
  # Use primary ATE estimate from predictions (ATE_estimate_test_pred_SP/RMST)
  # and evaluation forest SE for reference (ATE_se_test_eval_SP/RMST)
  estimate_col <- paste0("ATE_estimate_test_pred_", result_type)
  se_col <- paste0("ATE_se_test_eval_", result_type)
  
  # Check if the columns exist in the dataset
  if(!estimate_col %in% colnames(results_df)) {
    stop(paste("Column", estimate_col, "not found in results data frame."))
  }
  if(!se_col %in% colnames(results_df)) {
    stop(paste("Column", se_col, "not found in results data frame."))
  }
  
  # Print NA diagnostics if verbose
  if (verbose) {
    cat("NA values in horizon_sel:", sum(is.na(results_df$horizon_sel)), "\n")
    cat("NA values in", estimate_col, ":", sum(is.na(results_df[[estimate_col]])), "\n")
    cat("NA values in", se_col, ":", sum(is.na(results_df[[se_col]])), "\n")
  }
  
  # Filter out rows with NA values
  valid_df <- results_df[!is.na(results_df$horizon_sel) & 
                          !is.na(results_df[[estimate_col]]) & 
                          !is.na(results_df[[se_col]]), ]
  
  # Check if we still have data after filtering
  if(nrow(valid_df) == 0) {
    stop("No valid data remains after filtering NA values.")
  }
  
  if (verbose) {
    cat("Filtered dataframe dimensions:", dim(valid_df), "\n")
    print(head(valid_df))
  }
  
  # Extract horizons and estimates from valid data
  horizons <- valid_df$horizon_sel
  estimates <- valid_df[[estimate_col]]
  se_values <- valid_df[[se_col]]
  
  # If covariance matrix is provided, subset it to match valid horizons
  # The covariance matrix is ordered by the horizons used in estimation
  # (which should match the order of horizons in results_df after removing NAs)
  if (!is.null(covariance_matrix)) {
    # Get all horizons from the original results (before filtering, in original order, NAs removed)
    all_horizons_original <- results_df$horizon_sel[!is.na(results_df$horizon_sel)]
    
    # Find which indices in all_horizons_original correspond to valid horizons
    # Use match() which finds first occurrence - this handles the case where
    # covariance matrix order matches the order in results_df
    valid_indices <- match(horizons, all_horizons_original)
    
    # Check if we can subset the covariance matrix
    if (nrow(covariance_matrix) == length(all_horizons_original) && 
        ncol(covariance_matrix) == length(all_horizons_original) &&
        all(!is.na(valid_indices))) {
      # Subset covariance matrix to match valid horizons
      covariance_matrix <- covariance_matrix[valid_indices, valid_indices, drop = FALSE]
      if (verbose) {
        cat("Subset covariance matrix to match", length(horizons), "valid horizons\n")
        cat("  Original covariance:", length(all_horizons_original), "x", length(all_horizons_original), "\n")
        cat("  Subset covariance:", nrow(covariance_matrix), "x", ncol(covariance_matrix), "\n")
      }
    } else {
      if (verbose) {
        cat("Warning: Cannot subset covariance matrix - dimensions don't match\n")
        cat("  Covariance matrix:", nrow(covariance_matrix), "x", ncol(covariance_matrix), "\n")
        cat("  All horizons count (after removing NAs):", length(all_horizons_original), "\n")
        cat("  Valid horizons count:", length(horizons), "\n")
        if (any(is.na(valid_indices))) {
          cat("  Some valid horizons not found in original:", sum(is.na(valid_indices)), "\n")
        }
      }
      # Set to NULL so it falls back to WLS
      covariance_matrix <- NULL
    }
  }
  
  # Basic visualization of raw estimates
  raw_plot <- ggplot(valid_df, aes(x = horizon_sel, y = .data[[estimate_col]])) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = .data[[estimate_col]] - .data[[se_col]], 
                      ymax = .data[[estimate_col]] + .data[[se_col]]), width = 2) +
    labs(title = paste("Raw Treatment Effect Estimates Over Time -", result_type),
         x = "Months after treatment",
         y = if (result_type == "SP") "Average Treatment Effect (SP)" else "Average Treatment Effect (RMST)") +
    theme_bw() +
    theme(text = element_text(size = 18))
  
  ggsave(file.path(output_dir, paste0("raw_temporal_effects_", result_type, ".png")), raw_plot, width = 8, height = 6)
  
  # Method 1: Parametric approach - Fit quadratic model to capture rise and fall
  if(method[1] == "parametric" || length(method) > 1) {
    # Check for zero or near-zero standard errors that would cause Inf weights
    if(any(se_values <= 1e-10)) {
      if (verbose) cat("Warning: Some standard errors are zero or very small, replacing with small positive values\n")
      se_values[se_values <= 1e-10] <- 0.01  # Replace with a small positive value
    }
    
    # Check for all-zero or constant values in horizons or estimates
    if(all(horizons == horizons[1]) || all(estimates == estimates[1])) {
      if (verbose) cat("Warning: All horizons or estimates are identical, cannot fit quadratic model\n")
      quad_model <- NULL
    } else {
      # Fit quadratic model with covariance-aware estimation if covariance matrix is provided
      tryCatch({
        # Check if covariance matrix is provided and valid
        if (is.null(covariance_matrix)) {
          if (verbose) cat("No covariance matrix provided, using weighted least squares\n")
          quad_model <- lm(estimates ~ horizons + I(horizons^2), weights = 1/se_values^2)
        } else if (nrow(covariance_matrix) != length(estimates) || 
                   ncol(covariance_matrix) != length(estimates)) {
          if (verbose) cat("Warning: Covariance matrix dimensions (", nrow(covariance_matrix), "x", ncol(covariance_matrix), 
                          ") don't match estimates length (", length(estimates), "), using weighted least squares instead\n")
          quad_model <- lm(estimates ~ horizons + I(horizons^2), weights = 1/se_values^2)
        } else {
          # Use Generalized Least Squares (GLS) to account for covariance
          # First check if covariance matrix is valid and well-conditioned
          cov_valid <- TRUE
          
          # Check for NA/Inf values
          if (any(!is.finite(covariance_matrix))) {
            if (verbose) cat("Warning: Covariance matrix contains NA/Inf values, using weighted least squares instead\n")
            cov_valid <- FALSE
          }
          
          # Check if matrix is symmetric (should be)
          if (cov_valid && !isSymmetric(covariance_matrix, tol = 1e-8)) {
            if (verbose) cat("Warning: Covariance matrix is not symmetric, using weighted least squares instead\n")
            cov_valid <- FALSE
          }
          
          # Check condition number (if too high, matrix is ill-conditioned)
          if (cov_valid) {
            cond_num <- tryCatch({
              kappa(covariance_matrix, exact = TRUE)
            }, error = function(e) Inf)
            
            if (is.infinite(cond_num) || cond_num > 1e12) {
              if (verbose) cat("Warning: Covariance matrix is ill-conditioned (condition number:", cond_num, "), using weighted least squares instead\n")
              cov_valid <- FALSE
            }
          }
          
          # Check if matrix is positive definite
          if (cov_valid) {
            eigen_vals <- tryCatch({
              eigen(covariance_matrix, only.values = TRUE)$values
            }, error = function(e) NULL)
            
            if (is.null(eigen_vals) || any(eigen_vals <= 0)) {
              if (verbose) cat("Warning: Covariance matrix is not positive definite, using weighted least squares instead\n")
              cov_valid <- FALSE
            }
          }
          
          if (cov_valid) {
            if (verbose) cat("Fitting quadratic model with covariance-aware GLS\n")
            
            # Design matrix for quadratic model
            X_design <- cbind(1, horizons, horizons^2)
            
            # GLS: β = (X' Σ^-1 X)^-1 X' Σ^-1 y
            # where Σ is the covariance matrix
            # Use tryCatch for matrix inversion with fallback
            Sigma_inv <- tryCatch({
              solve(covariance_matrix)
            }, error = function(e) {
              if (verbose) cat("Warning: Could not invert covariance matrix, using weighted least squares instead\n")
              return(NULL)
            })
            
            if (!is.null(Sigma_inv)) {
              Xt_Sigma_inv <- t(X_design) %*% Sigma_inv
              beta_gls <- solve(Xt_Sigma_inv %*% X_design) %*% Xt_Sigma_inv %*% estimates
              
              # Check if GLS coefficients are reasonable
              # Calculate fitted values to check fit quality
              fitted_check <- X_design %*% beta_gls
              residuals_check <- estimates - fitted_check
              
              # Check if fit is reasonable: R-squared should be > 0.1, residuals shouldn't be huge
              ss_res <- sum(residuals_check^2)
              ss_tot <- sum((estimates - mean(estimates))^2)
              r_squared_check <- 1 - ss_res / ss_tot
              
              # Check if residuals are reasonable (not orders of magnitude larger than estimates)
              max_residual_ratio <- max(abs(residuals_check)) / (max(abs(estimates)) + 1e-10)
              
              # If fit is poor, fall back to weighted least squares
              if (r_squared_check < 0.1 || max_residual_ratio > 10 || any(!is.finite(beta_gls))) {
                if (verbose) cat("Warning: GLS fit is poor (R² =", round(r_squared_check, 3), 
                                ", max residual ratio =", round(max_residual_ratio, 2), 
                                "), falling back to weighted least squares\n")
                cov_valid <- FALSE
              }
            } else {
              cov_valid <- FALSE
            }
          }
          
          if (!cov_valid) {
            # Fall back to weighted least squares
            if (verbose) cat("Falling back to weighted least squares\n")
            quad_model <- lm(estimates ~ horizons + I(horizons^2), weights = 1/se_values^2)
          } else {
          
            # Create fitted values
            fitted_values <- X_design %*% beta_gls
            residuals_gls <- estimates - fitted_values
            
            # Calculate covariance of coefficients
            var_beta <- solve(Xt_Sigma_inv %*% X_design)
            
            # Create model object that works like lm()
            quad_model <- structure(
              list(
                coefficients = structure(as.vector(beta_gls), 
                                       names = c("(Intercept)", "horizons", "I(horizons^2)")),
                fitted.values = as.vector(fitted_values),
                residuals = as.vector(residuals_gls),
                df.residual = length(estimates) - 3,
                rank = 3,  # Number of parameters (intercept, linear, quadratic)
                call = call("gls", formula = estimates ~ horizons + I(horizons^2)),
                model = data.frame(estimates = estimates, horizons = horizons),
                var_beta = var_beta  # Store variance matrix for predict method
              ),
              class = c("gls_model", "lm")
            )
          }
        }
      }, error = function(e) {
        if (verbose) cat("Error fitting quadratic model:", e$message, "\n")
        quad_model <<- NULL
      })
    }
    
    # Initialize half_life variable
    half_life <- NA
    
    # Calculate peak timing if model was successfully fit
    if(is.null(quad_model)) {
      if (verbose) cat("No quadratic model available, skipping peak calculation\n")
      peak_time <- NA
      peak_effect <- NA
    } else {
      peak_coefs <- coef(quad_model)
      
      # Make sure we have valid coefficients
      if(length(peak_coefs) < 3 || is.na(peak_coefs[2]) || is.na(peak_coefs[3]) || peak_coefs[3] == 0) {
        warning("Cannot calculate peak time: insufficient or invalid model coefficients")
        peak_time <- NA
        peak_effect <- NA
      } else {
        # Check if the data pattern is appropriate for peak detection
        # If the quadratic coefficient is positive and linear coefficient is positive, 
        # the curve is always increasing (no peak)
        # If the quadratic coefficient is negative and linear coefficient is negative,
        # the curve is always decreasing (no peak)
        
        if(peak_coefs[3] > 0 && peak_coefs[2] > 0) {
          # Always increasing curve - no peak
          if (verbose) cat("Data shows monotonically increasing trend - no peak exists\n")
          peak_time <- NA
          peak_effect <- NA
        } else if(peak_coefs[3] < 0 && peak_coefs[2] < 0) {
          # Always decreasing curve - no peak
          if (verbose) cat("Data shows monotonically decreasing trend - no peak exists\n")
          peak_time <- NA
          peak_effect <- NA
        } else {
          # Calculate peak time: -b/(2a) for quadratic model y = ax² + bx + c
          peak_time <- -peak_coefs[2] / (2 * peak_coefs[3])
          peak_effect <- predict(quad_model, newdata = data.frame(horizons = peak_time))
          
          # Check if peak_time is valid and within reasonable range
          # Reject peaks that are outside the observed data range (with small buffer)
          data_range <- max(horizons) - min(horizons)
          buffer <- max(10, data_range * 0.1)  # 10 months or 10% of data range, whichever is larger
          
          if(is.na(peak_time) || is.infinite(peak_time) || peak_time < -100 || peak_time > 200) {
            warning("Calculated peak time is invalid or unreasonable, setting to NA")
            peak_time <- NA
            peak_effect <- NA
          } else if(peak_time < min(horizons) - buffer || peak_time > max(horizons) + buffer) {
            warning(paste("Calculated peak time (", round(peak_time, 1), 
                         " months) is far outside the range of observed horizons [", 
                         min(horizons), ", ", max(horizons), "]. Setting to NA."))
            peak_time <- NA
            peak_effect <- NA
          }
        }
      }
    
      # Calculate half-life with error handling
      if(!is.na(peak_time) && !is.na(peak_effect)) {
        predict_fn <- function(x) predict(quad_model, newdata = data.frame(horizons = x)) - (peak_effect/2)
        half_life <- try(uniroot(predict_fn, c(peak_time, max(horizons) + 50))$root - peak_time, silent = TRUE)
        
        if(inherits(half_life, "try-error")) {
          half_life <- NA
          warning("Could not calculate half-life, effect may not decline to half of peak within range")
        }
      } else {
        half_life <- NA
      }
    }
    
    # Generate predictions across full time range if model exists
    if(!is.null(quad_model)) {
      pred_horizons <- seq(min(horizons), max(horizons), length.out = 100)
      pred_effects <- predict(quad_model, newdata = data.frame(horizons = pred_horizons), 
                            se.fit = TRUE)
      
      # Create prediction dataframe
      pred_df <- data.frame(
        horizons = pred_horizons,
        effect = pred_effects$fit,
        lower = pred_effects$fit - 1.96 * pred_effects$se.fit,
        upper = pred_effects$fit + 1.96 * pred_effects$se.fit
      )
    } else {
      # Create a dummy prediction dataframe
      if (verbose) cat("Creating dummy prediction dataframe\n")
      pred_df <- data.frame(
        horizons = seq(min(horizons), max(horizons), length.out = 100),
        effect = rep(mean(estimates), 100),
        lower = rep(mean(estimates) - 0.1, 100),
        upper = rep(mean(estimates) + 0.1, 100)
      )
    }
    
    
    # Plot parametric model with error handling for NA values
    param_plot <- ggplot() +
      geom_ribbon(data = pred_df, aes(x = horizons, ymin = lower, ymax = upper), 
                 alpha = 0.2, fill = "blue") +
      geom_line(data = pred_df, aes(x = horizons, y = effect), color = "blue", linewidth = 1.2) +
      geom_point(data = valid_df, aes(x = horizon_sel, y = .data[[estimate_col]]), 
                size = 3) +
      geom_errorbar(data = valid_df, 
                   aes(x = horizon_sel, 
                       ymin = .data[[estimate_col]] - .data[[se_col]], 
                       ymax = .data[[estimate_col]] + .data[[se_col]]), 
                   width = 2)
    
    # Add peak line and annotation if peak is valid
    if(!is.na(peak_time) && peak_time >= min(horizons) && peak_time <= max(horizons)) {
      param_plot <- param_plot +
        geom_vline(xintercept = peak_time, linetype = "dashed", color = "red") +
        annotate("text", x = peak_time + 5, y = max(pred_df$upper), 
                label = paste("Peak at", round(peak_time, 1), "months"), 
                hjust = 0, color = "red")
    }
    
    # Add title and labels
    param_plot <- param_plot +
      labs(title = paste("Parametric Time-Varying Treatment Effect Model -", result_type),
           subtitle = if(!is.na(peak_time)) {
             paste("Peak effect at", round(peak_time, 1), "months, effect half-life:", 
                  ifelse(is.na(half_life), "Not reached", paste(round(half_life, 1), "months")))
           } else {
             "Peak effect could not be determined"
           },
           x = "Months after treatment",
           y = if (result_type == "SP") "Average Treatment Effect (SP)" else "Average Treatment Effect (RMST)") +
      theme_bw() +
      theme(text = element_text(size = 18))
    
    ggsave(file.path(output_dir, paste0("parametric_temporal_effects_", result_type, ".png")), 
           param_plot, width = 10, height = 7)
    
    # Save parametric model results
    # Handle summary call explicitly to ensure correct method dispatch
    model_summary <- NULL
    if(!is.null(quad_model)) {
      tryCatch({
        if(inherits(quad_model, "gls_model")) {
          model_summary <- summary.gls_model(quad_model)
        } else {
          model_summary <- summary(quad_model)
        }
      }, error = function(e) {
        if (verbose) cat("Warning: Could not create model summary:", e$message, "\n")
        model_summary <<- NULL
      })
    }
    
    # Determine which method was used
    method_used <- if (!is.null(quad_model) && inherits(quad_model, "gls_model")) {
      "GLS (covariance-aware)"
    } else if (!is.null(quad_model)) {
      "WLS (weighted least squares, no covariance)"
    } else {
      "None (model fitting failed)"
    }
    
    param_results <- list(
      model = quad_model,
      summary = model_summary,
      peak_time = peak_time,
      peak_effect = peak_effect,
      half_life = half_life,
      predictions = pred_df,
      method_used = method_used,
      covariance_used = !is.null(quad_model) && inherits(quad_model, "gls_model")
    )
    
    saveRDS(param_results, file.path(output_dir, paste0("parametric_model_results_", result_type, ".rds")))
    write.csv(pred_df, file.path(output_dir, paste0("parametric_predictions_", result_type, ".csv")), row.names = FALSE)
  }
  
  # Method 2: Nonparametric approach using smoothing splines
  if(method[1] == "nonparametric" || length(method) > 1) {
    # Use weights based on standard errors, handling zeros
    if(any(se_values <= 1e-10)) {
      if (verbose) cat("Warning: Some standard errors are zero or very small for nonparametric model, replacing with small positive values\n")
      se_values[se_values <= 1e-10] <- 0.01  # Replace with a small positive value
    }
    weights <- 1/se_values^2
    
    # Fit smoothing spline with cross-validation for optimal smoothing using valid data
    tryCatch({
      # Check if we have enough unique points for a spline
      if(length(unique(horizons)) < 4) {
        if (verbose) cat("Not enough unique horizon values for smoothing spline, using linear interpolation\n")
        # Use linear interpolation instead
        spline_model <- structure(
          list(
            x = horizons,
            y = estimates,
            method = "linear interpolation"
          ),
          class = "simple_interp"
        )
        # Note: predict.simple_interp is defined at top level (below) for S3 dispatch
        # No bootstrap CI for linear interpolation fallback
        pred_grid <- seq(min(horizons), max(horizons), length.out = 100)
        spline_lower <- rep(NA, length(pred_grid))
        spline_upper <- rep(NA, length(pred_grid))
      } else {
        # Use smooth.spline if we have enough unique points
        spline_model <- smooth.spline(horizons, estimates, w = weights, cv = TRUE)

        # Bootstrap confidence bands for the spline (parametric bootstrap)
        # Sample y_i* ~ N(y_i, se_i^2) and refit spline for each replicate
        pred_grid <- seq(min(horizons), max(horizons), length.out = 100)
        n_boot_spline <- 200
        set.seed(42)
        boot_curves <- matrix(NA, nrow = n_boot_spline, ncol = length(pred_grid))

        # Use covariance matrix for correlated bootstrap if available,
        # otherwise fall back to independent sampling per horizon.
        use_cov_boot <- !is.null(covariance_matrix) &&
                        nrow(covariance_matrix) == length(estimates) &&
                        ncol(covariance_matrix) == length(estimates)
        if (use_cov_boot) {
          # Cholesky decomposition for correlated sampling
          L_chol <- tryCatch(t(chol(covariance_matrix)), error = function(e) NULL)
          if (is.null(L_chol)) use_cov_boot <- FALSE
        }

        for (b in 1:n_boot_spline) {
          if (use_cov_boot) {
            # Correlated parametric bootstrap using covariance matrix
            z <- rnorm(length(estimates))
            boot_estimates <- estimates + as.vector(L_chol %*% z)
          } else {
            boot_estimates <- rnorm(length(estimates), mean = estimates, sd = se_values)
          }
          boot_fit <- tryCatch({
            smooth.spline(horizons, boot_estimates, w = weights, cv = TRUE)
          }, error = function(e) {
            tryCatch(smooth.spline(horizons, boot_estimates, w = weights), error = function(e2) NULL)
          })
          if (!is.null(boot_fit)) {
            boot_pred <- predict(boot_fit, pred_grid)
            boot_curves[b, ] <- boot_pred$y
          }
        }

        # Compute pointwise 2.5% and 97.5% quantiles
        n_boot_success <- sum(complete.cases(boot_curves))
        if (n_boot_success >= 50) {
          spline_lower <- apply(boot_curves, 2, quantile, probs = 0.025, na.rm = TRUE)
          spline_upper <- apply(boot_curves, 2, quantile, probs = 0.975, na.rm = TRUE)
          if (verbose) cat("Spline bootstrap CIs computed from", n_boot_success, "successful replicates\n")
        } else {
          if (verbose) cat("Warning: Only", n_boot_success, "successful bootstrap replicates, skipping CIs\n")
          spline_lower <- rep(NA, length(pred_grid))
          spline_upper <- rep(NA, length(pred_grid))
        }
      }

      # Generate predictions
      spline_pred <- predict(spline_model, pred_grid)
      spline_df <- data.frame(
        horizons = spline_pred$x,
        effect = spline_pred$y,
        lower = spline_lower,
        upper = spline_upper
      )

      # Calculate derivative to find peaks and inflection points
      spline_deriv <- predict(spline_model, spline_df$horizons, deriv = 1)
      spline_deriv2 <- predict(spline_model, spline_df$horizons, deriv = 2)

      spline_df$derivative <- spline_deriv$y
      spline_df$derivative2 <- spline_deriv2$y
      
      # Find where derivative crosses zero (peaks/troughs)
      sign_changes <- diff(sign(spline_df$derivative))
      peak_indices <- which(sign_changes < 0) + 1
      trough_indices <- which(sign_changes > 0) + 1
      
      # Only keep peaks/troughs with sufficient magnitude
      if(length(peak_indices) > 0) {
        peak_time_np <- spline_df$horizons[peak_indices[which.max(spline_df$effect[peak_indices])]]
        peak_effect_np <- max(spline_df$effect[peak_indices])
      } else {
        peak_time_np <- NA
        peak_effect_np <- NA
        warning("No peaks detected in nonparametric model")
      }
      
      # acceleration/deceleration phases
      inflection_indices <- which(diff(sign(spline_df$derivative2)) != 0) + 1
      
      #plot nonparametric model
      nonparam_plot <- ggplot()

      # Add confidence band if available
      if (!all(is.na(spline_df$lower))) {
        nonparam_plot <- nonparam_plot +
          geom_ribbon(data = spline_df, aes(x = horizons, ymin = lower, ymax = upper),
                     alpha = 0.2, fill = "blue")
      }

      nonparam_plot <- nonparam_plot +
        geom_line(data = spline_df, aes(x = horizons, y = effect), color = "blue", linewidth = 1.2) +
        geom_point(data = valid_df, aes(x = horizon_sel, y = .data[[estimate_col]]), size = 3) +
        geom_errorbar(data = valid_df,
                     aes(x = horizon_sel,
                         ymin = .data[[estimate_col]] - .data[[se_col]],
                         ymax = .data[[estimate_col]] + .data[[se_col]]), width = 2)
      
      #add peak point if found
      if(!is.na(peak_time_np)) {
        nonparam_plot <- nonparam_plot +
          geom_vline(xintercept = peak_time_np, linetype = "dashed", color = "red") +
          annotate("text", x = peak_time_np + 5, y = max(valid_df[[estimate_col]]), 
                  label = paste("Peak at", round(peak_time_np, 1), "months"), 
                  hjust = 0, color = "red")
      }
      
      #add inflection points if found
      if(length(inflection_indices) > 0) {
        nonparam_plot <- nonparam_plot +
          geom_vline(xintercept = spline_df$horizons[inflection_indices], 
                    linetype = "dotted", color = "darkgreen", alpha = 0.7)
      }
      
      nonparam_plot <- nonparam_plot +
        labs(title = paste("Nonparametric Time-Varying Treatment Effect Model -", result_type),
             subtitle = ifelse(!is.na(peak_time_np), 
                              paste("Peak effect at", round(peak_time_np, 1), "months"), 
                              "No clear peak detected"),
             x = "Months after treatment",
             y = if (result_type == "SP") "Average Treatment Effect (SP)" else "Average Treatment Effect (RMST)") +
        theme_bw() +
        theme(text = element_text(size = 18))
      
      ggsave(file.path(output_dir, paste0("nonparametric_temporal_effects_", result_type, ".png")), 
             nonparam_plot, width = 10, height = 7)
      
      # Save nonparametric model results
      nonparam_results <- list(
        model = spline_model,
        peak_time = peak_time_np,
        peak_effect = peak_effect_np,
        inflection_points = if(exists("inflection_indices")) spline_df$horizons[inflection_indices] else NULL,
        predictions = spline_df
      )
      
      saveRDS(nonparam_results, file.path(output_dir, paste0("nonparametric_model_results_", result_type, ".rds")))
      write.csv(spline_df, file.path(output_dir, paste0("nonparametric_predictions_", result_type, ".csv")), row.names = FALSE)
      
    }, error = function(e) {
      warning("Error in nonparametric modeling: ", e$message)
      nonparam_results <- list(error = e$message)
      saveRDS(nonparam_results, file.path(output_dir, paste0("nonparametric_model_results_error_", result_type, ".rds")))
    })
  }
  
     # Create combined visualization if both models were successful (even if peaks are not detected)
   if(length(method) > 1 && exists("spline_df") && exists("pred_df")) {
    
    combined_plot <- ggplot()

    # Add nonparametric confidence band if available
    if ("lower" %in% colnames(spline_df) && !all(is.na(spline_df$lower))) {
      combined_plot <- combined_plot +
        geom_ribbon(data = spline_df, aes(x = horizons, ymin = lower, ymax = upper),
                   alpha = 0.15, fill = "red")
    }

    # Add parametric confidence band
    combined_plot <- combined_plot +
      geom_ribbon(data = pred_df, aes(x = horizons, ymin = lower, ymax = upper),
                 alpha = 0.15, fill = "blue")

    combined_plot <- combined_plot +
      # Add nonparametric model
      geom_line(data = spline_df, aes(x = horizons, y = effect, color = "Nonparametric"),
               linewidth = 1.2) +
      # Add parametric model
      geom_line(data = pred_df, aes(x = horizons, y = effect, color = "Parametric"),
               linewidth = 1.2) +
      # Add raw data points
      geom_point(data = valid_df, aes(x = horizon_sel, y = .data[[estimate_col]]),
                size = 3, color = "black") +
      geom_errorbar(data = valid_df,
                   aes(x = horizon_sel,
                       ymin = .data[[estimate_col]] - .data[[se_col]],
                       ymax = .data[[estimate_col]] + .data[[se_col]]), width = 2, color = "black")
    
    # Add peak lines if they exist and are within valid range
    if(!is.na(peak_time) && peak_time >= min(horizons) && peak_time <= max(horizons)) {
      combined_plot <- combined_plot +
        geom_vline(xintercept = peak_time, linetype = "dashed", color = "blue")
    }
    
    if(!is.na(peak_time_np) && peak_time_np >= min(horizons) && peak_time_np <= max(horizons)) {
      combined_plot <- combined_plot +
        geom_vline(xintercept = peak_time_np, linetype = "dashed", color = "red")
    }
    
    # Add labels and styling
    combined_plot <- combined_plot +
      scale_color_manual(values = c("Parametric" = "blue", "Nonparametric" = "red"),
                        name = "Model Type") +
      labs(title = paste("Comparison of Time-Varying Treatment Effect Models -", result_type),
                       subtitle = if(!is.na(peak_time) && !is.na(peak_time_np)) {
              paste("Parametric peak at", round(peak_time, 1), 
                    "months, Nonparametric peak at", 
                    round(peak_time_np, 1), "months")
            } else if(!is.na(peak_time)) {
              paste("Parametric peak at", round(peak_time, 1), "months, Nonparametric peak: Not detected")
            } else if(!is.na(peak_time_np)) {
              paste("Parametric peak: Not detected, Nonparametric peak at", round(peak_time_np, 1), "months")
            } else {
              "Peaks could not be determined for either model"
            },
           x = "Months after treatment",
           y = if (result_type == "SP") "Average Treatment Effect (SP)" else "Average Treatment Effect (RMST)") +
      theme_bw() +
      theme(text = element_text(size = 18),
            legend.position = "bottom")
    
    ggsave(file.path(output_dir, paste0("combined_temporal_effects_", result_type, ".png")), 
           combined_plot, width = 12, height = 8)
  }
  
  # Return comprehensive results
  results <- list(
    raw_data = valid_df
  )
  
  if(method[1] == "parametric" || length(method) > 1) {
    if(exists("param_results")) {
      results$parametric <- param_results
    } else {
      results$parametric <- list(error = "Parametric modeling failed")
    }
  }
  
  if(method[1] == "nonparametric" || length(method) > 1) {
    if(exists("nonparam_results")) {
      results$nonparametric <- nonparam_results
    } else {
      results$nonparametric <- list(error = "Nonparametric modeling failed")
    }
  }
  
  # Make sure to close any open graphics devices
  while (dev.cur() > 1) {
    dev.off()
  }
  
  return(results)
}
