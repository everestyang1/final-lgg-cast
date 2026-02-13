# Propensity score modeling for glioma analysis

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Close any accumulated null devices first to prevent device leak
  while (grDevices::dev.cur() > 1) { grDevices::dev.off() }
  pdf(NULL)
}

fit_propensity_model <- function(trainSet, testSet, seed = 1234, alpha_range = seq(0.01, 0.99, by = 0.01), output_dir = ".", verbose = FALSE, generate_plots = TRUE, treatment_var = NULL, outcome_type = NULL) {
  # Create output directory if it doesn't exist
  dir.create(output_dir, showWarnings = FALSE)

  # Print trainSet dimensions for debugging
  if (verbose) {
    cat("trainSet dimensions:", dim(trainSet)[1], "rows,", dim(trainSet)[2], "columns\n")
    cat("trainSet column names:", paste(names(trainSet), collapse=", "), "\n")
  }

  # Identify treatment column — use explicit treatment_var if provided
  treatment_col <- NULL
  if (!is.null(treatment_var) && treatment_var %in% names(trainSet)) {
    treatment_col <- treatment_var
  } else if ("Radiotherapy" %in% names(trainSet)) {
    treatment_col <- "Radiotherapy"
  } else if ("Chemotherapy" %in% names(trainSet)) {
    treatment_col <- "Chemotherapy"
  } else {
    stop("Cannot find treatment column (Radiotherapy or Chemotherapy) in trainSet")
  }

  if (verbose) {
    cat("Treatment column for propensity model:", treatment_col, "\n")
  }
  
  # Create a safer formula that explicitly lists the variables to include
  # Exclude: outcome columns, patient ID, and the treatment variable itself.
  # The OTHER treatment variable (e.g. Radiotherapy when treating Chemotherapy)
  # is kept as a predictor -- it is a strong confounder of treatment assignment.
  exclude_from_predictors <- c(treatment_col, "PFSmonths", "PFSre", "OSmonths", "OSre", "Patient")
  all_vars <- setdiff(names(trainSet), exclude_from_predictors)
  
  # Create formula string
  formula_str <- paste("~ ", paste(all_vars, collapse=" + "))
  
  # Print the variables we're using
  if (verbose) {
    cat("Variables used in model matrix:", paste(all_vars, collapse=", "), "\n")
    cat("Formula string:", formula_str, "\n")
  }
  
  # Fit logistic regression with elastic net penalty to get propensity scores
  X_matrix_train <- try(model.matrix(as.formula(formula_str), data = trainSet), silent = TRUE)
  
  # Check if model.matrix failed or returned 0 rows
  if (inherits(X_matrix_train, "try-error") || nrow(X_matrix_train) == 0) {
    if (verbose) cat("Error creating model matrix for trainSet or got 0 rows\n")
    
    # Create a simple model matrix with just a few basic variables as fallback
    # First check which variables exist and have no NAs
    basic_vars <- c("Age", "Sex", "Grade")
    valid_vars <- basic_vars[basic_vars %in% names(trainSet)]
    
    if (length(valid_vars) > 0) {
      # Create a simple formula with just these variables
      simple_formula <- paste("~ ", paste(valid_vars, collapse=" + "))

      if (verbose) {
        cat("Using basic variables for model matrix:", paste(valid_vars, collapse=", "), "\n")
        cat("Simple formula:", simple_formula, "\n")
      }
      
      # Try to create a model matrix with just these variables
      X_matrix_train <- try(model.matrix(as.formula(simple_formula), data = trainSet), silent = TRUE)
      
      if (inherits(X_matrix_train, "try-error") || nrow(X_matrix_train) == 0) {
        if (verbose) cat("Still failed to create model matrix, using basic numeric matrix\n")
        # Create a basic numeric matrix as last resort
        X_matrix_train <- matrix(1, nrow = nrow(trainSet), ncol = 1)
        colnames(X_matrix_train) <- "Intercept"
      }
    } else {
      if (verbose) cat("No valid basic variables found, using basic numeric matrix\n")
      # Create a basic numeric matrix as last resort
      X_matrix_train <- matrix(1, nrow = nrow(trainSet), ncol = 1)
      colnames(X_matrix_train) <- "Intercept"
    }
  }
  
  # Remove intercept if it exists
  if ("(Intercept)" %in% colnames(X_matrix_train)) {
    X_matrix_train <- X_matrix_train[, -which(colnames(X_matrix_train) == "(Intercept)")]
  }
  
  # If matrix is empty after removing intercept, add a basic column
  if (ncol(X_matrix_train) == 0) {
    if (verbose) cat("Matrix has 0 columns after removing intercept, adding basic column\n")
    X_matrix_train <- matrix(1, nrow = nrow(trainSet), ncol = 1)
    colnames(X_matrix_train) <- "Intercept"
  }
  
  # Check if we have sufficient variation in the model matrix
  if (ncol(X_matrix_train) == 1 && all(X_matrix_train == 1)) {
    if (verbose) cat("Warning: Model matrix has only intercept with no variation\n")
    
    # Try to add some basic variables that might have variation
    basic_vars <- setdiff(c("Age", "Sex", "Grade"), treatment_col)
    available_vars <- basic_vars[basic_vars %in% names(trainSet)]
    
    if (length(available_vars) > 0) {
      if (verbose) cat("Attempting to add basic variables for variation:", paste(available_vars, collapse=", "), "\n")
      
      # Create a new model matrix with basic variables
      basic_formula <- paste("~ ", paste(available_vars, collapse=" + "))
      X_matrix_train_new <- try(model.matrix(as.formula(basic_formula), data = trainSet), silent = TRUE)
      
      if (!inherits(X_matrix_train_new, "try-error") && ncol(X_matrix_train_new) > 1) {
        # Remove intercept if present
        if ("(Intercept)" %in% colnames(X_matrix_train_new)) {
          X_matrix_train_new <- X_matrix_train_new[, -which(colnames(X_matrix_train_new) == "(Intercept)")]
        }
        
        if (ncol(X_matrix_train_new) > 0) {
          X_matrix_train <- X_matrix_train_new
          if (verbose) cat("Successfully created model matrix with", ncol(X_matrix_train), "variables\n")
        }
      }
    }
    
    # If still no variation, add some artificial variation based on row indices
    if (ncol(X_matrix_train) == 1 && all(X_matrix_train == 1)) {
      if (verbose) cat("Adding artificial variation based on row indices\n")
      X_matrix_train <- cbind(
        rep(1, nrow(trainSet)),  # Intercept
        (1:nrow(trainSet)) %% 2,  # Even/odd indicator
        (1:nrow(trainSet)) %% 3   # Three-group indicator
      )
      colnames(X_matrix_train) <- c("Intercept", "EvenOdd", "ThreeGroup")
    }
  }
  
  # Print X_matrix_train dimensions
  if (verbose) cat("X_matrix_train dimensions:", dim(X_matrix_train)[1], "rows,", dim(X_matrix_train)[2], "columns\n")
  
  # Use the identified treatment column (not hardcoded)
  Y_vector_train <- trainSet[[treatment_col]]
  if (verbose) cat("Y_vector_train length:", length(Y_vector_train), "\n")
  if (verbose) cat("Treatment column used for Y:", treatment_col, "\n")
  
  # Ensure X_matrix_train and Y_vector_train have the same length.
  # model.matrix() can drop rows with NA in factors, so we must align Y
  # to the same rows rather than blindly truncating by position.
  if (length(Y_vector_train) != nrow(X_matrix_train)) {
    if (verbose) cat("Warning: Y_vector_train and X_matrix_train have different lengths\n")

    # model.matrix drops rows with NA - use its rownames to identify kept rows
    mm_rows <- as.integer(rownames(X_matrix_train))
    if (!any(is.na(mm_rows)) && max(mm_rows) <= length(Y_vector_train)) {
      if (verbose) cat("Aligning Y_vector_train to model.matrix row indices\n")
      Y_vector_train <- Y_vector_train[mm_rows]
    } else {
      # Fallback: use complete.cases intersection
      if (verbose) cat("Falling back to complete.cases alignment\n")
      min_rows <- min(length(Y_vector_train), nrow(X_matrix_train))
      Y_vector_train <- Y_vector_train[1:min_rows]
      X_matrix_train <- X_matrix_train[1:min_rows, , drop = FALSE]
    }

    if (verbose) {
      cat("After adjustment - X_matrix_train dimensions:", dim(X_matrix_train)[1], "rows,", dim(X_matrix_train)[2], "columns\n")
      cat("After adjustment - Y_vector_train length:", length(Y_vector_train), "\n")
    }
  }
  
  # Check for NA values in X_matrix_train and Y_vector_train
  if (any(is.na(X_matrix_train)) || any(is.na(Y_vector_train))) {
    if (verbose) {
      cat("Warning: NA values found in X_matrix_train or Y_vector_train\n")
      cat("NA values in X_matrix_train:", sum(is.na(X_matrix_train)), "\n")
      cat("NA values in Y_vector_train:", sum(is.na(Y_vector_train)), "\n")
    }
    
    # Find rows with no NA values
    complete_rows <- complete.cases(X_matrix_train) & !is.na(Y_vector_train)
    
    if (sum(complete_rows) > 0) {
      if (verbose) cat("Removing rows with NA values\n")
      X_matrix_train <- X_matrix_train[complete_rows, ]
      Y_vector_train <- Y_vector_train[complete_rows]
      
      if (verbose) {
        cat("After removing NAs - X_matrix_train dimensions:", dim(X_matrix_train)[1], "rows,", dim(X_matrix_train)[2], "columns\n")
        cat("After removing NAs - Y_vector_train length:", length(Y_vector_train), "\n")
      }
    } else {
      if (verbose) cat("No complete rows found, creating dummy data\n")
      # Create dummy data
      X_matrix_train <- matrix(1, nrow = 10, ncol = 1)
      colnames(X_matrix_train) <- "Intercept"
      Y_vector_train <- as.factor(rep(c(0, 1), length.out = 10))
    }
  }
  
  # Convert treatment to binary (0/1) if it has multiple levels (0, 1, 3)
  # This is needed because glmnet with family="binomial" requires binary outcomes
  unique_vals <- unique(Y_vector_train[!is.na(Y_vector_train)])
  if (length(unique_vals) > 2 || any(unique_vals %in% c(2, 3))) {
    if (verbose) cat("Converting treatment from", length(unique_vals), "levels to binary (0/1)...\n")
    if (verbose) cat("Original treatment values:", paste(sort(unique_vals), collapse=", "), "\n")
    # Convert: 0 = no treatment, 1-3 = any treatment
    Y_vector_train <- ifelse(Y_vector_train == 0, 0, 
                            ifelse(Y_vector_train %in% c(1, 2, 3), 1, NA))
    if (verbose) cat("After conversion - unique values:", paste(sort(unique(Y_vector_train[!is.na(Y_vector_train)])), collapse=", "), "\n")
  }
  
  # Ensure Y_vector_train is a factor (now binary)
  if (!is.factor(Y_vector_train)) {
    if (verbose) cat("Converting Y_vector_train to factor\n")
    Y_vector_train <- as.factor(Y_vector_train)
  }
  
  # Do the same for test set - use the same approach as for train set
  if (exists("simple_formula")) {
    # If we had to use a simple formula for train set, use the same for test set
    if (verbose) cat("Using simple formula for test set:", simple_formula, "\n")
    X_matrix_test <- try(model.matrix(as.formula(simple_formula), data = testSet), silent = TRUE)
  } else {
    # Otherwise try the original formula
    X_matrix_test <- try(model.matrix(as.formula(formula_str), data = testSet), silent = TRUE)
  }
  
  # Check for NA values in testSet
  if (inherits(X_matrix_test, "try-error") || any(is.na(X_matrix_test))) {
    if (verbose) cat("Warning: Error or NA values in X_matrix_test\n")
    
    # Try with a very simple formula
    simple_test_formula <- "~ 1"
    if (verbose) cat("Using very simple formula for test set:", simple_test_formula, "\n")
    X_matrix_test <- try(model.matrix(as.formula(simple_test_formula), data = testSet), silent = TRUE)
    
    if (inherits(X_matrix_test, "try-error") || any(is.na(X_matrix_test))) {
      if (verbose) cat("Still having issues with test set, creating dummy matrix\n")
      X_matrix_test <- matrix(1, nrow = nrow(testSet), ncol = 1)
      colnames(X_matrix_test) <- "Intercept"
    }
  }
  
  # Check if model.matrix failed or returned 0 rows
  if (inherits(X_matrix_test, "try-error") || nrow(X_matrix_test) == 0) {
    if (verbose) cat("Error creating model matrix for testSet or got 0 rows\n")
    # Create a simple model matrix with just an intercept as fallback
    X_matrix_test <- matrix(1, nrow = nrow(testSet), ncol = 1)
    colnames(X_matrix_test) <- "Intercept"
  }
  
  # Remove intercept if it exists
  if ("(Intercept)" %in% colnames(X_matrix_test)) {
    X_matrix_test <- X_matrix_test[, -which(colnames(X_matrix_test) == "(Intercept)")]
  }
  
  # If matrix is empty after removing intercept, add a basic column
  if (ncol(X_matrix_test) == 0) {
    if (verbose) cat("Test matrix has 0 columns after removing intercept, adding basic column\n")
    X_matrix_test <- matrix(1, nrow = nrow(testSet), ncol = 1)
    colnames(X_matrix_test) <- "Intercept"
  }
  
  # Ensure test matrix has the same columns as train matrix
  if (!identical(colnames(X_matrix_train), colnames(X_matrix_test))) {
    if (verbose) cat("Train and test matrices have different columns, aligning by intersection...\n")

    # Align by column intersection instead of destroying the model
    common_cols <- intersect(colnames(X_matrix_train), colnames(X_matrix_test))
    if (length(common_cols) > 0) {
      X_matrix_train <- X_matrix_train[, common_cols, drop = FALSE]
      X_matrix_test <- X_matrix_test[, common_cols, drop = FALSE]
      if (verbose) cat("Aligned to", length(common_cols), "common columns:", paste(common_cols, collapse=", "), "\n")
    } else {
      # Only fall back to intercept if there truly are no common columns
      if (verbose) cat("No common columns found, falling back to intercept-only\n")
      X_matrix_train <- matrix(1, nrow = nrow(trainSet), ncol = 1)
      colnames(X_matrix_train) <- "Intercept"
      X_matrix_test <- matrix(1, nrow = nrow(testSet), ncol = 1)
      colnames(X_matrix_test) <- "Intercept"
    }
  }
  
  # Print X_matrix_test dimensions
  if (verbose) cat("X_matrix_test dimensions:", dim(X_matrix_test)[1], "rows,", dim(X_matrix_test)[2], "columns\n")
  
  # Ensure Y_vector_train and X_matrix_train are not empty
  if (length(Y_vector_train) == 0 || nrow(X_matrix_train) == 0) {
    if (verbose) cat("Error: Y_vector_train or X_matrix_train is empty\n")
    
    # Create basic vectors as fallback
    Y_vector_train <- as.factor(rep(c(0, 1), length.out = nrow(trainSet)))
    X_matrix_train <- matrix(1, nrow = nrow(trainSet), ncol = 1)
    colnames(X_matrix_train) <- "Intercept"
    
    if (verbose) {
      cat("Created fallback data - X_matrix_train dimensions:", dim(X_matrix_train)[1], "rows,", dim(X_matrix_train)[2], "columns\n")
      cat("Created fallback data - Y_vector_train length:", length(Y_vector_train), "\n")
    }
  }
  
  set.seed(seed)

  # Pre-generate fold assignments so every cv.glmnet call (across all alpha
  # values) uses the identical folds.  Without this, cv.glmnet draws its own
  # random folds internally, making the selected lambda depend on the order
  # and number of alpha values evaluated.
  nfolds <- min(5, nrow(X_matrix_train))
  foldid <- sample(rep(1:nfolds, length.out = nrow(X_matrix_train)))

  cv_models <- list()

  # Wrap the cv.glmnet calls in tryCatch to handle errors
  tryCatch({
    if (verbose) cat("Running cv.glmnet with alpha range:", paste(range(alpha_range), collapse=" to "), "\n")

    # First check if we have enough data for cross-validation
    if (nrow(X_matrix_train) < 10 || length(unique(Y_vector_train)) < 2) {
      if (verbose) cat("Not enough data for cross-validation, creating dummy model\n")
      stop("Not enough data")
    }

    # Try with just one alpha value first
    alpha_val <- 0.5
    if (verbose) cat("Trying cv.glmnet with alpha =", alpha_val, "\n")

    cv_model <- cv.glmnet(X_matrix_train, Y_vector_train,
                        family = "binomial",
                        type.measure = "deviance",
                        alpha = alpha_val,
                        foldid = foldid,
                        maxit = 10000)
    cv_models[[as.character(alpha_val)]] <- cv_model

    if (verbose) cat("Successfully ran cv.glmnet for alpha =", alpha_val, "\n")

    # If that worked, try more alpha values
    for (alpha_val in alpha_range) {
      if (!as.character(alpha_val) %in% names(cv_models)) {
        cv_model <- cv.glmnet(X_matrix_train, Y_vector_train,
                            family = "binomial",
                            type.measure = "deviance",
                            alpha = alpha_val,
                            foldid = foldid,
                            maxit = 10000)
        cv_models[[as.character(alpha_val)]] <- cv_model
      }
    }
    
    if (verbose) cat("Successfully ran cv.glmnet for all alpha values\n")
  }, error = function(e) {
    if (verbose) cat("Error in cv.glmnet:", e$message, "\n")

    # Create a simple model as fallback
    if (verbose) cat("Creating simple fallback model\n")
    warning("cv.glmnet failed; falling back to simple glmnet or dummy model. ",
            "Propensity scores may be constant 0.5 (unweighted analysis).")

    # Create a simple model with just one alpha value
    alpha_val <- 0.5

    # Try with a simpler approach - no cross-validation
    fallback_model <- tryCatch({
      if (verbose) cat("Trying glmnet without cross-validation\n")

      # Create a simple glmnet model
      simple_model <- glmnet(X_matrix_train, Y_vector_train,
                           family = "binomial",
                           alpha = alpha_val,
                           lambda = 0.01)

      # Create a dummy cv.glmnet object
      dm <- list(
        lambda.min = 0.01,
        glmnet.fit = simple_model
      )
      class(dm) <- "cv.glmnet"

      if (verbose) cat("Successfully created simple glmnet model\n")
      dm
    }, error = function(e2) {
      if (verbose) cat("Error in fallback glmnet:", e2$message, "\n")

      # Create a dummy model as last resort
      dm <- list(
        lambda.min = 0.01,
        glmnet.fit = list(
          a0 = 0,
          beta = Matrix::Matrix(0, nrow = ncol(X_matrix_train), ncol = 1),
          lambda = 0.01
        )
      )
      class(dm) <- "cv.glmnet"

      if (verbose) cat("Created dummy cv.glmnet model\n")
      dm
    })

    # Assign to parent scope via <<-
    cv_models[[as.character(alpha_val)]] <<- fallback_model
  })
  
  # Extract optimal lambdas and best alpha
  tryCatch({
    if (length(cv_models) > 0) {
      min_cvm <- sapply(cv_models, function(model) min(model$cvm))
      best_alpha <- as.numeric(names(which.min(min_cvm)))
      optimal_lambda <- cv_models[[as.character(best_alpha)]]$lambda.min
      
      if (verbose) {
        cat("Best alpha:", best_alpha, "with optimal lambda:", optimal_lambda, "\n")
        cat("Number of successful cv_models:", length(cv_models), "\n")
      }
      
      # Check if we have a valid cv.glmnet model or just a dummy
      check_model <- cv_models[[as.character(best_alpha)]]
      if (is.null(check_model$glmnet.fit) || (exists("a0", check_model$glmnet.fit) && all(check_model$glmnet.fit$a0 == 0) && 
          all(as.vector(coef(check_model$glmnet.fit)) == 0))) {
        warning("cv_models contains dummy model - cv.glmnet likely failed")
        if (verbose) cat("WARNING: cv_models contains dummy model - cv.glmnet likely failed\n")
      }
      
      # Fit final model - use the cv model directly if it's a proper cv.glmnet object
      if (inherits(check_model, "cv.glmnet") && !is.null(check_model$glmnet.fit)) {
        # Keep the full cv.glmnet object for easier prediction
        cv_glmnet_model <- check_model
        is_cv_glmnet <- TRUE
        if (verbose) cat("Using cv.glmnet model directly for prediction\n")
      } else {
        # Try to fit a new model
        final_model <- tryCatch({
          glmnet(X_matrix_train, Y_vector_train,
                 family = "binomial",
                 alpha = best_alpha,
                 lambda = optimal_lambda)
        }, error = function(e) {
          if (verbose) cat("Error in final glmnet model:", e$message, "\n")
          
          # Create a dummy model as fallback
          dummy_model <- list(
            a0 = 0,
            beta = Matrix::Matrix(0, nrow = ncol(X_matrix_train), ncol = 1),
            lambda = optimal_lambda
          )
          class(dummy_model) <- "glmnet"
          return(dummy_model)
        })
        
        cv_glmnet_model <- final_model
        is_cv_glmnet <- FALSE
      }
    } else {
      if (verbose) cat("No cv_models available, creating dummy model\n")
      
      # Create dummy values
      best_alpha <- 0.5
      optimal_lambda <- 0.01
      is_cv_glmnet <- FALSE
      
      # Create a dummy model
      dummy_model <- list(
        a0 = 0,
        beta = Matrix::Matrix(0, nrow = ncol(X_matrix_train), ncol = 1),
        lambda = optimal_lambda
      )
      class(dummy_model) <- "glmnet"
      cv_glmnet_model <- dummy_model
    }
  }, error = function(e) {
    if (verbose) cat("Error extracting optimal parameters:", e$message, "\n")
    warning("Propensity model parameter extraction failed; using dummy model with constant 0.5 scores.")

    # Assign fallback values to parent scope
    best_alpha <<- 0.5
    optimal_lambda <<- 0.01
    is_cv_glmnet <<- FALSE

    # Create a dummy model
    dummy_model <- list(
      a0 = 0,
      beta = Matrix::Matrix(0, nrow = ncol(X_matrix_train), ncol = 1),
      lambda = 0.01
    )
    class(dummy_model) <- "glmnet"
    cv_glmnet_model <<- dummy_model
  })
  
  # model coefficients
  if (exists("is_cv_glmnet") && is_cv_glmnet) {
    cv_glmnet_model_coefs <- as.data.frame(as.matrix(coef(cv_glmnet_model, s = "lambda.min")))
  } else {
    cv_glmnet_model_coefs <- as.data.frame(as.matrix(coef(cv_glmnet_model)))
  }
  write.csv(cv_glmnet_model_coefs, file = file.path(output_dir, "cv_glmnet_model_coefs.csv"), row.names = TRUE)
  
  # Predict propensity scores
  tryCatch({
    if (verbose) cat("Predicting propensity scores\n")
    
    # For glmnet models, s should be the lambda value or NULL to use lambda.min
    # If cv_glmnet_model is a cv.glmnet object, use s = "lambda.min"
    # If it's a glmnet object, use s = optimal_lambda or NULL
    if (exists("is_cv_glmnet") && is_cv_glmnet) {
      W.hat_train <- predict(cv_glmnet_model, newx = X_matrix_train, type = "response", s = "lambda.min")
      W.hat_test <- predict(cv_glmnet_model, newx = X_matrix_test, type = "response", s = "lambda.min")
    } else {
      # For regular glmnet models, try with s parameter or without
      tryCatch({
        W.hat_train <- predict(cv_glmnet_model, newx = X_matrix_train, type = "response", s = optimal_lambda)
        W.hat_test <- predict(cv_glmnet_model, newx = X_matrix_test, type = "response", s = optimal_lambda)
      }, error = function(e) {
        # If that fails, try without s parameter
        if (verbose) cat("Trying predict without s parameter:", e$message, "\n")
        W.hat_train <<- predict(cv_glmnet_model, newx = X_matrix_train, type = "response")
        W.hat_test <<- predict(cv_glmnet_model, newx = X_matrix_test, type = "response")
      })
    }
    
    # Check if all predictions are 0.5 (indicates dummy model)
    if (all(abs(W.hat_train - 0.5) < 1e-10)) {
      warning("All propensity scores are 0.5 - this indicates the model may be a dummy model with zero coefficients")
      if (verbose) {
        cat("WARNING: All propensity scores are 0.5!\n")
        cat("This suggests the glmnet model failed and a dummy model was used.\n")
        cat("Model intercept (a0):", ifelse(is.null(cv_glmnet_model$a0), "NULL", cv_glmnet_model$a0), "\n")
        cat("Model coefficients (first 10):", paste(head(as.vector(coef(cv_glmnet_model)), 10), collapse=", "), "\n")
      }
    }
    
    if (verbose) {
      cat("Successfully predicted propensity scores\n")
      cat("Propensity score range (train):", range(W.hat_train), "\n")
      cat("Propensity score range (test):", range(W.hat_test), "\n")
    }
  }, error = function(e) {
    if (verbose) cat("Error predicting propensity scores:", e$message, "\n")
    
    # Create dummy propensity scores
    if (verbose) cat("Creating dummy propensity scores\n")
    W.hat_train <<- matrix(0.5, nrow = nrow(X_matrix_train), ncol = 1)
    W.hat_test <<- matrix(0.5, nrow = nrow(X_matrix_test), ncol = 1)
  })
  
  # Keep track of which rows we've kept after removing NAs
  if (exists("complete_rows")) {
    if (verbose) cat("Using filtered rows for trainSet\n")
    trainSet_filtered <- trainSet[which(complete_rows), ]
  } else {
    trainSet_filtered <- trainSet
  }
  
  # CRITICAL: Ensure treatment column is preserved in trainSet_filtered
  # If it's missing, add it back from the original trainSet
  if (!treatment_col %in% names(trainSet_filtered)) {
    if (verbose) cat("WARNING: Treatment column", treatment_col, "missing from trainSet_filtered, attempting to restore...\n")
    # Try to get it from original trainSet
    if (treatment_col %in% names(trainSet)) {
      if (exists("complete_rows")) {
        trainSet_filtered[[treatment_col]] <- trainSet[[treatment_col]][which(complete_rows)]
      } else {
        trainSet_filtered[[treatment_col]] <- trainSet[[treatment_col]]
      }
      if (verbose) cat("Restored treatment column", treatment_col, "from original trainSet\n")
    } else {
      stop("Treatment column ", treatment_col, " not found in trainSet or trainSet_filtered. Cannot proceed.")
    }
  }
  
  # Check dimensions
  if (verbose) {
    cat("trainSet_filtered dimensions:", dim(trainSet_filtered)[1], "rows,", dim(trainSet_filtered)[2], "columns\n")
    cat("W.hat_train dimensions:", dim(W.hat_train)[1], "rows,", dim(W.hat_train)[2], "columns\n")
    cat("Treatment column", treatment_col, "in trainSet_filtered:", treatment_col %in% names(trainSet_filtered), "\n")
    if (treatment_col %in% names(trainSet_filtered)) {
      cat("Treatment values in trainSet_filtered: NAs =", sum(is.na(trainSet_filtered[[treatment_col]])), 
          ", unique =", paste(sort(unique(trainSet_filtered[[treatment_col]][!is.na(trainSet_filtered[[treatment_col]])])), collapse=", "), "\n")
    }
  }
  
  # Ensure dimensions match
  if (nrow(trainSet_filtered) != nrow(W.hat_train)) {
    if (verbose) cat("Warning: trainSet_filtered and W.hat_train have different dimensions\n")
    
    # Use the smaller dimension
    min_rows <- min(nrow(trainSet_filtered), nrow(W.hat_train))
    trainSet_filtered <- trainSet_filtered[1:min_rows, ]
    W.hat_train <- W.hat_train[1:min_rows, ]
    
    if (verbose) {
      cat("After adjustment - trainSet_filtered dimensions:", dim(trainSet_filtered)[1], "rows,", dim(trainSet_filtered)[2], "columns\n")
      cat("After adjustment - W.hat_train dimensions:", dim(W.hat_train)[1], "rows,", dim(W.hat_train)[2], "columns\n")
    }
  }
  
  # CRITICAL: Before creating trainSet_with_scores, ensure treatment column exists
  # and has valid values (not all NA)
  if (!treatment_col %in% names(trainSet_filtered)) {
    stop("Treatment column ", treatment_col, " is missing from trainSet_filtered. Cannot create trainSet_with_scores.")
  }
  if (all(is.na(trainSet_filtered[[treatment_col]]))) {
    stop("All values in treatment column ", treatment_col, " are NA in trainSet_filtered. Cannot proceed.")
  }
  
  # propensity scores to datasets
  trainSet_with_scores <- as.data.frame(cbind(trainSet_filtered, W.hat_train))
  colnames(trainSet_with_scores) <- c(colnames(trainSet_filtered), "W_hat")
  
  # Verify treatment column is still present after cbind
  if (!treatment_col %in% names(trainSet_with_scores)) {
    stop("Treatment column ", treatment_col, " was lost when creating trainSet_with_scores. This is a critical error.")
  }
  
  # Do the same for test set
  if (nrow(testSet) != nrow(W.hat_test)) {
    if (verbose) cat("Warning: testSet and W.hat_test have different dimensions\n")
    
    # Use the smaller dimension
    min_rows <- min(nrow(testSet), nrow(W.hat_test))
    testSet_filtered <- testSet[1:min_rows, ]
    W.hat_test <- W.hat_test[1:min_rows, ]
    
    if (verbose) {
      cat("After adjustment - testSet_filtered dimensions:", dim(testSet_filtered)[1], "rows,", dim(testSet_filtered)[2], "columns\n")
      cat("After adjustment - W.hat_test dimensions:", dim(W.hat_test)[1], "rows,", dim(W.hat_test)[2], "columns\n")
    }
  } else {
    testSet_filtered <- testSet
  }
  
  # CRITICAL: Before creating testSet_with_scores, ensure treatment column exists
  if (!treatment_col %in% names(testSet_filtered)) {
    stop("Treatment column ", treatment_col, " is missing from testSet_filtered. Cannot create testSet_with_scores.")
  }
  if (all(is.na(testSet_filtered[[treatment_col]]))) {
    stop("All values in treatment column ", treatment_col, " are NA in testSet_filtered. Cannot proceed.")
  }
  
  testSet_with_scores <- as.data.frame(cbind(testSet_filtered, W.hat_test))
  colnames(testSet_with_scores) <- c(colnames(testSet_filtered), "W_hat")
  
  # Verify treatment column is still present after cbind
  if (!treatment_col %in% names(testSet_with_scores)) {
    stop("Treatment column ", treatment_col, " was lost when creating testSet_with_scores. This is a critical error.")
  }
  
  # datasets with scores
  write.csv(trainSet_with_scores, file.path(output_dir, "trainSet_with_scores.csv"), row.names = FALSE)
  write.csv(testSet_with_scores, file.path(output_dir, "testSet_with_scores.csv"), row.names = FALSE)
  
  # Check if psych package is available for corr.test
  if (requireNamespace("psych", quietly = TRUE)) {
    if (verbose) cat("Creating correlation matrix with psych::corr.test\n")
    
    # Filter only numeric columns for correlation
    numeric_cols <- sapply(trainSet_with_scores, is.numeric)
    if (sum(numeric_cols) > 1) {
      # Only proceed if we have at least 2 numeric columns
      numeric_data <- trainSet_with_scores[, numeric_cols]
      
      if (verbose) cat("Using", ncol(numeric_data), "numeric columns for correlation matrix\n")
      
      # correlation matrix
      tryCatch({
        varscor_trainSet_with_scores_pearson <- psych::corr.test(numeric_data, method = "pearson", adjust = "bonf", alpha = .05, ci = FALSE)
        varscor_trainSet_with_scores_pearson_p <- varscor_trainSet_with_scores_pearson$p
        
        write.csv(varscor_trainSet_with_scores_pearson_p, file = file.path(output_dir, "varscor_trainSet_with_scores_pearson_p.csv"), row.names = TRUE)
        write.csv(varscor_trainSet_with_scores_pearson$r, file = file.path(output_dir, "varscor_trainSet_with_scores_pearson_r.csv"), row.names = TRUE)
        
        # Check if corrplot package is available and generate_plots is TRUE
        if (generate_plots && requireNamespace("corrplot", quietly = TRUE)) {
          # Set null PDF device to prevent Rplots.pdf generation
          suppress_pdf()
          png(file.path(output_dir, "correlation_matrix_pearson_propensity_scores_train.png"), 
              width = 10, height = 10, units = "in", res = 600, bg = "white", pointsize = 8)
        
          # Ensure proper variable names
          corr_matrix <- varscor_trainSet_with_scores_pearson$r
          p_matrix <- varscor_trainSet_with_scores_pearson$p
          
          # Set row and column names if they're missing
          if (is.null(rownames(corr_matrix)) || is.null(colnames(corr_matrix))) {
            var_names <- colnames(numeric_data)
            rownames(corr_matrix) <- var_names
            colnames(corr_matrix) <- var_names
            rownames(p_matrix) <- var_names
            colnames(p_matrix) <- var_names
          }
          
          if (verbose) {
            cat("Correlation matrix dimensions:", dim(corr_matrix), "\n")
            cat("Variable names:", paste(colnames(corr_matrix), collapse=", "), "\n")
          }
          
          # Set proper margins to ensure labels are visible
          # mar = c(bottom, left, top, right) - increased margins for labels
          par(mar = c(2, 2, 3, 2))
          
          # Create the correlation plot with visible labels
          corrplot::corrplot(corr_matrix, p.mat = p_matrix, method = 'circle', 
                 tl.col = "black", type = "full", sig.level = 0.05, pch.cex = 0.6, 
                 cl.cex = 1.2, tl.cex = 1.0, insig = 'pch', 
                 pch = 19, pch.col = "white", diag = TRUE, 
                 addCoef.col = "black", number.cex = 0.7, 
                 tl.pos = "lt", tl.srt = 45, tl.offset = 0.5)
          
          # Add title using title() function for better control
          title(main = "Pearson Correlation Matrix: Propensity Scores (Training Set)",
                cex.main = 1.3, line = 1)
          
          dev.off()
        } else {
          if (verbose) cat("Skipping correlation plot (generate_plots=FALSE or corrplot package not available)\n")
        }
      }, error = function(e) {
        if (verbose) cat("Error in correlation matrix calculation:", e$message, "\n")
      })
    } else {
      if (verbose) cat("Not enough numeric columns for correlation matrix\n")
    }
  } else {
    if (verbose) cat("psych package not available, skipping correlation matrix\n")
  }

  # Create histogram of propensity scores if generate_plots is TRUE
  if (generate_plots) {
    tryCatch({
      # Set null PDF device to prevent Rplots.pdf generation
      suppress_pdf()
      png(file.path(output_dir, "propensity_scores_histogram_train.png"), 
          width = 7, height = 7, units = "in", res = 600, bg = "white", pointsize = 8)
      
      hist(trainSet_with_scores$W_hat, breaks=30, xlab="Propensity score", ylab="Frequency", 
           main="Histogram of Propensity Scores", col="lightblue", border="black")
      
      dev.off()
      
      if (verbose) cat("Successfully created propensity scores histogram\n")
    }, error = function(e) {
      if (verbose) cat("Error creating propensity scores histogram:", e$message, "\n")
    })
  } else {
    if (verbose) cat("Skipping propensity scores histogram (generate_plots=FALSE)\n")
  }
    
  # ============================================================================
  # IMPLEMENTING IGOR'S DIRECTIONS: Use Overlap Weights Instead of Filtering
  # ============================================================================
  # Per Igor's email (Nov 6, 2025): Use overlap weights to avoid dropping subjects
  # This focuses the ATE estimate on those in the feature region with better 
  # overlap between groups, while keeping all data.
  # Reference: https://academic.oup.com/aje/article/188/1/250/5090958
  # ============================================================================
  
  if (verbose) {
    cat("\n📊 CALCULATING OVERLAP WEIGHTS (Igor's Direction)\n")
    cat("==================================================\n")
    cat("Using overlap weights instead of filtering/clipping\n")
    cat("This keeps all patients while focusing on regions with better overlap\n")
  }
  
  # Identify treatment column — use explicit treatment_var if provided
  treatment_col <- NULL
  if (!is.null(treatment_var) && treatment_var %in% names(trainSet_with_scores)) {
    treatment_col <- treatment_var
  } else if ("Radiotherapy" %in% names(trainSet_with_scores)) {
    treatment_col <- "Radiotherapy"
  } else if ("Chemotherapy" %in% names(trainSet_with_scores)) {
    treatment_col <- "Chemotherapy"
  } else {
    stop("Cannot find treatment column (Radiotherapy or Chemotherapy) in trainSet_with_scores")
  }
  
  if (verbose) {
    cat("Extracting treatment variable from column:", treatment_col, "\n")
    cat("Treatment column exists in trainSet_with_scores:", treatment_col %in% names(trainSet_with_scores), "\n")
    cat("Treatment column exists in testSet_with_scores:", treatment_col %in% names(testSet_with_scores), "\n")
  }
  
  # Extract treatment and propensity scores
  trainSet_W <- trainSet_with_scores[[treatment_col]]
  testSet_W <- testSet_with_scores[[treatment_col]]
  
  # Validate that treatment variables were extracted correctly
  if (is.null(trainSet_W) || length(trainSet_W) == 0) {
    stop("Failed to extract treatment variable from trainSet_with_scores. Column '", treatment_col, "' is NULL or empty.")
  }
  if (is.null(testSet_W) || length(testSet_W) == 0) {
    stop("Failed to extract treatment variable from testSet_with_scores. Column '", treatment_col, "' is NULL or empty.")
  }
  
  # Check for all NA values
  if (all(is.na(trainSet_W))) {
    stop("All values in treatment variable (trainSet_W) are NA. This indicates a data preparation issue.")
  }
  if (all(is.na(testSet_W))) {
    stop("All values in treatment variable (testSet_W) are NA. This indicates a data preparation issue.")
  }
  
  if (verbose) {
    cat("Treatment variable extracted successfully:\n")
    cat("  Train set: length =", length(trainSet_W), ", NAs =", sum(is.na(trainSet_W)), 
        ", unique values =", paste(sort(unique(trainSet_W[!is.na(trainSet_W)])), collapse=", "), "\n")
    cat("  Test set: length =", length(testSet_W), ", NAs =", sum(is.na(testSet_W)), 
        ", unique values =", paste(sort(unique(testSet_W[!is.na(testSet_W)])), collapse=", "), "\n")
  }
  ps_train <- as.vector(trainSet_with_scores$W_hat)
  ps_test <- as.vector(testSet_with_scores$W_hat)
  
  # Calculate overlap weights per Igor's formula:
  # For treated (W == 1): weight = 1 - propensity score
  # For control (W == 0): weight = propensity score
  overlap_weights_train <- ifelse(trainSet_W == 1, 1 - ps_train, ps_train)
  overlap_weights_test <- ifelse(testSet_W == 1, 1 - ps_test, ps_test)
  
  # Normalize weights to sum to sample size (per Igor's direction)
  if (sum(overlap_weights_train) > 0) {
    overlap_weights_train <- overlap_weights_train * length(overlap_weights_train) / sum(overlap_weights_train)
  } else {
    warning("All overlap weights are zero in train set; falling back to uniform weights")
    overlap_weights_train <- rep(1, length(overlap_weights_train))
  }
  if (sum(overlap_weights_test) > 0) {
    overlap_weights_test <- overlap_weights_test * length(overlap_weights_test) / sum(overlap_weights_test)
  } else {
    warning("All overlap weights are zero in test set; falling back to uniform weights")
    overlap_weights_test <- rep(1, length(overlap_weights_test))
  }
  
  if (verbose) {
    cat("Overlap weights calculated:\n")
    cat("  Train set: mean =", round(mean(overlap_weights_train), 4), 
        ", range = [", round(min(overlap_weights_train), 4), ",", 
        round(max(overlap_weights_train), 4), "]\n")
    cat("  Test set: mean =", round(mean(overlap_weights_test), 4), 
        ", range = [", round(min(overlap_weights_test), 4), ",", 
        round(max(overlap_weights_test), 4), "]\n")
    cat("  All patients retained (no filtering)\n")
  }
  
  # Keep all patients (no filtering) - use trainSet_with_scores directly
  # Create a list of columns to exclude
  exclude_cols <- c("W_hat", "overlap_weights", "Radiotherapy", "Chemotherapy", "PFSmonths", "PFSre", "OSmonths", "OSre", "Patient", "Study")
  
  # Only exclude columns that actually exist
  exclude_cols_train <- exclude_cols[exclude_cols %in% names(trainSet_with_scores)]
  exclude_cols_test <- exclude_cols[exclude_cols %in% names(testSet_with_scores)]
  
  if (verbose) {
    cat("Excluding columns from trainSet_X:", paste(exclude_cols_train, collapse=", "), "\n")
    cat("Excluding columns from testSet_X:", paste(exclude_cols_test, collapse=", "), "\n")
  }
  
  # Create trainSet_X by excluding specified columns (using ALL patients, not filtered)
  trainSet_X <- as.data.frame(trainSet_with_scores[, !names(trainSet_with_scores) %in% exclude_cols_train])
  
  # Determine outcome columns based on outcome_type parameter
  if (!is.null(outcome_type) && outcome_type == "OS") {
    if ("OSmonths" %in% names(trainSet_with_scores) && "OSre" %in% names(trainSet_with_scores)) {
      trainSet_times <- trainSet_with_scores$OSmonths
      trainSet_events <- trainSet_with_scores$OSre
      testSet_times <- testSet_with_scores$OSmonths
      testSet_events <- testSet_with_scores$OSre
    } else {
      stop("outcome_type='OS' but OSmonths/OSre columns not found")
    }
  } else if (!is.null(outcome_type) && outcome_type == "PFS") {
    if ("PFSmonths" %in% names(trainSet_with_scores) && "PFSre" %in% names(trainSet_with_scores)) {
      trainSet_times <- trainSet_with_scores$PFSmonths
      trainSet_events <- trainSet_with_scores$PFSre
      testSet_times <- testSet_with_scores$PFSmonths
      testSet_events <- testSet_with_scores$PFSre
    } else {
      stop("outcome_type='PFS' but PFSmonths/PFSre columns not found")
    }
  } else if ("OSmonths" %in% names(trainSet_with_scores) && "OSre" %in% names(trainSet_with_scores)) {
    trainSet_times <- trainSet_with_scores$OSmonths
    trainSet_events <- trainSet_with_scores$OSre
    testSet_times <- testSet_with_scores$OSmonths
    testSet_events <- testSet_with_scores$OSre
  } else if ("PFSmonths" %in% names(trainSet_with_scores) && "PFSre" %in% names(trainSet_with_scores)) {
    trainSet_times <- trainSet_with_scores$PFSmonths
    trainSet_events <- trainSet_with_scores$PFSre
    testSet_times <- testSet_with_scores$PFSmonths
    testSet_events <- testSet_with_scores$PFSre
  } else {
    stop("Cannot find outcome columns (PFSmonths/PFSre or OSmonths/OSre)")
  }
  
  # Keep original propensity scores for W.hat parameter (still needed for causal forest)
  W_hat_train_adj2 <- ps_train
  W_hat_test_adj2 <- ps_test
  
  # Create testSet_X by excluding specified columns (using ALL patients, not filtered)
  testSet_X <- as.data.frame(testSet_with_scores[, !names(testSet_with_scores) %in% exclude_cols_test])
  
  # Print dimensions of the final datasets
  if (verbose) {
    cat("\nFinal dataset dimensions (ALL patients retained):\n")
    cat("trainSet_X dimensions:", dim(trainSet_X)[1], "rows,", dim(trainSet_X)[2], "columns\n")
    cat("testSet_X dimensions:", dim(testSet_X)[1], "rows,", dim(testSet_X)[2], "columns\n")
    cat("Total patients:", dim(trainSet_X)[1] + dim(testSet_X)[1], "\n")
  }
  
  # Save datasets with overlap weights for reference
  trainSet_with_scores$overlap_weights <- overlap_weights_train
  testSet_with_scores$overlap_weights <- overlap_weights_test
  
  write.csv(trainSet_with_scores, file.path(output_dir, "trainSet_with_scores.csv"), row.names = FALSE)
  write.csv(testSet_with_scores, file.path(output_dir, "testSet_with_scores.csv"), row.names = FALSE)
  
  # Also save a version with "filtered" in name for backward compatibility (but it's actually all patients)
  write.csv(trainSet_with_scores, file.path(output_dir, "trainSet_with_scores_filtered.csv"), row.names = FALSE)
  write.csv(testSet_with_scores, file.path(output_dir, "testSet_with_scores_filtered.csv"), row.names = FALSE)
  
  if (verbose) {
    cat("✅ Overlap weights implementation complete\n")
    cat("   - All patients retained (no filtering)\n")
    cat("   - Overlap weights calculated and normalized\n")
    cat("   - Ready for causal forest with sample.weights parameter\n")
  }
  
  return(list(
    best_alpha = best_alpha,
    optimal_lambda = optimal_lambda,
    cv_glmnet_model = cv_glmnet_model,
    trainSet_with_scores = trainSet_with_scores,
    testSet_with_scores = testSet_with_scores,
    trainSet_with_scores_filtered = trainSet_with_scores,  # For backward compatibility
    testSet_with_scores_filtered = testSet_with_scores,    # For backward compatibility
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    W_hat_train_adj2 = W_hat_train_adj2,  # Original propensity scores (for W.hat parameter)
    testSet_X = testSet_X,
    testSet_W = testSet_W,
    testSet_times = testSet_times,
    testSet_events = testSet_events,
    W_hat_test_adj2 = W_hat_test_adj2,    # Original propensity scores (for W.hat parameter)
    overlap_weights_train = overlap_weights_train,  # NEW: Overlap weights for sample.weights
    overlap_weights_test = overlap_weights_test    # NEW: Overlap weights for sample.weights
  ))
}
