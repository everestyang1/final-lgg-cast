# Subgroup CAST curves for visualizing treatment effects across feature combinations
# Plots separate CAST curves for different combinations of features: young/old age, M vs F sex, 
# low/high grade, WT vs mutant IDH status to visualize differences

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  pdf(NULL)
}

# Function to plot subgroup CAST curves
plot_subgroup_cast_curves <- function(forest_models, trainSet_X, testSet_X, 
                                      trainSet_X_numeric = NULL, testSet_X_numeric = NULL,
                                      trainSet_W, testSet_W, W_hat_train, W_hat_test,
                                      horizons, result_type = "RMST",
                                      output_dir = ".", verbose = FALSE) {
  # forest_models: list of causal_survival_forest models (one per horizon)
  # trainSet_X, testSet_X: feature data frames (for filtering by feature values)
  # trainSet_X_numeric, testSet_X_numeric: numeric matrices (for prediction, matching forest training data)
  # trainSet_W, testSet_W: treatment vectors
  # W_hat_train, W_hat_test: propensity scores
  # horizons: vector of horizon values
  # result_type: "SP" or "RMST"
  
  suppress_pdf()
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  if (verbose) cat("Plotting subgroup CAST curves for", result_type, "\n")
  
  # Convert to data frames if needed (for filtering)
  if (is.matrix(trainSet_X)) trainSet_X <- as.data.frame(trainSet_X)
  if (is.matrix(testSet_X)) testSet_X <- as.data.frame(testSet_X)
  
  # Use numeric matrices if provided, otherwise convert
  if (is.null(trainSet_X_numeric)) {
    trainSet_X_numeric <- as.matrix(trainSet_X)
    # Ensure numeric
    if (!is.numeric(trainSet_X_numeric)) {
      trainSet_X_numeric <- matrix(as.numeric(trainSet_X_numeric), nrow = nrow(trainSet_X_numeric), ncol = ncol(trainSet_X_numeric))
    }
  }
  if (is.null(testSet_X_numeric)) {
    testSet_X_numeric <- as.matrix(testSet_X)
    # Ensure numeric
    if (!is.numeric(testSet_X_numeric)) {
      testSet_X_numeric <- matrix(as.numeric(testSet_X_numeric), nrow = nrow(testSet_X_numeric), ncol = ncol(testSet_X_numeric))
    }
  }
  
  # Ensure numeric matrices are truly numeric
  if (!is.numeric(trainSet_X_numeric)) {
    trainSet_X_numeric <- matrix(as.numeric(trainSet_X_numeric), nrow = nrow(trainSet_X_numeric), ncol = ncol(trainSet_X_numeric))
  }
  if (!is.numeric(testSet_X_numeric)) {
    testSet_X_numeric <- matrix(as.numeric(testSet_X_numeric), nrow = nrow(testSet_X_numeric), ncol = ncol(testSet_X_numeric))
  }
  
  # Identify feature columns
  feature_cols <- list()
  
  # Age: young (< median) vs old (>= median)
  if ("Age" %in% colnames(trainSet_X)) {
    age_median <- median(trainSet_X$Age, na.rm = TRUE)
    feature_cols[["Age_Young"]] <- list(
      name = "Age < Median",
      condition = function(x) x$Age < age_median,
      condition_test = function(x) x$Age < age_median
    )
    feature_cols[["Age_Old"]] <- list(
      name = "Age >= Median",
      condition = function(x) x$Age >= age_median,
      condition_test = function(x) x$Age >= age_median
    )
  }
  
  # Sex: M vs F
  if ("Sex" %in% colnames(trainSet_X)) {
    feature_cols[["Sex_Male"]] <- list(
      name = "Male",
      condition = function(x) x$Sex == 1,
      condition_test = function(x) x$Sex == 1
    )
    feature_cols[["Sex_Female"]] <- list(
      name = "Female",
      condition = function(x) x$Sex == 0,
      condition_test = function(x) x$Sex == 0
    )
  }
  
  # Grade: low (2) vs high (3)
  if ("Grade" %in% colnames(trainSet_X)) {
    feature_cols[["Grade_Low"]] <- list(
      name = "Grade 2",
      condition = function(x) x$Grade == 2,
      condition_test = function(x) x$Grade == 2
    )
    feature_cols[["Grade_High"]] <- list(
      name = "Grade 3",
      condition = function(x) x$Grade == 3,
      condition_test = function(x) x$Grade == 3
    )
  }
  
  # IDH: WT vs Mutant
  if ("IDH" %in% colnames(trainSet_X)) {
    # Check if IDH is numeric (0/1) or character
    idh_is_numeric <- is.numeric(trainSet_X$IDH) || is.numeric(testSet_X$IDH)
    
    if (idh_is_numeric) {
      # Numeric: assume 0 = WT, 1 = Mutant (or vice versa - check distribution)
      # Common convention: 0 = WT, 1 = Mutant
      feature_cols[["IDH_WT"]] <- list(
        name = "IDH Wildtype",
        condition = function(x) x$IDH == 0,
        condition_test = function(x) x$IDH == 0
      )
      feature_cols[["IDH_Mutant"]] <- list(
        name = "IDH Mutant",
        condition = function(x) x$IDH == 1,
        condition_test = function(x) x$IDH == 1
      )
    } else {
      # Character: use string matching
      feature_cols[["IDH_WT"]] <- list(
        name = "IDH Wildtype",
        condition = function(x) grepl("wildtype|wt", as.character(x$IDH), ignore.case = TRUE),
        condition_test = function(x) grepl("wildtype|wt", as.character(x$IDH), ignore.case = TRUE)
      )
      feature_cols[["IDH_Mutant"]] <- list(
        name = "IDH Mutant",
        condition = function(x) grepl("mutant|mut", as.character(x$IDH), ignore.case = TRUE),
        condition_test = function(x) grepl("mutant|mut", as.character(x$IDH), ignore.case = TRUE)
      )
    }
  }
  
  if (length(feature_cols) == 0) {
    warning("No recognized feature columns found for subgroup analysis")
    return(NULL)
  }
  
  # Calculate ATE for each subgroup at each horizon
  subgroup_results <- list()
  
  for (subgroup_name in names(feature_cols)) {
    subgroup_info <- feature_cols[[subgroup_name]]
    
    if (verbose) cat("  Processing subgroup:", subgroup_info$name, "\n")
    
    # Filter training and test sets
    train_idx <- which(subgroup_info$condition(trainSet_X))
    test_idx <- which(subgroup_info$condition_test(testSet_X))
    
    if (length(train_idx) < 10 || length(test_idx) < 5) {
      if (verbose) cat("    Skipping - insufficient samples (train:", length(train_idx), ", test:", length(test_idx), ")\n")
      next
    }
    
    # Filter the numeric matrices using the same indices
    trainSet_X_sub <- trainSet_X_numeric[train_idx, , drop = FALSE]
    testSet_X_sub <- testSet_X_numeric[test_idx, , drop = FALSE]
    trainSet_W_sub <- trainSet_W[train_idx]
    testSet_W_sub <- testSet_W[test_idx]
    W_hat_train_sub <- W_hat_train[train_idx]
    W_hat_test_sub <- W_hat_test[test_idx]
    
    # Ensure matrices are numeric (should already be, but double-check)
    if (!is.numeric(trainSet_X_sub)) {
      trainSet_X_sub <- matrix(as.numeric(trainSet_X_sub), nrow = nrow(trainSet_X_sub), ncol = ncol(trainSet_X_sub))
    }
    if (!is.numeric(testSet_X_sub)) {
      testSet_X_sub <- matrix(as.numeric(testSet_X_sub), nrow = nrow(testSet_X_sub), ncol = ncol(testSet_X_sub))
    }
    
    # Handle any NA/Inf values
    if (any(is.na(testSet_X_sub)) || any(!is.finite(testSet_X_sub))) {
      testSet_X_sub[is.na(testSet_X_sub) | !is.finite(testSet_X_sub)] <- 0
    }
    if (any(is.na(trainSet_X_sub)) || any(!is.finite(trainSet_X_sub))) {
      trainSet_X_sub[is.na(trainSet_X_sub) | !is.finite(trainSet_X_sub)] <- 0
    }
    
    # Get ATE estimates at each horizon
    ate_estimates <- numeric(length(horizons))
    se_estimates <- numeric(length(horizons))
    
    for (h_idx in 1:length(horizons)) {
      if (!is.null(forest_models[[h_idx]])) {
        result <- tryCatch({
          # Get predictions for test set
          pred_test <- predict(forest_models[[h_idx]], testSet_X_sub,
                              W.hat = as.vector(W_hat_test_sub),
                              estimate.variance = TRUE)

          # ATE is mean of predictions
          ate_val <- mean(pred_test$predictions, na.rm = TRUE)

          # SE: sqrt(mean(variance_estimates) / n)
          n_test_sub <- length(pred_test$predictions)
          se_val <- sqrt(mean(pred_test$variance.estimates, na.rm = TRUE) / n_test_sub)
          list(ate = ate_val, se = se_val)
        }, error = function(e) {
          if (verbose) cat("    Error at horizon", horizons[h_idx], ":", e$message, "\n")
          list(ate = NA, se = NA)
        })
        ate_estimates[h_idx] <- result$ate
        se_estimates[h_idx] <- result$se
      } else {
        ate_estimates[h_idx] <- NA
        se_estimates[h_idx] <- NA
      }
    }
    
    subgroup_results[[subgroup_name]] <- list(
      name = subgroup_info$name,
      horizons = horizons,
      ate = ate_estimates,
      se = se_estimates,
      n_train = length(train_idx),
      n_test = length(test_idx)
    )
  }
  
  if (length(subgroup_results) == 0) {
    warning("No subgroups with sufficient data")
    return(NULL)
  }
  
  # Create combined plot
  plot_data <- data.frame()
  for (subgroup_name in names(subgroup_results)) {
    sub_data <- subgroup_results[[subgroup_name]]
    plot_data <- rbind(plot_data, data.frame(
      Subgroup = sub_data$name,
      Horizon = sub_data$horizons,
      ATE = sub_data$ate,
      SE = sub_data$se,
      Lower = sub_data$ate - 1.96 * sub_data$se,
      Upper = sub_data$ate + 1.96 * sub_data$se
    ))
  }
  
  # Remove NA rows
  plot_data <- plot_data[complete.cases(plot_data), ]
  
  if (nrow(plot_data) == 0) {
    warning("No valid data for plotting")
    return(NULL)
  }
  
  # Create plot
  p <- ggplot(plot_data, aes(x = Horizon, y = ATE, color = Subgroup, group = Subgroup)) +
    geom_line(size = 1.2) +
    geom_point(size = 3) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = Subgroup), alpha = 0.2, color = NA) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    labs(
      title = paste("Subgroup CAST Curves -", result_type),
      subtitle = "Treatment effects across feature combinations",
      x = "Horizon (months)",
      y = if (result_type == "SP") "Average Treatment Effect (SP)" else "Average Treatment Effect (RMST, months)",
      color = "Subgroup",
      fill = "Subgroup"
    ) +
    theme_bw() +
    theme(
      text = element_text(size = 14),
      legend.position = "right",
      plot.title = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 12)
    ) +
    scale_color_brewer(palette = "Set1") +
    scale_fill_brewer(palette = "Set1")
  
  # Save plot
  plot_filename <- file.path(output_dir, paste0("subgroup_cast_curves_", result_type, ".png"))
  ggsave(plot_filename, p, width = 12, height = 8, dpi = 300)
  
  if (verbose) cat("Saved subgroup CAST curves plot to", plot_filename, "\n")
  
  # Also save data
  data_filename <- file.path(output_dir, paste0("subgroup_cast_curves_", result_type, "_data.csv"))
  write.csv(plot_data, data_filename, row.names = FALSE)
  
  return(list(plot = p, data = plot_data, subgroup_results = subgroup_results))
}

