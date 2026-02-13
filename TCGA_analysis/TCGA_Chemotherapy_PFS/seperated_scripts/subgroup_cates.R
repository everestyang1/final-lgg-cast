
# Function to calculate and plot subgroup-specific CATEs for Study columns

calculate_subgroup_cates <- function(forest_model, X, W_hat, subgroup_var = "Study", 
                                     test_X = NULL, test_W_hat = NULL,
                                     target_type = "SP", horizon = 36, output_dir = ".", 
                                     verbose = TRUE) {
  # Validate inputs
  stopifnot(!is.null(W_hat), length(W_hat) == nrow(X))
  if (!is.null(test_X)) stopifnot(!is.null(test_W_hat), length(test_W_hat) == nrow(test_X))
  
  cat("Calculating subgroup-specific CATEs for", subgroup_var, "\n")
  require(ggplot2)
  
  # Convert to numeric matrices
  convert_to_numeric <- function(data) {
    if (!is.matrix(data)) data <- as.matrix(data)
    if (!is.numeric(data)) {
      data <- apply(data, 2, as.numeric)
    }
    data
  }
  X <- convert_to_numeric(X)
  if (!is.null(test_X)) test_X <- convert_to_numeric(test_X)
  
  # Validate and find study columns
  study_cols <- grep("^Study_", colnames(X), value = TRUE)
  if (length(study_cols) == 0) stop("No Study_ columns found in the data")
  subgroup_values <- study_cols
  
  if (verbose) {
    cat("Study columns found:", paste(study_cols, collapse = ", "), "\n")
    cat("Dimensions of X:", dim(X), "\n")
  }
  
  # Helper function for weighted calculations
  # NOTE: Removed clipping per Igor's direction (Nov 6, 2025) - use overlap weights instead
  calculate_weighted_effect <- function(predictions, W_hat_sub, variance_estimates) {
    # Per Igor's direction: Don't clip propensity scores
    # Use original propensity scores for weight calculation
    weights <- W_hat_sub * (1 - W_hat_sub)
    weights <- weights / sum(weights)
    ate <- sum(weights * predictions)
    # Standard error of weighted mean: sqrt(sum(weights^2 * variance_estimates))
    # This is correct for weighted averages when weights sum to 1
    se <- sqrt(sum(weights^2 * variance_estimates))
    list(ate = ate, se = se)
  }
  
  # Calculate CATEs for each study
  results <- lapply(subgroup_values, function(study) {
    if (verbose) cat("Processing", study, "\n")
    
    # Training data
    train_idx <- which(X[, study] > 0)
    if (length(train_idx) == 0) stop("No observations found for ", study, " in training data")
    
    X_sub <- X[train_idx, , drop = FALSE]
    train_preds <- predict(forest_model, X_sub, estimate.variance = TRUE)
    train_effect <- calculate_weighted_effect(
      train_preds$predictions, 
      W_hat[train_idx],
      train_preds$variance.estimates
    )
    
    # Test data (optional)
    test_effect <- NULL
    if (!is.null(test_X)) {
      test_idx <- which(test_X[, study] > 0)
      if (length(test_idx) > 0) {
        test_sub <- test_X[test_idx, , drop = FALSE]
        test_preds <- predict(forest_model, test_sub, estimate.variance = TRUE)
        test_effect <- calculate_weighted_effect(
          test_preds$predictions,
          test_W_hat[test_idx],
          test_preds$variance.estimates
        )
      }
    }
    
    list(
      train = list(n = length(train_idx), ate = train_effect$ate, se = train_effect$se),
      test = if (!is.null(test_effect)) list(n = length(test_idx), ate = test_effect$ate, se = test_effect$se) else NULL
    )
  })
  names(results) <- subgroup_values
  
  # Prepare data for plotting
  plot_data <- do.call(rbind, lapply(names(results), function(study) {
    clean_name <- sub("^Study_", "", study)
    train_df <- with(results[[study]]$train, data.frame(
      Subgroup = clean_name, ATE = ate, SE = se, N = n,
      Lower = ate - 1.96 * se, Upper = ate + 1.96 * se,
      DataSet = "Train"
    ))
    
    test_df <- if (!is.null(results[[study]]$test)) {
      with(results[[study]]$test, data.frame(
        Subgroup = clean_name, ATE = ate, SE = se, N = n,
        Lower = ate - 1.96 * se, Upper = ate + 1.96 * se,
        DataSet = "Test"
      ))
    } else NULL
    rbind(train_df, test_df)
  }))
  
  # Save data
  csv_file <- file.path(output_dir, paste0("subgroup_cates_", target_type, "_", horizon, "m.csv"))
  write.csv(plot_data, csv_file, row.names = FALSE)
  if (verbose) cat("Data saved to", csv_file, "\n")
  
  # Prepare labels with n counts
  plot_data$Subgroup <- factor(plot_data$Subgroup, 
                               levels = unique(plot_data$Subgroup[order(plot_data$ATE)]))
  
  p <- ggplot(plot_data, aes(x = Subgroup, y = ATE, color = DataSet)) +
    geom_point(position = position_dodge(width = 0.5), size = 4) +
    geom_errorbar(aes(ymin = Lower, ymax = Upper), 
                  position = position_dodge(width = 0.5), width = 0.2, size = 1) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "darkgray", size = 1) +
    scale_color_manual(values = c("Train" = "blue", "Test" = "red")) +
    coord_flip() +
    labs(
      title = paste("Study-Specific Treatment Effects -", target_type, "at", horizon, "months"),
      x = "", y = paste("Average Treatment Effect (", target_type, ")"),
      caption = "Error bars represent 95% confidence intervals"
    ) +
    theme_bw() +
    theme(
      text = element_text(face = "bold", color = "black"),
      plot.title = element_text(size = 16),
      axis.text = element_text(size = 12),
      legend.position = "bottom"
    ) +
    scale_x_discrete(labels = function(labels) {
      sapply(labels, function(label) {
        n_train <- plot_data$N[plot_data$Subgroup == label & plot_data$DataSet == "Train"]
        n_test <- plot_data$N[plot_data$Subgroup == label & plot_data$DataSet == "Test"]
        if (!is.null(test_X)) {
          paste0(label, "\n(Train n=", n_train, ", Test n=", n_test, ")")
        } else {
          paste0(label, "\n(n=", n_train, ")")
        }
      })
    })
  
  # Save plot
  plot_file <- file.path(output_dir, paste0("subgroup_cates_", target_type, "_", horizon, "m.png"))
  ggsave(plot_file, p, width = 12, height = 8, dpi = 300, bg = "white")
  if (verbose) cat("Plot saved to", plot_file, "\n")
  
  invisible(list(results = results, plot_data = plot_data))
}

