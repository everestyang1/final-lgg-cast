# Validation tests for glioma analysis

# Note: Using convert_to_numeric function from data_preparation.R
# This function is defined in data_preparation.R

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Set null PDF device to prevent Rplots.pdf generation
  pdf(NULL)
}

# Helper: align train/test columns after convert_to_numeric
# model.matrix may produce different dummy columns if factor levels differ
align_train_test_columns <- function(train_X, test_X) {
  train_cols <- colnames(train_X)
  test_cols <- colnames(test_X)
  if (identical(train_cols, test_cols)) return(list(train = train_X, test = test_X))

  all_cols <- union(train_cols, test_cols)
  for (col in setdiff(all_cols, train_cols)) {
    train_X <- cbind(train_X, matrix(0, nrow = nrow(train_X), ncol = 1, dimnames = list(NULL, col)))
  }
  for (col in setdiff(all_cols, test_cols)) {
    test_X <- cbind(test_X, matrix(0, nrow = nrow(test_X), ncol = 1, dimnames = list(NULL, col)))
  }
  train_X <- train_X[, all_cols, drop = FALSE]
  test_X <- test_X[, all_cols, drop = FALSE]
  cat("  Aligned train/test columns:", length(train_cols), "->", length(all_cols),
      "(train),", length(test_cols), "->", length(all_cols), "(test)\n")
  return(list(train = train_X, test = test_X))
}

# =============================================================================
# Test 1: Placebo Test (Treatment Permutation)
#
# Purpose: Verify that the causal survival forest does not detect treatment
# effects when the treatment-outcome relationship is destroyed.
#
# Method: Permute (shuffle) the treatment vector W while keeping outcomes Y
# and covariates X fixed. Since the permuted treatment is independent of
# everything else, the true ATE is zero. A well-behaved estimator should
# produce estimates centered around zero. We use W.hat = 0.5 because the
# permuted treatment is independent of covariates by construction.
#
# Expected result: CATE estimates centered at zero across all horizons.
# =============================================================================
perform_dummy_outcome_tests <- function(trainSet_X, trainSet_W, trainSet_times, trainSet_events,
                                        W_hat_train_adj2,
                                        num_repetitions = 20, n_trees_val = 5000,
                                        seed = 1234, output_dir = ".",
                                        num_threads = max(1, parallel::detectCores() - 2)) {

  # Prevent Rplots.pdf generation
  suppress_pdf()

  cat("=== Placebo Test: Treatment Permutation ===\n")
  cat("Input dimensions: trainSet_X:", dim(trainSet_X)[1], "x", dim(trainSet_X)[2], "\n")
  cat("Number of repetitions:", num_repetitions, "\n")

  set.seed(seed)
  dir.create(output_dir, showWarnings = FALSE)

  # Convert all inputs to numeric
  trainSet_W <- as.numeric(trainSet_W)
  trainSet_times <- as.numeric(trainSet_times)
  trainSet_events <- as.numeric(trainSet_events)
  W_hat_train_adj2 <- as.numeric(W_hat_train_adj2)

  # Convert non-numeric features to numeric
  if (is.matrix(trainSet_X)) {
    trainSet_X <- as.data.frame(trainSet_X)
  }
  trainSet_X <- convert_to_numeric(trainSet_X)

  n_train <- nrow(trainSet_X)
  horizons <- seq(12, 120, by=12)

  # Since permuted treatment is independent of X, true propensity is ~uniform
  W_hat_placebo <- rep(0.5, n_train)

  perform_dummy_test <- function(target) {
    cat("  Running placebo test for target:", target, "\n")
    dummy_results <- data.frame(
      Repetition = integer(),
      Horizon = integer(),
      CATE_Estimate = numeric(),
      Standard_Error = numeric()
    )

    for (rep in 1:num_repetitions) {
      if (rep %% 5 == 0) cat("    Repetition", rep, "of", num_repetitions, "\n")

      # Permute treatment only (replace=FALSE = true permutation)
      # Keep real outcomes and events unchanged
      trainSet_W_permuted <- sample(trainSet_W, length(trainSet_W), replace = FALSE)

      for (horizon in horizons) {
        forest_dummy <- causal_survival_forest(
          X = trainSet_X,
          Y = as.vector(trainSet_times),   # real outcomes
          W = as.numeric(trainSet_W_permuted),   # permuted treatment
          W.hat = as.vector(W_hat_placebo),      # 0.5 (treatment is random after permutation)
          D = as.vector(trainSet_events),  # real event indicators
          num.trees = n_trees_val,
          target = target,
          horizon = horizon,
          seed = seed + rep,
          num.threads = num_threads
        )
        ate_dummy <- average_treatment_effect(forest_dummy)

        if (is.list(ate_dummy)) {
          cate_estimate <- ate_dummy$estimate
          standard_error <- ate_dummy$std.err
        } else if (is.vector(ate_dummy)) {
          cate_estimate <- ate_dummy[1]
          standard_error <- ate_dummy[2]
        }

        dummy_results <- rbind(dummy_results, data.frame(
          Repetition = rep,
          Horizon = horizon,
          CATE_Estimate = cate_estimate,
          Standard_Error = standard_error
        ))
      }
    }

    return(dummy_results)
  }

  # Run for both targets
  dummy_results_SP <- perform_dummy_test("survival.probability")
  dummy_results_RMST <- perform_dummy_test("RMST")

  write.csv(dummy_results_SP, file.path(output_dir, "Dummy_Outcome_SP_Results.csv"), row.names = FALSE)
  write.csv(dummy_results_RMST, file.path(output_dir, "Dummy_Outcome_RMST_Results.csv"), row.names = FALSE)

  create_boxplot <- function(data, y_label, filename) {
    suppress_pdf()
    data$Horizon <- as.factor(data$Horizon)
    p <- ggplot(data, aes(x = Horizon, y = CATE_Estimate, fill = Horizon)) +
      geom_boxplot() +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
      labs(title = "Placebo Test: CATE Estimates with Permuted Treatment",
           x = "Survival time (months)",
           y = y_label) +
      theme_bw() +
      scale_fill_brewer(palette = "Set3") +
      theme(legend.position = "none",
            axis.text = element_text(face = "bold", size = 18),
            axis.title = element_text(face = "bold", size = 20),
            plot.title = element_text(face = "bold", size = 25))
    ggsave(file.path(output_dir, filename), p, width = 10, height = 8, dpi = 600)
  }

  create_boxplot(dummy_results_SP, "Causal effect (SP)", "Dummy_Outcome_SP_Boxplot.png")
  create_boxplot(dummy_results_RMST, "Causal effect (RMST, months)", "Dummy_Outcome_RMST_Boxplot.png")

  cat("=== Placebo test completed ===\n")
  return(list(SP_results = dummy_results_SP, RMST_results = dummy_results_RMST))
}

# =============================================================================
# Test 2: Unobserved Confounder Sensitivity Test
#
# Purpose: Assess how sensitive the treatment effect estimate is to an
# unmeasured confounder of varying strength.
#
# Conditions for the fake confounder U:
#   1. U modifies both treatment assignment and outcome (ln death rate)
#   2. U is correlated with a real feature from the data (default: Age)
#   3. U is unobserved by the model (not included in covariates)
#
# Method: For each confounder strength s in {0.1, 0.3, 0.5}:
#   - Generate U = s * Z_feature + sqrt(1 - s^2) * noise
#     where Z_feature is a standardized real covariate (e.g., Age)
#   - Modify treatment: resample W from Bernoulli(expit(logit(p0) + s * U))
#     so patients with higher U are more likely to receive treatment
#   - Modify outcome: T_confounded = T * exp(-s * U)
#     so patients with higher U have higher hazard (shorter survival)
#   - Fit the causal forest on the confounded data WITHOUT U in covariates
#   - Compare the confounded ATE to the original (unconfounded) ATE
#
# Interpretation: If |ATE_confounded - ATE_original| is small relative to the
# SE, the results are robust to an unmeasured confounder of that strength
# correlated with the specified feature. Large shifts indicate vulnerability.
# =============================================================================
refutation_fake_confounder_tests <- function(trainSet_X, trainSet_W, trainSet_times, trainSet_events,
                                          W_hat_train_adj2, testSet_X, testSet_W, testSet_times,
                                          testSet_events, W_hat_test_adj2,
                                          num_repetitions = 20, n_trees_val = 5000,
                                          confounder_strength = c(0.1, 0.3, 0.5),
                                          correlated_feature = "Age",
                                          seed = 1234, output_dir = ".",
                                          num_threads = max(1, parallel::detectCores() - 2)) {

  suppress_pdf()

  cat("=== Unobserved Confounder Sensitivity Test ===\n")
  cat("Confounder correlated with:", correlated_feature, "\n")
  cat("Confounder strengths:", paste(confounder_strength, collapse = ", "), "\n")
  cat("Number of repetitions:", num_repetitions, "\n")

  set.seed(seed)
  dir.create(output_dir, showWarnings = FALSE)

  # Convert all inputs to numeric
  trainSet_W <- as.numeric(trainSet_W)
  trainSet_times <- as.numeric(trainSet_times)
  trainSet_events <- as.numeric(trainSet_events)
  W_hat_train_adj2 <- as.numeric(W_hat_train_adj2)
  testSet_W <- as.numeric(testSet_W)
  testSet_times <- as.numeric(testSet_times)
  testSet_events <- as.numeric(testSet_events)
  W_hat_test_adj2 <- as.numeric(W_hat_test_adj2)

  # Convert non-numeric features to numeric
  if (is.matrix(trainSet_X)) trainSet_X <- as.data.frame(trainSet_X)
  if (is.matrix(testSet_X)) testSet_X <- as.data.frame(testSet_X)
  trainSet_X <- convert_to_numeric(trainSet_X)
  testSet_X <- convert_to_numeric(testSet_X)
  aligned <- align_train_test_columns(trainSet_X, testSet_X)
  trainSet_X <- aligned$train
  testSet_X <- aligned$test

  horizons <- seq(12, 120, by = 12)
  n_train <- nrow(trainSet_X)

  # Get the standardized feature that U will be correlated with
  get_feature_std <- function(X, feature_name) {
    if (feature_name %in% colnames(X)) {
      vals <- as.numeric(X[, feature_name])
      vals_std <- (vals - mean(vals, na.rm = TRUE)) / max(sd(vals, na.rm = TRUE), 1e-10)
      cat("  Using feature '", feature_name, "' (mean=", round(mean(vals, na.rm=TRUE), 2),
          ", sd=", round(sd(vals, na.rm=TRUE), 2), ")\n")
      return(vals_std)
    } else {
      # Fallback: try to find a similar feature name
      candidates <- grep(feature_name, colnames(X), value = TRUE, ignore.case = TRUE)
      if (length(candidates) > 0) {
        cat("  Feature '", feature_name, "' not found, using '", candidates[1], "'\n")
        vals <- as.numeric(X[, candidates[1]])
        return((vals - mean(vals, na.rm = TRUE)) / max(sd(vals, na.rm = TRUE), 1e-10))
      }
      warning("Feature '", feature_name, "' not found. Using random noise instead.")
      return(rnorm(nrow(X)))
    }
  }

  feature_train <- get_feature_std(trainSet_X, correlated_feature)

  # Generate unobserved confounder U
  # U = strength * feature_std + sqrt(1 - strength^2) * noise
  # This gives cor(U, feature) ≈ strength
  generate_confounder <- function(feature_std, strength) {
    n <- length(feature_std)
    U <- strength * feature_std + sqrt(max(0, 1 - strength^2)) * rnorm(n)
    return(as.vector(scale(U)))
  }

  # Modify treatment assignment based on U
  # Shift log-odds of treatment by strength * U
  modify_treatment <- function(W, U, strength) {
    n <- length(W)
    base_rate <- mean(W)
    base_logodds <- log(base_rate / (1 - base_rate))
    # New probability of treatment shifted by U
    new_prob <- plogis(base_logodds + strength * U)
    W_modified <- rbinom(n, 1, new_prob)
    return(as.numeric(W_modified))
  }

  # Modify survival times based on U (via ln death rate / hazard)
  # Higher U → higher hazard → shorter survival: T_new = T * exp(-strength * U)
  modify_outcome <- function(Y_times, U, strength) {
    time_multiplier <- exp(-strength * U)
    Y_modified <- Y_times * time_multiplier
    # Ensure positive times
    Y_modified[Y_modified <= 0] <- min(Y_times[Y_times > 0]) * 0.01
    return(as.numeric(Y_modified))
  }

  # First, compute original (unconfounded) ATEs at each horizon (once, not repeated)
  cat("  Computing original (unconfounded) ATEs...\n")
  original_ates <- list()
  for (target in c("survival.probability", "RMST")) {
    original_ates[[target]] <- data.frame(Horizon = integer(), ATE = numeric(), SE = numeric())
    for (horizon in horizons) {
      original_forest <- causal_survival_forest(
        X = trainSet_X,
        Y = as.vector(trainSet_times),
        W = as.numeric(trainSet_W),
        D = as.vector(trainSet_events),
        W.hat = as.vector(W_hat_train_adj2),
        num.trees = n_trees_val,
        target = target,
        horizon = horizon,
        seed = seed,
        num.threads = num_threads
      )
      pred_original <- predict(original_forest, testSet_X, estimate.variance = TRUE)
      ate_orig <- mean(pred_original$predictions)
      n_test <- length(pred_original$predictions)
      se_orig <- sqrt(mean(pred_original$variance.estimates) / n_test)
      original_ates[[target]] <- rbind(original_ates[[target]],
                                       data.frame(Horizon = horizon, ATE = ate_orig, SE = se_orig))
    }
    cat("  Original ATEs computed for", target, "\n")
  }

  # Now run confounded scenarios
  results <- data.frame(
    Repetition = integer(),
    Horizon = integer(),
    Strength = numeric(),
    Target = character(),
    Original_ATE = numeric(),
    Confounded_ATE = numeric(),
    ATE_Difference = numeric(),
    Original_SE = numeric(),
    Confounded_SE = numeric()
  )

  for (strength in confounder_strength) {
    cat("  Processing confounder strength:", strength, "\n")
    for (rep in 1:num_repetitions) {
      if (rep %% 5 == 0) cat("    Repetition", rep, "of", num_repetitions, "\n")

      # Generate unobserved confounder (correlated with feature)
      U_train <- generate_confounder(feature_train, strength)

      # Modify treatment and outcome based on U
      W_confounded <- modify_treatment(trainSet_W, U_train, strength)
      Y_confounded <- modify_outcome(trainSet_times, U_train, strength)

      # Update censoring indicators: if the modified survival time moves an
      # observation past/before the original censoring boundary, adjust D.
      # For censored obs (D=0): if Y_confounded < original time, the event
      # may now precede censoring, but we conservatively keep D unchanged
      # since we don't know the true event time.
      # For events (D=1): always keep D=1 (event still occurred).
      D_confounded <- trainSet_events  # Keep original censoring indicators

      for (horizon in horizons) {
        for (target in c("survival.probability", "RMST")) {

          # Fit forest on confounded data WITHOUT U in covariates (U is unobserved)
          confounded_forest <- causal_survival_forest(
            X = trainSet_X,                     # original covariates, no U
            Y = as.vector(Y_confounded),        # modified outcome
            W = as.numeric(W_confounded),        # modified treatment
            D = as.vector(D_confounded),         # censoring indicator
            W.hat = as.vector(W_hat_train_adj2), # propensity from original data
            num.trees = n_trees_val,
            target = target,
            horizon = horizon,
            seed = seed + rep,
            num.threads = num_threads
          )

          # Predict on test set (unmodified)
          pred_confounded <- predict(confounded_forest, testSet_X, estimate.variance = TRUE)
          ate_confounded <- mean(pred_confounded$predictions)
          n_test <- length(pred_confounded$predictions)
          se_confounded <- sqrt(mean(pred_confounded$variance.estimates) / n_test)

          # Look up original ATE for this horizon/target
          orig_row <- original_ates[[target]][original_ates[[target]]$Horizon == horizon, ]

          results <- rbind(results, data.frame(
            Repetition = rep,
            Horizon = horizon,
            Strength = strength,
            Target = target,
            Original_ATE = orig_row$ATE,
            Confounded_ATE = ate_confounded,
            ATE_Difference = abs(orig_row$ATE - ate_confounded),
            Original_SE = orig_row$SE,
            Confounded_SE = se_confounded
          ))
        }
      }
    }
  }

  write.csv(results, file.path(output_dir, "fake_confounder_results.csv"), row.names = FALSE)

  # Create plots
  for (target_type in c("survival.probability", "RMST")) {
    suppress_pdf()
    target_data <- subset(results, Target == target_type)

    p <- ggplot(target_data, aes(x = as.factor(Horizon), y = ATE_Difference, fill = as.factor(Strength))) +
      geom_boxplot() +
      facet_wrap(~Strength, labeller = label_both) +
      labs(title = paste("Unobserved Confounder Sensitivity -", target_type),
           subtitle = paste("Confounder correlated with", correlated_feature, "| U modifies treatment & ln(death rate)"),
           x = "Horizon (months)",
           y = "|ATE_original - ATE_confounded|",
           fill = "Confounder\nStrength") +
      theme_bw() +
      theme(
        axis.text = element_text(face = "bold", size = 18),
        axis.title = element_text(face = "bold", size = 20),
        plot.title = element_text(face = "bold", size = 20),
        plot.subtitle = element_text(size = 14),
        legend.title = element_text(face = "bold", size = 18),
        legend.text = element_text(face = "bold", size = 16)
      )

    ggsave(
      file.path(output_dir, paste0("fake_confounder_effects_", tolower(target_type), ".png")),
      p, width = 12, height = 8, dpi = 600
    )
  }

  summary_stats <- results %>%
    group_by(Strength, Target) %>%
    summarise(
      Mean_ATE_Diff = mean(ATE_Difference),
      SD_ATE_Diff = sd(ATE_Difference),
      Max_ATE_Diff = max(ATE_Difference),
      Mean_Original_SE = mean(Original_SE),
      Mean_Confounded_SE = mean(Confounded_SE),
      .groups = "drop"
    )

  write.csv(summary_stats, file.path(output_dir, "fake_confounder_summary.csv"), row.names = FALSE)

  cat("=== Unobserved confounder sensitivity test completed ===\n")
  cat("  Confounder was correlated with:", correlated_feature, "\n")
  return(list(
    detailed_results = results,
    summary_stats = summary_stats,
    original_ates = original_ates,
    correlated_feature = correlated_feature
  ))
}

# =============================================================================
# Test 3: Negative Control Analysis
#
# Sub-test A: Random Treatment Assignment
#   Replace real treatment with a completely random binary vector (coin flip).
#   Since treatment is independent of everything, ATE should be zero.
#   W.hat is set to 0.5 (the true propensity under random assignment).
#
# Sub-test B: Noise Variable Robustness
#   Add 5 random Gaussian noise variables to the covariate matrix while
#   keeping the REAL treatment. If the causal forest is well-specified,
#   irrelevant noise covariates should not change the ATE estimate.
# =============================================================================
run_negative_control_analysis <- function(trainSet_X, trainSet_W, trainSet_times, trainSet_events,
                                         W_hat_train_adj2, testSet_X,
                                         n_trees_val = 5000, output_dir = ".",
                                         seed = 123, num_repetitions = 5,
                                         num_threads = max(1, parallel::detectCores() - 2)) {

  suppress_pdf()
  dir.create(output_dir, showWarnings = FALSE)

  cat("=== Negative Control Analysis ===\n")
  cat("  seed:", seed, "| num_repetitions:", num_repetitions, "\n")

  # Convert all inputs to numeric
  trainSet_W <- as.numeric(trainSet_W)
  trainSet_times <- as.numeric(trainSet_times)
  trainSet_events <- as.numeric(trainSet_events)
  W_hat_train_adj2 <- as.numeric(W_hat_train_adj2)

  if (is.matrix(trainSet_X)) trainSet_X <- as.data.frame(trainSet_X)
  if (is.matrix(testSet_X)) testSet_X <- as.data.frame(testSet_X)
  trainSet_X <- convert_to_numeric(trainSet_X)
  testSet_X <- convert_to_numeric(testSet_X)
  aligned <- align_train_test_columns(trainSet_X, testSet_X)
  trainSet_X <- aligned$train
  testSet_X <- aligned$test

  n_train <- nrow(trainSet_X)
  horizons <- seq(12, 120, by = 12)

  # ---- Sub-test A: Random treatment (ATE should be zero) ----
  cat("  Sub-test A: Random treatment assignment (", num_repetitions, "repetitions)\n")

  neg_control_RMST <- data.frame(Repetition = integer(), Horizon = integer(),
                                  Estimate = numeric(), Standard_Error = numeric())
  neg_control_SP   <- data.frame(Repetition = integer(), Horizon = integer(),
                                  Estimate = numeric(), Standard_Error = numeric())

  for (rep_i in seq_len(num_repetitions)) {
    set.seed(seed + rep_i - 1)
    trainSet_W_random <- as.numeric(sample(c(0, 1), size = n_train, replace = TRUE))
    W_hat_random <- rep(0.5, n_train)

    if (rep_i %% 2 == 0) cat("    Repetition", rep_i, "of", num_repetitions, "\n")

    for (h in horizons) {
      # RMST with random treatment
      forest_neg <- causal_survival_forest(
        X = trainSet_X,
        Y = as.vector(trainSet_times),
        W = trainSet_W_random,
        W.hat = as.vector(W_hat_random),
        D = as.vector(trainSet_events),
        num.trees = n_trees_val,
        target = "RMST",
        horizon = h,
        tune.parameters = "all",
        seed = seed + rep_i,
        num.threads = num_threads
      )
      ate_neg <- average_treatment_effect(forest_neg)
      neg_control_RMST <- rbind(neg_control_RMST,
        data.frame(Repetition = rep_i, Horizon = h,
                   Estimate = ate_neg[1], Standard_Error = ate_neg[2]))

      # SP with random treatment
      forest_neg_sp <- causal_survival_forest(
        X = trainSet_X,
        Y = as.vector(trainSet_times),
        W = trainSet_W_random,
        W.hat = as.vector(W_hat_random),
        D = as.vector(trainSet_events),
        num.trees = n_trees_val,
        target = "survival.probability",
        horizon = h,
        tune.parameters = "all",
        seed = seed + rep_i,
        num.threads = num_threads
      )
      ate_neg_sp <- average_treatment_effect(forest_neg_sp)
      neg_control_SP <- rbind(neg_control_SP,
        data.frame(Repetition = rep_i, Horizon = h,
                   Estimate = ate_neg_sp[1], Standard_Error = ate_neg_sp[2]))
    }
  }

  write.csv(neg_control_RMST, file.path(output_dir, "neg_control_RMST_random_treatment.csv"), row.names = TRUE)
  write.csv(neg_control_SP, file.path(output_dir, "neg_control_SP_random_treatment.csv"), row.names = TRUE)

  cat("  Sub-test A complete: random treatment ATEs saved\n")

  # ---- Sub-test B: Real treatment + noise variables (ATE should be unchanged) ----
  cat("  Sub-test B: Real treatment with noise variables added (", num_repetitions, "repetitions)\n")

  results_noise_RMST <- data.frame(Repetition = integer(), Horizon = integer(),
                                    Estimate = numeric(), Standard_Error = numeric())
  results_noise_SP   <- data.frame(Repetition = integer(), Horizon = integer(),
                                    Estimate = numeric(), Standard_Error = numeric())

  for (rep_i in seq_len(num_repetitions)) {
    set.seed(seed + 333 + rep_i - 1)
    trainSet_X_noise <- trainSet_X
    testSet_X_noise  <- testSet_X
    for (i in 1:5) {
      noise_name <- paste0("NoiseVar_", i)
      trainSet_X_noise <- cbind(trainSet_X_noise, rnorm(nrow(trainSet_X_noise)))
      colnames(trainSet_X_noise)[ncol(trainSet_X_noise)] <- noise_name
      testSet_X_noise <- cbind(testSet_X_noise, rnorm(nrow(testSet_X_noise)))
      colnames(testSet_X_noise)[ncol(testSet_X_noise)] <- noise_name
    }

    if (rep_i %% 2 == 0) cat("    Repetition", rep_i, "of", num_repetitions, "\n")

    for (h in horizons) {
      # RMST with real treatment + noise
      forest_noise <- causal_survival_forest(
        X = trainSet_X_noise,
        Y = as.vector(trainSet_times),
        W = as.numeric(trainSet_W),
        W.hat = as.vector(W_hat_train_adj2),
        D = as.vector(trainSet_events),
        num.trees = n_trees_val,
        target = "RMST",
        horizon = h,
        seed = seed + 333 + rep_i,
        num.threads = num_threads
      )
      ate_noise <- average_treatment_effect(forest_noise)
      if (is.list(ate_noise)) {
        results_noise_RMST <- rbind(results_noise_RMST,
          data.frame(Repetition = rep_i, Horizon = h,
                     Estimate = ate_noise$estimate, Standard_Error = ate_noise$std.err))
      } else {
        results_noise_RMST <- rbind(results_noise_RMST,
          data.frame(Repetition = rep_i, Horizon = h,
                     Estimate = ate_noise[1], Standard_Error = ate_noise[2]))
      }

      # SP with real treatment + noise
      forest_noise_sp <- causal_survival_forest(
        X = trainSet_X_noise,
        Y = as.vector(trainSet_times),
        W = as.numeric(trainSet_W),
        W.hat = as.vector(W_hat_train_adj2),
        D = as.vector(trainSet_events),
        num.trees = n_trees_val,
        target = "survival.probability",
        horizon = h,
        seed = seed + 333 + rep_i,
        num.threads = num_threads
      )
      ate_noise_sp <- average_treatment_effect(forest_noise_sp)
      if (is.list(ate_noise_sp)) {
        results_noise_SP <- rbind(results_noise_SP,
          data.frame(Repetition = rep_i, Horizon = h,
                     Estimate = ate_noise_sp$estimate, Standard_Error = ate_noise_sp$std.err))
      } else {
        results_noise_SP <- rbind(results_noise_SP,
          data.frame(Repetition = rep_i, Horizon = h,
                     Estimate = ate_noise_sp[1], Standard_Error = ate_noise_sp[2]))
      }
    }
  }

  write.csv(results_noise_RMST, file.path(output_dir, "neg_control_RMST_noise_variables.csv"), row.names = TRUE)
  write.csv(results_noise_SP, file.path(output_dir, "neg_control_SP_noise_variables.csv"), row.names = TRUE)

  cat("  Sub-test B complete: noise variable ATEs saved\n")
  cat("=== Negative control analysis completed ===\n")

  return(list(
    rmst_results = neg_control_RMST,
    sp_results = neg_control_SP,
    noise_rmst_results = results_noise_RMST,
    noise_sp_results = results_noise_SP
  ))
}
