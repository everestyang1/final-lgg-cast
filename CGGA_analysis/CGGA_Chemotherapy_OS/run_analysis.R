#!/usr/bin/env Rscript

# Analysis script for Treatment=Chemotherapy, Outcome=Overall Survival

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  pdf(NULL)
}

# Note: suppress_pdf() is called within individual plotting functions as needed

# Source all component scripts
source("seperated_scripts/libraries.R")
source("seperated_scripts/utility_functions.R")
source("seperated_scripts/data_preparation.R")
source("seperated_scripts/survival_analysis.R")
source("seperated_scripts/propensity_score.R")
source("seperated_scripts/causal_forests.R")
source("seperated_scripts/time_varying_effects.R")
source("seperated_scripts/validation_tests.R")
source("seperated_scripts/subgroup_cast_curves.R")
source("seperated_scripts/subgroup_cates.R")
# DISABLED: Study sensitivity analysis not relevant when TCGA/CGGA analyzed separately
# source("seperated_scripts/study_sensitivity_analysis.R")

# Set random seed for reproducibility
set.seed(42)

# Debug function
debug_log <- function(message) {
  cat("[DEBUG] ", format(Sys.time(), "%H:%M:%S"), " - ", message, "\n", sep="")
}

DEBUG <- TRUE

# Load the cleaned dataset (CGGA OS only)
if (DEBUG) debug_log("Preparing CGGA dataset and loading cleaned data")
cleaned_data_path <- "cleaned_data_output/imputed_dataset.rds"

if (!file.exists(cleaned_data_path)) {
  cat("Cleaned dataset not found. Harmonizing CGGA and running data cleaning...\n")
  # Harmonize CGGA columns to expected names - use Data/CCGA.csv
  raw_file <- "../../Data/CCGA.csv"
  if (!file.exists(raw_file)) {
    stop("Required dataset not found: ../../Data/CCGA.csv")
  }
  harmonized_csv <- "cleaned_data_output/harmonized_input.csv"
  dir.create("cleaned_data_output", showWarnings = FALSE, recursive = TRUE)
  df <- read.csv(raw_file, stringsAsFactors = FALSE)  # CCGA.csv has proper headers, no skip needed
  # Map columns
  # FIXED: Standardize Grade encoding and extract additional confounders (Connor's comments)
  df$OSmonths <- if ("OS_months" %in% names(df)) suppressWarnings(as.numeric(df$OS_months)) else NA
  df$OSre <- if ("OS_status" %in% names(df)) suppressWarnings(as.numeric(df$OS_status)) else NA
  df$Radiotherapy <- if ("RT" %in% names(df)) suppressWarnings(as.numeric(df$RT)) else NA
  df$Chemotherapy <- if ("Chemo_status" %in% names(df)) suppressWarnings(as.numeric(df$Chemo_status)) else NA
  df$Age <- if ("Age" %in% names(df)) suppressWarnings(as.numeric(df$Age)) else NA
  df$Sex <- if ("Sex" %in% names(df)) suppressWarnings(as.numeric(df$Sex)) else NA  # CCGA uses "Sex" not "Gender"
  # FIXED: Convert Grade from 0/1 to 2/3 to match TCGA encoding (Connor's comment)
  # CGGA Grade: 0 = WHO Grade 2, 1 = WHO Grade 3
  raw_grade <- if ("Grade" %in% names(df)) suppressWarnings(as.numeric(df$Grade)) else NA
  df$Grade <- ifelse(raw_grade == 0, 2, ifelse(raw_grade == 1, 3, NA))
  cat("   ✅ Converted Grade encoding: 0→2, 1→3 (matches TCGA)\n")
  df$IDH <- if ("IDH_mutation_status" %in% names(df)) ifelse(df$IDH_mutation_status == "Mutant", "IDH-mutant", ifelse(df$IDH_mutation_status == "Wildtype", "IDH-wildtype", "Unknown")) else "Unknown"
  # NEW: 1p/19q codeletion status from Subtype (Connor's requested confounder)
  df$Codel_1p19q <- if ("Subtype" %in% names(df)) ifelse(grepl("codel", df$Subtype, ignore.case = TRUE), 1, 0) else NA
  cat("   ✅ Extracted 1p/19q codeletion status (n codeleted =", sum(df$Codel_1p19q == 1, na.rm = TRUE), ")\n")
  # NOTE: CGGA does not have Extent of Resection data - set to NA
  df$EOR <- NA
  cat("   ⚠️  EOR not available in CGGA dataset\n")
  df$Study <- "CGGA"
  # FIXED: Include new confounders in output
  keep <- c("Study","OSmonths","OSre","Radiotherapy","Chemotherapy","Age","Sex","Grade","IDH","Codel_1p19q","EOR")
  write.csv(df[keep], harmonized_csv, row.names = FALSE)
  cat("   ✅ Harmonized CGGA dataset saved with new confounders\n")

  # Run cleaning on harmonized file
  source("analyze_missing_values.R")
  analyze_and_clean_data(harmonized_csv, output_dir = "cleaned_data_output")
}

real_data <- readRDS("cleaned_data_output/imputed_dataset.rds")
cat("Loaded cleaned CGGA data dimensions:", dim(real_data), "\n")

# Analysis settings for this scenario
outcome_type <- "OS"  # Overall Survival
treatment_var <- "Chemotherapy"
include_study <- TRUE

cat("Analysis settings:\n")
cat("- Treatment:", treatment_var, "\n")
cat("- Outcome type:", outcome_type, "\n")
cat("- Include Study as covariate:", include_study, "\n")

# Connor's requested dataset filtering
cat("\n🔍 DATASET FILTERING (Connor's Request)\n")
cat("=====================================\n")

# Apply Connor's dataset filters
filtered_data <- real_data

# Filter 1: Exclude EORTC22033 from OS primary analysis (Connor's request)
if ("Study" %in% names(filtered_data)) {
  eortc22033_count <- sum(filtered_data$Study == "EORTC22033", na.rm = TRUE)
  if (eortc22033_count > 0) {
    filtered_data <- filtered_data[filtered_data$Study != "EORTC22033", ]
    cat("Excluded", eortc22033_count, "EORTC22033 patients from OS primary analysis (PFS-only dataset)\n")
  }
}

# Filter 2: Handle MSKCC bias (Connor's major concern)
if ("Study" %in% names(filtered_data)) {
  mskcc_count <- sum(filtered_data$Study == "MSKCC", na.rm = TRUE)
  if (mskcc_count > 0) {
    cat("⚠️  MSKCC BIAS WARNING: RT only coded if subsequent surgery (", mskcc_count, " patients)\n")
    cat("   - All MSKCC RT patients have progressed by definition\n")
    cat("   - Including MSKCC in sensitivity analysis only\n")
    
    # Create version without MSKCC for primary analysis
    primary_data <- filtered_data[filtered_data$Study != "MSKCC", ]
    cat("Primary analysis excludes MSKCC (", nrow(primary_data), " patients)\n")
  } else {
    primary_data <- filtered_data
  }
} else {
  primary_data <- filtered_data
}

# Connor's requested IDH stratification
cat("\n🧬 IDH STRATIFICATION ANALYSIS (Connor's Request)\n")
cat("================================================\n")

# Check IDH distribution
if ("IDH" %in% names(primary_data)) {
  idh_table <- table(primary_data$IDH, useNA = "ifany")
  cat("IDH Status Distribution:\n")
  print(idh_table)
  
  # Run separate analyses for IDH-mutant and IDH-wildtype
  idh_mutant_data <- primary_data[primary_data$IDH == "IDH-mutant" | primary_data$IDH == "mutant", ]
  idh_wildtype_data <- primary_data[primary_data$IDH == "IDH-wildtype" | primary_data$IDH == "wildtype", ]
  
  cat("\nIDH-Mutant patients:", nrow(idh_mutant_data), "\n")
  cat("IDH-Wildtype patients:", nrow(idh_wildtype_data), "\n")
  
  # Save IDH-stratified datasets
  write.csv(idh_mutant_data, "cleaned_data_output/idh_mutant_dataset.csv", row.names = FALSE)
  write.csv(idh_wildtype_data, "cleaned_data_output/idh_wildtype_dataset.csv", row.names = FALSE)
  
  cat("✅ IDH-stratified datasets saved for molecular heterogeneity analysis\n")
  
  # Run separate analyses for IDH-mutant (primary) and IDH-wildtype (supplement)
  if (nrow(idh_mutant_data) >= 50) {  # Minimum sample size for analysis
    cat("\n🧬 Running IDH-MUTANT analysis (Primary)\n")
    cat("=====================================\n")
    
    # Process IDH-mutant data
    tryCatch({
      prepared_data_idh_mutant <- prepare_cancer_data(idh_mutant_data, 
                                                      outcome_type = outcome_type,
                                                      include_study = include_study,
                                                      treatment_var = treatment_var,
                                                      verbose = DEBUG)
      
      # Save IDH-mutant results
      idh_mutant_output_dir <- "cleaned_data_output/idh_mutant_analysis"
      dir.create(idh_mutant_output_dir, showWarnings = FALSE, recursive = TRUE)
      
      # Run full analysis for IDH-mutant
      cat("Running propensity score analysis for IDH-mutant...\n")
      propensity_results_idh_mutant <- fit_propensity_model(
        trainSet = prepared_data_idh_mutant$trainSet,
        testSet = prepared_data_idh_mutant$testSet,
        seed = 1234,
        output_dir = idh_mutant_output_dir,
        verbose = DEBUG,
        generate_plots = TRUE,
        treatment_var = treatment_var
      )
      
      cat("✅ IDH-mutant analysis completed\n")
      
    }, error = function(e) {
      cat("Error in IDH-mutant analysis:", e$message, "\n")
    })
  }
  
  if (nrow(idh_wildtype_data) >= 50) {  # Minimum sample size for analysis
    cat("\n🧬 Running IDH-WILDTYPE analysis (Supplement)\n")
    cat("=============================================\n")
    
    # Process IDH-wildtype data
    tryCatch({
      prepared_data_idh_wildtype <- prepare_cancer_data(idh_wildtype_data, 
                                                       outcome_type = outcome_type,
                                                       include_study = include_study,
                                                       treatment_var = treatment_var,
                                                       verbose = DEBUG)
      
      # Save IDH-wildtype results
      idh_wildtype_output_dir <- "cleaned_data_output/idh_wildtype_analysis"
      dir.create(idh_wildtype_output_dir, showWarnings = FALSE, recursive = TRUE)
      
      # Run full analysis for IDH-wildtype
      cat("Running propensity score analysis for IDH-wildtype...\n")
      propensity_results_idh_wildtype <- fit_propensity_model(
        trainSet = prepared_data_idh_wildtype$trainSet,
        testSet = prepared_data_idh_wildtype$testSet,
        seed = 1234,
        output_dir = idh_wildtype_output_dir,
        verbose = DEBUG,
        generate_plots = TRUE,
        treatment_var = treatment_var
      )
      
      cat("✅ IDH-wildtype analysis completed\n")
      
    }, error = function(e) {
      cat("Error in IDH-wildtype analysis:", e$message, "\n")
    })
  }
  
} else {
  cat("⚠️  IDH column not found - skipping IDH stratification\n")
}

# Process and split the data (using filtered primary_data without MSKCC)
cat("Processing and splitting data...\n")
if (DEBUG) debug_log("Starting data preparation")
prepared_data <- prepare_cancer_data(primary_data, 
                                    outcome_type = outcome_type,
                                    include_study = include_study,
                                    treatment_var = treatment_var,
                                    verbose = DEBUG)
cat("Data preparation complete.\n")
cat("✅ Using filtered dataset (MSKCC excluded) for primary analysis\n")

# Extract prepared data components
trainSet <- prepared_data$trainSet
testSet <- prepared_data$testSet
trainSet_X_orig <- prepared_data$trainSet_X
trainSet_W_orig <- prepared_data$trainSet_W
trainSet_times_orig <- prepared_data$trainSet_times
trainSet_events_orig <- prepared_data$trainSet_events
trainSet_X <- prepared_data$trainSet_X
trainSet_W <- prepared_data$trainSet_W
trainSet_times <- prepared_data$trainSet_times
trainSet_events <- prepared_data$trainSet_events
testSet_X <- prepared_data$testSet_X
testSet_W <- prepared_data$testSet_W
testSet_times <- prepared_data$testSet_times
testSet_events <- prepared_data$testSet_events
X_matrix_train <- prepared_data$X_matrix_train
Y_vector_train <- prepared_data$Y_vector_train
X_matrix_test <- prepared_data$X_matrix_test

# Run Kaplan-Meier survival analysis
cat("Running Kaplan-Meier analysis...\n")
if (DEBUG) debug_log("Running Kaplan-Meier analysis")
run_kaplan_meier_analysis(trainSet_times_orig, trainSet_events_orig, trainSet_W_orig, 
                         output_dir = "cleaned_data_output", verbose = DEBUG)

# Fit propensity score model
cat("Fitting propensity score model...\n")
if (DEBUG) debug_log("Fitting propensity score model")
propensity_results <- fit_propensity_model(trainSet, testSet,
                                         output_dir = "cleaned_data_output/propensity_score_output",
                                         verbose = DEBUG,
                                         treatment_var = treatment_var,
                                         outcome_type = outcome_type)

# Extract propensity model results
best_alpha <- propensity_results$best_alpha
optimal_lambda <- propensity_results$optimal_lambda
cv_glmnet_model <- propensity_results$cv_glmnet_model
trainSet_with_scores <- propensity_results$trainSet_with_scores
testSet_with_scores <- propensity_results$testSet_with_scores
trainSet_with_scores_filtered <- propensity_results$trainSet_with_scores_filtered
testSet_with_scores_filtered <- propensity_results$testSet_with_scores_filtered
trainSet_X <- propensity_results$trainSet_X
trainSet_W <- propensity_results$trainSet_W
trainSet_times <- propensity_results$trainSet_times
trainSet_events <- propensity_results$trainSet_events
W_hat_train_adj2 <- propensity_results$W_hat_train_adj2
testSet_X <- propensity_results$testSet_X
testSet_W <- propensity_results$testSet_W
testSet_times <- propensity_results$testSet_times
testSet_events <- propensity_results$testSet_events
W_hat_test_adj2 <- propensity_results$W_hat_test_adj2

# Extract overlap weights
overlap_weights_train <- propensity_results$overlap_weights_train
overlap_weights_test <- propensity_results$overlap_weights_test

cat("Propensity score model results:\n")
cat("Best alpha:", best_alpha, "\n")
cat("Optimal lambda:", optimal_lambda, "\n")
cat("Training set size (ALL patients retained):", nrow(trainSet_with_scores_filtered), "\n")
cat("Test set size (ALL patients retained):", nrow(testSet_with_scores_filtered), "\n")
if (!is.null(overlap_weights_train)) {
  cat("✅ Overlap weights available - will use in causal forest\n")
} else {
  cat("⚠️  No overlap weights found - using unweighted analysis\n")
}

# Convert data to matrices for causal forest
m_trainSet_X <- as.matrix(trainSet_X)
m_trainSet_W <- as.matrix(trainSet_W)
m_trainSet_times <- as.matrix(trainSet_times) 
m_trainSet_events <-as.matrix(trainSet_events)
m_testSet_X <-as.matrix(testSet_X)
m_testSet_W <- as.matrix(testSet_W)
m_testSet_times <-as.matrix(testSet_times)
m_testSet_events <- as.matrix(testSet_events)
m_W_hat_train_adj2 <- as.matrix(W_hat_train_adj2)
m_W_hat_test_adj2 <- as.matrix(W_hat_test_adj2)

# Convert overlap weights to vectors (they should already be vectors, but ensure)
m_overlap_weights_train <- if (!is.null(overlap_weights_train)) as.vector(overlap_weights_train) else NULL
m_overlap_weights_test <- if (!is.null(overlap_weights_test)) as.vector(overlap_weights_test) else NULL

# Run causal forests with overlap weights
cat("Running causal forests with overlap weights...\n")
if (DEBUG) debug_log("Running causal forests with overlap weights")
CSF_results <- implement_causal_forests(
  m_trainSet_X, m_trainSet_W, m_trainSet_times, m_trainSet_events,
  m_testSet_X, m_testSet_W, m_testSet_times, m_testSet_events,
  m_W_hat_train_adj2, m_W_hat_test_adj2,
  m_overlap_weights_train = m_overlap_weights_train,
  m_overlap_weights_test = m_overlap_weights_test,
  output_dir = "cleaned_data_output/causal_forest_results",
  verbose = DEBUG
)

cat("Causal forest results:\n")
print(CSF_results$results_SP)
print(CSF_results$results_RMST)

# Connor's focus on delayed treatment benefit
cat("\n🎯 DELAYED TREATMENT BENEFIT ANALYSIS (Connor's Request)\n")
cat("===============================================\n")
cat("Focusing on delayed/sustained treatment benefit rather than early effects\n")
cat("Using stable, clinically meaningful timepoints (60-96 months)\n")
cat("Framing results as 'windows of maximal benefit' with bootstrap CIs\n")

# Run time-varying effects analysis
# Estimate covariance matrix via bootstrapping for CAST curve fitting
cat("Estimating covariance matrix for CAST curve fitting via bootstrapping...\n")
if (DEBUG) debug_log("Estimating covariance matrix via bootstrapping")

# Get horizons from results
horizons_SP <- CSF_results$results_SP$horizon_sel
horizons_RMST <- CSF_results$results_RMST$horizon_sel

# Estimate covariance for SP
covariance_SP <- NULL
tryCatch({
  if (!is.null(CSF_results$forest_models_SP) && length(CSF_results$forest_models_SP) > 0) {
    covariance_SP <- estimate_covariance_bootstrap(
      forest_models = CSF_results$forest_models_SP,
      testSet_X = m_testSet_X,
      testSet_W = m_testSet_W,
      W_hat_test = m_W_hat_test_adj2,
      horizons = horizons_SP,
      n_bootstrap = 200,
      seed = 42,
      verbose = DEBUG
    )
    if (!is.null(covariance_SP)) {
      cat("Covariance matrix estimated for SP (dimensions:", nrow(covariance_SP), "x", ncol(covariance_SP), ")\n")
    } else {
      cat("Warning: Covariance matrix estimation returned NULL for SP\n")
    }
  } else {
    cat("Warning: No forest models available for SP covariance estimation\n")
  }
}, error = function(e) {
  cat("Warning: Could not estimate covariance for SP:", e$message, "\n")
  cat("  Falling back to weighted least squares (no covariance adjustment)\n")
})

# Estimate covariance for RMST
covariance_RMST <- NULL
tryCatch({
  if (!is.null(CSF_results$forest_models_RMST) && length(CSF_results$forest_models_RMST) > 0) {
    covariance_RMST <- estimate_covariance_bootstrap(
      forest_models = CSF_results$forest_models_RMST,
      testSet_X = m_testSet_X,
      testSet_W = m_testSet_W,
      W_hat_test = m_W_hat_test_adj2,
      horizons = horizons_RMST,
      n_bootstrap = 200,
      seed = 42,
      verbose = DEBUG
    )
    if (!is.null(covariance_RMST)) {
      cat("Covariance matrix estimated for RMST (dimensions:", nrow(covariance_RMST), "x", ncol(covariance_RMST), ")\n")
    } else {
      cat("Warning: Covariance matrix estimation returned NULL for RMST\n")
    }
  } else {
    cat("Warning: No forest models available for RMST covariance estimation\n")
  }
}, error = function(e) {
  cat("Warning: Could not estimate covariance for RMST:", e$message, "\n")
  cat("  Falling back to weighted least squares (no covariance adjustment)\n")
})

# Run time-varying effects analysis with covariance matrix
cat("Running time-varying effects analysis with covariance-aware CAST fitting...\n")
if (DEBUG) debug_log("Running time-varying effects analysis")
time_varying_results_SP <- model_temporal_treatment_effects(
  CSF_results$results_SP,
  method = c("parametric", "nonparametric"),
  output_dir = "cleaned_data_output/time_varying_effects_results",
  result_type = "SP",
  covariance_matrix = covariance_SP,
  verbose = DEBUG
)

# Run time-varying effects analysis for RMST with covariance matrix
cat("Running time-varying effects analysis for RMST with covariance-aware CAST fitting...\n")
if (DEBUG) debug_log("Running time-varying effects analysis for RMST")
time_varying_results_RMST <- model_temporal_treatment_effects(
  CSF_results$results_RMST,
  method = c("parametric", "nonparametric"),
  output_dir = "cleaned_data_output/time_varying_effects_results",
  result_type = "RMST",
  covariance_matrix = covariance_RMST,
  verbose = DEBUG
)

# Create summary of the temporal patterns for SP
# Check if parametric and nonparametric results exist
has_parametric <- !is.null(time_varying_results_SP$parametric) && 
                  !is.null(time_varying_results_SP$parametric$peak_time) &&
                  !is.null(time_varying_results_SP$parametric$peak_effect) &&
                  !is.null(time_varying_results_SP$parametric$half_life)

has_nonparametric <- !is.null(time_varying_results_SP$nonparametric) && 
                     !is.null(time_varying_results_SP$nonparametric$peak_time) &&
                     !is.null(time_varying_results_SP$nonparametric$peak_effect)

# Create data frame with available results
if (has_parametric && has_nonparametric) {
  temporal_patterns_summary <- data.frame(
    Metric = "SP",
    Parametric_Peak_Time = time_varying_results_SP$parametric$peak_time,
    Parametric_Peak_Effect = time_varying_results_SP$parametric$peak_effect,
    Parametric_Half_Life = time_varying_results_SP$parametric$half_life,
    Nonparametric_Peak_Time = time_varying_results_SP$nonparametric$peak_time,
    Nonparametric_Peak_Effect = time_varying_results_SP$nonparametric$peak_effect
  )
} else if (has_parametric) {
  temporal_patterns_summary <- data.frame(
    Metric = "SP",
    Parametric_Peak_Time = time_varying_results_SP$parametric$peak_time,
    Parametric_Peak_Effect = time_varying_results_SP$parametric$peak_effect,
    Parametric_Half_Life = time_varying_results_SP$parametric$half_life,
    Nonparametric_Peak_Time = NA,
    Nonparametric_Peak_Effect = NA
  )
} else if (has_nonparametric) {
  temporal_patterns_summary <- data.frame(
    Metric = "SP",
    Parametric_Peak_Time = NA,
    Parametric_Peak_Effect = NA,
    Parametric_Half_Life = NA,
    Nonparametric_Peak_Time = time_varying_results_SP$nonparametric$peak_time,
    Nonparametric_Peak_Effect = time_varying_results_SP$nonparametric$peak_effect
  )
} else {
  # Create a dummy summary if neither parametric nor nonparametric results are available
  temporal_patterns_summary <- data.frame(
    Metric = "SP",
    Parametric_Peak_Time = NA,
    Parametric_Peak_Effect = NA,
    Parametric_Half_Life = NA,
    Nonparametric_Peak_Time = NA,
    Nonparametric_Peak_Effect = NA
  )
}

# Create RMST summary row
has_parametric_RMST <- !is.null(time_varying_results_RMST$parametric) &&
                       !is.null(time_varying_results_RMST$parametric$peak_time) &&
                       !is.null(time_varying_results_RMST$parametric$peak_effect) &&
                       !is.null(time_varying_results_RMST$parametric$half_life)

has_nonparametric_RMST <- !is.null(time_varying_results_RMST$nonparametric) &&
                          !is.null(time_varying_results_RMST$nonparametric$peak_time) &&
                          !is.null(time_varying_results_RMST$nonparametric$peak_effect)

rmst_row <- data.frame(
  Metric = "RMST",
  Parametric_Peak_Time = if (has_parametric_RMST) time_varying_results_RMST$parametric$peak_time else NA,
  Parametric_Peak_Effect = if (has_parametric_RMST) time_varying_results_RMST$parametric$peak_effect else NA,
  Parametric_Half_Life = if (has_parametric_RMST) time_varying_results_RMST$parametric$half_life else NA,
  Nonparametric_Peak_Time = if (has_nonparametric_RMST) time_varying_results_RMST$nonparametric$peak_time else NA,
  Nonparametric_Peak_Effect = if (has_nonparametric_RMST) time_varying_results_RMST$nonparametric$peak_effect else NA
)

temporal_patterns_summary <- rbind(temporal_patterns_summary, rmst_row)

write.csv(temporal_patterns_summary, "cleaned_data_output/time_varying_effects_summary.csv", row.names = FALSE)

cat("Time-varying effects summary:\n")
print(temporal_patterns_summary)

# Plot subgroup CAST curves
cat("Plotting subgroup CAST curves...\n")
if (DEBUG) debug_log("Plotting subgroup CAST curves")

# Get horizons from results
horizons_SP <- CSF_results$results_SP$horizon_sel
horizons_RMST <- CSF_results$results_RMST$horizon_sel

# Plot for RMST
tryCatch({
  subgroup_cast_RMST <- plot_subgroup_cast_curves(
    forest_models = CSF_results$forest_models_RMST,
    trainSet_X = trainSet_X,
    testSet_X = testSet_X,
    trainSet_X_numeric = m_trainSet_X,
    testSet_X_numeric = m_testSet_X,
    trainSet_W = trainSet_W,
    testSet_W = testSet_W,
    W_hat_train = W_hat_train_adj2,
    W_hat_test = W_hat_test_adj2,
    horizons = horizons_RMST,
    result_type = "RMST",
    output_dir = "cleaned_data_output/subgroup_cast_curves",
    verbose = DEBUG
  )
  cat("✅ Subgroup CAST curves for RMST completed\n")
}, error = function(e) {
  cat("Error plotting subgroup CAST curves for RMST:", e$message, "\n")
})

# Also plot for SP
tryCatch({
  subgroup_cast_SP <- plot_subgroup_cast_curves(
    forest_models = CSF_results$forest_models_SP,
    trainSet_X = trainSet_X,
    testSet_X = testSet_X,
    trainSet_X_numeric = m_trainSet_X,
    testSet_X_numeric = m_testSet_X,
    trainSet_W = trainSet_W,
    testSet_W = testSet_W,
    W_hat_train = W_hat_train_adj2,
    W_hat_test = W_hat_test_adj2,
    horizons = horizons_SP,
    result_type = "SP",
    output_dir = "cleaned_data_output/subgroup_cast_curves",
    verbose = DEBUG
  )
  cat("✅ Subgroup CAST curves for SP completed\n")
}, error = function(e) {
  cat("Error plotting subgroup CAST curves for SP:", e$message, "\n")
})

# Run subgroup CATEs analysis for additional time horizons
cat("Running subgroup CATEs analysis for additional time horizons...\n")
if (DEBUG) debug_log("Running subgroup CATEs analysis for additional time horizons")

# Get the causal forest model for the first horizon (they should all be similar)
if (length(CSF_results$forest_models_SP) > 0) {
  forest_model_SP <- CSF_results$forest_models_SP[[1]]
  forest_model_RMST <- CSF_results$forest_models_RMST[[1]]
  
  # Additional time horizons for subgroup CATEs
  additional_horizons <- c(36, 48, 60, 72, 84, 96, 108, 120)
  
  for (horizon in additional_horizons) {
    cat("Calculating subgroup CATEs for", horizon, "months...\n")
    
    # For SP
    tryCatch({
      calculate_subgroup_cates(
        forest_model_SP, 
        m_trainSet_X, 
        W_hat_train_adj2,
        test_X = m_testSet_X,
        test_W_hat = W_hat_test_adj2,
        target_type = "SP", 
        horizon = horizon, 
        output_dir = "cleaned_data_output/subgroup_cates",
        verbose = DEBUG
      )
    }, error = function(e) {
      cat("Error calculating SP subgroup CATEs for", horizon, "months:", e$message, "\n")
    })
    
    # For RMST
    tryCatch({
      calculate_subgroup_cates(
        forest_model_RMST, 
        m_trainSet_X, 
        W_hat_train_adj2,
        test_X = m_testSet_X,
        test_W_hat = W_hat_test_adj2,
        target_type = "RMST", 
        horizon = horizon, 
        output_dir = "cleaned_data_output/subgroup_cates",
        verbose = DEBUG
      )
    }, error = function(e) {
      cat("Error calculating RMST subgroup CATEs for", horizon, "months:", e$message, "\n")
    })
  }
} else {
  cat("Warning: No causal forest models available for subgroup CATEs analysis\n")
}

# Run validation tests
cat("Running validation tests...\n")
if (DEBUG) debug_log("Running validation tests")

# 1. Dummy outcome tests
cat("Running dummy outcome tests...\n")
if (DEBUG) debug_log("Running dummy outcome tests")
tryCatch({
  dummy_results <- perform_dummy_outcome_tests(
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    W_hat_train_adj2 = W_hat_train_adj2,
    output_dir = "cleaned_data_output/dummy_outcome_results"
  )
  if (!is.null(dummy_results)) {
    cat("✅ Dummy outcome tests completed\n")
  } else {
    cat("⚠️  Warning: Dummy outcome tests returned NULL - check output directory\n")
  }
}, error = function(e) {
  cat("❌ Error in dummy outcome tests:", e$message, "\n")
  cat("   Stack trace:", paste(capture.output(traceback()), collapse = "\n"), "\n")
})

# 2. Fake confounder refutation tests
cat("Running fake confounder refutation tests...\n")
if (DEBUG) debug_log("Running fake confounder refutation tests")
tryCatch({
  fake_confounder_results <- refutation_fake_confounder_tests(
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    W_hat_train_adj2 = W_hat_train_adj2,
    testSet_X = testSet_X,
    testSet_W = testSet_W,
    testSet_times = testSet_times,
    testSet_events = testSet_events,
    W_hat_test_adj2 = W_hat_test_adj2,
    num_repetitions = 20,
    n_trees_val = 5000,
    confounder_strength = c(0.1, 0.3, 0.5),
    seed = 1234,
    output_dir = "cleaned_data_output/fake_confounder_results"
  )
  if (!is.null(fake_confounder_results)) {
    cat("✅ Fake confounder refutation tests completed\n")
  } else {
    cat("⚠️  Warning: Fake confounder tests returned NULL - check output directory\n")
  }
}, error = function(e) {
  cat("❌ Error in fake confounder refutation tests:", e$message, "\n")
  cat("   Stack trace:", paste(capture.output(traceback()), collapse = "\n"), "\n")
})

# 3. Negative control and noise variable tests
cat("Running negative control and noise variable tests...\n")
if (DEBUG) debug_log("Running negative control and noise variable tests")
tryCatch({
  negative_control_results <- run_negative_control_analysis(
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    W_hat_train_adj2 = W_hat_train_adj2,
    testSet_X = testSet_X,
    n_trees_val = 5000,
    output_dir = "cleaned_data_output/negative_control_results"
  )
  if (!is.null(negative_control_results)) {
    cat("✅ Negative control and noise variable tests completed\n")
  } else {
    cat("⚠️  Warning: Negative control tests returned NULL - check output directory\n")
  }
}, error = function(e) {
  cat("❌ Error in negative control tests:", e$message, "\n")
  cat("   Stack trace:", paste(capture.output(traceback()), collapse = "\n"), "\n")
})

# DISABLED: Study sensitivity analysis not relevant when TCGA/CGGA analyzed separately
# cat("Running study sensitivity analysis...\n")
# if (DEBUG) debug_log("Running study sensitivity analysis")
# tryCatch({
#   study_sensitivity_results <- run_study_sensitivity_analysis(
#     real_data,
#     outcome_type = outcome_type,
#     include_chemotherapy = include_chemotherapy,
#     horizons = c(12, 24, 36, 48, 60, 72, 84, 96, 108, 120),
#     output_dir = "cleaned_data_output/sensitivity_analysis",
#     verbose = DEBUG
#   )
#   cat("Study sensitivity analysis complete.\n")
# }, error = function(e) {
#   cat("Error in study sensitivity analysis:", e$message, "\n")
# })

if (DEBUG) debug_log("Analysis complete")
cat("\nAnalysis for Treatment=Chemotherapy, Outcome=OS complete.\n")
cat("Results saved in cleaned_data_output/ directory.\n")

# Delete Rplots.pdf if it exists
if (file.exists("Rplots.pdf")) {
  file.remove("Rplots.pdf")
}
