#!/usr/bin/env Rscript

# Analysis script for Treatment=Radiotherapy, Outcome=Progression-Free Survival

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
# DISABLED: Replaced with subgroup CAST curves
# source("seperated_scripts/shap_analysis.R")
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

# Harmonization function to map raw datasets to expected column names
harmonize_dataset <- function(input_csv, study_label, output_dir) {
  cat("🔄 Harmonizing", study_label, "dataset...\n")
  
  # Write directly to output_dir (not a study-specific subdirectory)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  harmonized_csv <- file.path(output_dir, "harmonized_input.csv")
  
  # Read raw dataset
  df <- read.csv(input_csv, stringsAsFactors = FALSE)
  cat("Original", study_label, "dimensions:", dim(df), "\n")
  
  if (study_label == "TCGA") {
    # Check if Igor's annotated dataset exists - use it if available (has Chemo_status with 0-3)
    igor_tcga_file <- "../../Data/TCGA.csv"
    if (file.exists(igor_tcga_file)) {
      cat("📋 Using Igor's annotated TCGA dataset (has Chemo_status 0-3)...\n")
      df_igor <- read.csv(igor_tcga_file, stringsAsFactors = FALSE, skip = 1)
      
      # Map Igor's dataset columns to expected names
      # FIXED: Now extracting 1p/19q codeletion and Extent of Resection (Connor's comment #1)
      df <- data.frame(
        OSmonths = suppressWarnings(as.numeric(df_igor$OverallSurvivalMonths)),
        OSre = if ("OSre" %in% names(df_igor)) suppressWarnings(as.numeric(df_igor$OSre)) else
               ifelse(grepl("^1:|DECEASED", df_igor$OverallSurvivalStatus, ignore.case = TRUE), 1, 0),
        PFSmonths = suppressWarnings(as.numeric(df_igor$ProgressFreeSurvivalMonths)),
        PFSre = if ("PFSre" %in% names(df_igor)) suppressWarnings(as.numeric(df_igor$PFSre)) else
                ifelse(grepl("^1:|PROGRESSION", df_igor$ProgressionFreeStatus, ignore.case = TRUE), 1, 0),
        Radiotherapy = if ("RTrecode" %in% names(df_igor)) suppressWarnings(as.numeric(df_igor$RTrecode)) else
                       ifelse(df_igor$RadiationTherapy == "Yes", 1, 0),
        Chemotherapy = suppressWarnings(as.numeric(df_igor$Chemo)),  # This is the 0-3 status!
        Age = suppressWarnings(as.numeric(df_igor$DiagnosisAge)),
        Sex = ifelse(df_igor$Sex == "Male", 1, 0),
        Grade = suppressWarnings(as.numeric(df_igor$Grade)),
        IDH = ifelse(grepl("IDHmut", df_igor$Subtype), "IDH-mutant",
                    ifelse(grepl("IDHwt", df_igor$Subtype), "IDH-wildtype", "Unknown")),
        # NEW: 1p/19q codeletion status from Subtype (Connor's requested confounder)
        Codel_1p19q = ifelse(grepl("codel", df_igor$Subtype, ignore.case = TRUE), 1, 0),
        # NEW: Extent of Resection from Surg column (Connor's requested confounder)
        EOR = suppressWarnings(as.numeric(df_igor$Surg)),
        stringsAsFactors = FALSE
      )
      cat("   ✅ Extracted 1p/19q codeletion status (n codeleted =", sum(df$Codel_1p19q == 1, na.rm = TRUE), ")\n")
      cat("   ✅ Extracted Extent of Resection (EOR) - values:", paste(sort(unique(df$EOR[!is.na(df$EOR)])), collapse = ", "), "\n")
      # Preserve Study column if it exists in original data (might contain MSKCC)
      if ("Study" %in% names(df_igor)) {
        df$Study <- df_igor$Study
        cat("   ✅ Preserved Study column from original data\n")
        if (any(df$Study == "MSKCC", na.rm = TRUE)) {
          cat("   ✅ MSKCC data found in dataset\n")
        }
      } else {
        df$Study <- "TCGA"
      }
      cat("   ✅ Loaded", nrow(df), "patients from Igor's TCGA dataset\n")
      cat("   ✅ Chemotherapy column has 0-3 status codes\n")
    } else {
      stop("Required dataset not found: ../../Data/TCGA.csv")
    }
  } else if (study_label == "CGGA") {
    # Map CGGA columns to expected names
    if ("OS_months" %in% names(df)) df$OSmonths <- df$OS_months
    if ("OS_status" %in% names(df)) df$OSre <- df$OS_status
    if ("RT" %in% names(df)) df$Radiotherapy <- df$RT
    if ("Chemo_status" %in% names(df)) df$Chemotherapy <- df$Chemo_status
    if ("Age" %in% names(df)) df$Age <- df$Age
    if ("Gender" %in% names(df)) df$Sex <- ifelse(df$Gender == "Male", 1, 0)
    if ("Grade" %in% names(df)) {
      df$Grade <- ifelse(df$Grade == "WHO II", 2, 
                        ifelse(df$Grade == "WHO III", 3, NA))
    }
    if ("IDH_mutation_status" %in% names(df)) {
      df$IDH <- ifelse(df$IDH_mutation_status == "Mutant", "IDH-mutant",
                       ifelse(df$IDH_mutation_status == "Wildtype", "IDH-wildtype", "Unknown"))
    }
    # CGGA doesn't have PFS data
    df$PFSmonths <- NA
    df$PFSre <- NA
    df$Study <- "CGGA"
  }
  
  # Select and reorder columns
  # FIXED: Now including 1p/19q codeletion and EOR (Connor's comment #1)
  keep_cols <- c("Study", "OSmonths", "OSre", "PFSmonths", "PFSre", "Radiotherapy",
                 "Chemotherapy", "Age", "Sex", "Grade", "IDH", "Codel_1p19q", "EOR")
  keep_cols <- keep_cols[keep_cols %in% names(df)]
  df_harmonized <- df[keep_cols]
  cat("   ✅ Harmonized dataset includes new confounders (Codel_1p19q, EOR)\n")
  
  # Save harmonized dataset
  write.csv(df_harmonized, harmonized_csv, row.names = FALSE)
  cat("Harmonized", study_label, "dimensions:", dim(df_harmonized), "\n")
  
  # Save original df with Study column for MSKCC check later (only for TCGA)
  if (study_label == "TCGA" && "Study" %in% names(df)) {
    assign("original_df_with_study", df, envir = .GlobalEnv)
  }
  
  return(harmonized_csv)
}

# For PFS analysis, only run TCGA (CGGA doesn't have PFS data)
cat("🧠 RADIOTHERAPY vs PROGRESSION-FREE SURVIVAL ANALYSIS\n")
cat("====================================================\n")
cat("Note: CGGA dataset excluded - no PFS data available\n")

# Harmonize TCGA dataset - use Data/TCGA.csv
tcga_harmonized <- harmonize_dataset("../../Data/TCGA.csv", "TCGA", "cleaned_data_output")

# Clean and impute TCGA data
cat("🧹 Cleaning and imputing TCGA data...\n")
source("analyze_missing_values.R")
analyze_and_clean_data(tcga_harmonized, output_dir = "cleaned_data_output", verbose = TRUE)

# Load cleaned TCGA data
real_data <- readRDS("cleaned_data_output/imputed_dataset.rds")
cat("Loaded cleaned TCGA data dimensions:", dim(real_data), "\n")

# Analysis settings for this scenario
outcome_type <- "PFS"  # Progression-Free Survival
treatment_var <- "Radiotherapy"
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

# Filter 1: Exclude Chinese/Japanese cohorts from PFS analysis (Connor's request)
# Note: EORTC22033 is INCLUDED in PFS analysis (PFS-only dataset per Connor's request)
if ("Study" %in% names(filtered_data)) {
  chinese_studies <- c("Chinese", "China", "CGGA", "Chinese_Glioma_Genome")
  japanese_studies <- c("Japanese", "Japan")
  
  excluded_count <- 0
  for (study in c(chinese_studies, japanese_studies)) {
    study_count <- sum(filtered_data$Study == study, na.rm = TRUE)
    if (study_count > 0) {
      filtered_data <- filtered_data[filtered_data$Study != study, ]
      excluded_count <- excluded_count + study_count
      cat("Excluded", study_count, "patients from", study, "study (missing EOR/PS data)\n")
    }
  }
  if (excluded_count > 0) {
    cat("Total excluded from Chinese/Japanese cohorts:", excluded_count, "\n")
  }
  
  # Check if EORTC22033 is present (should be included in PFS analysis)
  eortc22033_count <- sum(filtered_data$Study == "EORTC22033", na.rm = TRUE)
  if (eortc22033_count > 0) {
    cat("✅ EORTC22033 included in PFS analysis (", eortc22033_count, " patients) - PFS-only dataset per Connor's request\n")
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

# Connor's focus on RT delayed benefit
cat("\n🎯 RT DELAYED BENEFIT ANALYSIS (Connor's Request)\n")
cat("===============================================\n")
cat("Focusing on RT's delayed/sustained benefit rather than early effects\n")
cat("Using stable, clinically meaningful timepoints (60-96 months)\n")
cat("Framing results as 'windows of maximal benefit' with bootstrap CIs\n")

# Calculate and plot subgroup-specific CATEs
cat("Calculating subgroup-specific CATEs...\n")
if (DEBUG) debug_log("Calculating subgroup-specific CATEs")

# Create output directory for subgroup analyses
subgroup_output_dir <- "cleaned_data_output/subgroup_cates"
dir.create(subgroup_output_dir, showWarnings = FALSE, recursive = TRUE)

# Get all horizons
horizons <- CSF_results$results_SP$horizon_sel

# Check if forest models are available in CSF_results
if (is.list(CSF_results) && "forest_models_SP" %in% names(CSF_results) && 
    !is.null(CSF_results$forest_models_SP) && length(CSF_results$forest_models_SP) >= 1) {
  
  if (DEBUG) debug_log("Successfully retrieved forest models from CSF_results")
  
  # Initialize skip_subgroup_analysis
  skip_subgroup_analysis <- FALSE
} else {
  # If forest models are not available, we'll use the existing predictions instead
  if (DEBUG) debug_log("Forest models not available in CSF_results, skipping subgroup analysis")
  
  cat("Skipping subgroup analysis as forest models are not available.\n")
  cat("This is likely because the causal_forests.R script needs to be updated to properly store forest models.\n")
  cat("Please run the analysis again after updating the code.\n")
  
  # Skip the subgroup analysis
  skip_subgroup_analysis <- TRUE
}

if (!skip_subgroup_analysis) {
  # Loop through all horizons
  for (i in seq_along(horizons)) {
    horizon <- horizons[i]
    
    if (DEBUG) debug_log(paste("Processing horizon:", horizon, "months"))
    
    # Get the forest models for this horizon
    forest_model_SP <- CSF_results$forest_models_SP[[i]]
    forest_model_RMST <- CSF_results$forest_models_RMST[[i]]
    
    # Calculate subgroup-specific CATEs for Study
    tryCatch({
      if (DEBUG) debug_log(paste("Calculating Study subgroup CATEs for SP at horizon", horizon, "months"))
      study_cates_SP <- calculate_subgroup_cates(
        forest_model = forest_model_SP,
        X = m_trainSet_X,
        W_hat = m_W_hat_train_adj2,
        subgroup_var = "Study",
        test_X = m_testSet_X,
        test_W_hat = m_W_hat_test_adj2,
        target_type = "SP",
        horizon = horizon,
        output_dir = subgroup_output_dir,
        verbose = DEBUG
      )
      
      if (DEBUG) debug_log(paste("Calculating Study subgroup CATEs for RMST at horizon", horizon, "months"))
      study_cates_RMST <- calculate_subgroup_cates(
        forest_model = forest_model_RMST,
        X = m_trainSet_X,
        W_hat = m_W_hat_train_adj2,
        subgroup_var = "Study",
        test_X = m_testSet_X,
        test_W_hat = m_W_hat_test_adj2,
        target_type = "RMST",
        horizon = horizon,
        output_dir = subgroup_output_dir,
        verbose = DEBUG
      )
      
      cat(paste("Study subgroup CATEs calculated successfully for horizon", horizon, "months.\n"))
    }, error = function(e) {
      cat(paste("Error calculating Study subgroup CATEs for horizon", horizon, "months:", e$message, "\n"))
      if (DEBUG) debug_log(paste("Error calculating Study subgroup CATEs for horizon", horizon, "months:", e$message))
    })
    
    # Calculate subgroup-specific CATEs for Location_Simple
    tryCatch({
      if (DEBUG) debug_log(paste("Calculating Location_Simple subgroup CATEs for SP at horizon", horizon, "months"))
      location_cates_SP <- calculate_subgroup_cates(
        forest_model = forest_model_SP,
        X = m_trainSet_X,
        W_hat = m_W_hat_train_adj2,
        subgroup_var = "Location_Simple",
        test_X = m_testSet_X,
        test_W_hat = m_W_hat_test_adj2,
        target_type = "SP",
        horizon = horizon,
        output_dir = subgroup_output_dir,
        verbose = DEBUG
      )
      
      if (DEBUG) debug_log(paste("Calculating Location_Simple subgroup CATEs for RMST at horizon", horizon, "months"))
      location_cates_RMST <- calculate_subgroup_cates(
        forest_model = forest_model_RMST,
        X = m_trainSet_X,
        W_hat = m_W_hat_train_adj2,
        subgroup_var = "Location_Simple",
        test_X = m_testSet_X,
        test_W_hat = m_W_hat_test_adj2,
        target_type = "RMST",
        horizon = horizon,
        output_dir = subgroup_output_dir,
        verbose = DEBUG
      )
      
      cat(paste("Location subgroup CATEs calculated successfully for horizon", horizon, "months.\n"))
    }, error = function(e) {
      cat(paste("Error calculating Location subgroup CATEs for horizon", horizon, "months:", e$message, "\n"))
      if (DEBUG) debug_log(paste("Error calculating Location subgroup CATEs for horizon", horizon, "months:", e$message))
    })
  }
} else {
  cat("Subgroup analysis skipped due to missing forest models.\n")
}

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
    suppressWarnings({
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
    })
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
    suppressWarnings({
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
    })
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
tryCatch({
  dummy_results <- perform_dummy_outcome_tests(
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    W_hat_train_adj2 = W_hat_train_adj2,
    output_dir = "cleaned_data_output/dummy_outcome_results"
  )
  cat("✅ Dummy outcome tests completed\n")
}, error = function(e) {
  cat("Error in dummy outcome tests:", e$message, "\n")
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
  cat("✅ Fake confounder refutation tests completed\n")
}, error = function(e) {
  cat("Error in fake confounder refutation tests:", e$message, "\n")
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
  cat("✅ Negative control and noise variable tests completed\n")
}, error = function(e) {
  cat("Error in negative control tests:", e$message, "\n")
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

# Connor's MSKCC sensitivity analysis
# NOTE: This adds significant time (~15 min) - only run if MSKCC data exists
# MSKCC is only relevant for Radiotherapy scenarios (RT bias: RT only coded if subsequent surgery)
cat("\n🔍 MSKCC SENSITIVITY ANALYSIS (Connor's Request)\n")
cat("================================================\n")

# Check if MSKCC exists in the ORIGINAL data (before filtering)
# MSKCC is only relevant for Radiotherapy scenarios (RT bias: RT only coded if subsequent surgery)
# Check the original df that was loaded (before filtering)
mskcc_exists <- FALSE
# First check the saved original df
if (exists("original_df_with_study") && "Study" %in% names(original_df_with_study)) {
  mskcc_exists <- any(original_df_with_study$Study == "MSKCC", na.rm = TRUE)
  if (mskcc_exists) {
    mskcc_count <- sum(original_df_with_study$Study == "MSKCC", na.rm = TRUE)
    cat("Found", mskcc_count, "MSKCC patients in original dataset\n")
  }
}
# Also check harmonized CSV (Study column should be preserved)
if (!mskcc_exists && file.exists(tcga_harmonized)) {
  df_harmonized_check <- read.csv(tcga_harmonized, stringsAsFactors = FALSE)
  if ("Study" %in% names(df_harmonized_check)) {
    mskcc_exists <- any(df_harmonized_check$Study == "MSKCC", na.rm = TRUE)
    if (mskcc_exists) {
      mskcc_count <- sum(df_harmonized_check$Study == "MSKCC", na.rm = TRUE)
      cat("Found", mskcc_count, "MSKCC patients in harmonized dataset\n")
    }
  }
}
# Also check real_data in case MSKCC wasn't filtered out
if (!mskcc_exists && "Study" %in% names(real_data)) {
  mskcc_exists <- any(real_data$Study == "MSKCC", na.rm = TRUE)
  if (mskcc_exists) {
    mskcc_count <- sum(real_data$Study == "MSKCC", na.rm = TRUE)
    cat("Found", mskcc_count, "MSKCC patients in cleaned dataset\n")
  }
}

if (mskcc_exists) {
  cat("MSKCC data found - Running analysis WITH MSKCC to show the bias effect\n")
  
  tryCatch({
  # Process full dataset including MSKCC
  prepared_data_with_mskcc <- prepare_cancer_data(real_data, 
                                                outcome_type = outcome_type,
                                                include_study = include_study,
                                                treatment_var = treatment_var,
                                                verbose = DEBUG)
  
  # Extract components for MSKCC analysis
  trainSet_mskcc <- prepared_data_with_mskcc$trainSet
  testSet_mskcc <- prepared_data_with_mskcc$testSet
  trainSet_X_mskcc <- prepared_data_with_mskcc$trainSet_X
  trainSet_W_mskcc <- prepared_data_with_mskcc$trainSet_W
  trainSet_times_mskcc <- prepared_data_with_mskcc$trainSet_times
  trainSet_events_mskcc <- prepared_data_with_mskcc$trainSet_events
  testSet_X_mskcc <- prepared_data_with_mskcc$testSet_X
  testSet_W_mskcc <- prepared_data_with_mskcc$testSet_W
  testSet_times_mskcc <- prepared_data_with_mskcc$testSet_times
  testSet_events_mskcc <- prepared_data_with_mskcc$testSet_events
  
  # Run propensity score analysis with MSKCC
  cat("Running propensity score analysis WITH MSKCC...\n")
  propensity_results_mskcc <- fit_propensity_model(trainSet_mskcc, testSet_mskcc,
                                                 output_dir = "cleaned_data_output/mskcc_sensitivity_analysis",
                                                 verbose = DEBUG,
                                                 treatment_var = treatment_var)
  
  # Extract propensity results
  trainSet_with_scores_mskcc <- propensity_results_mskcc$trainSet_with_scores
  testSet_with_scores_mskcc <- propensity_results_mskcc$testSet_with_scores
  trainSet_with_scores_filtered_mskcc <- propensity_results_mskcc$trainSet_with_scores_filtered
  testSet_with_scores_filtered_mskcc <- propensity_results_mskcc$testSet_with_scores_filtered
  trainSet_X_mskcc <- propensity_results_mskcc$trainSet_X
  trainSet_W_mskcc <- propensity_results_mskcc$trainSet_W
  trainSet_times_mskcc <- propensity_results_mskcc$trainSet_times
  trainSet_events_mskcc <- propensity_results_mskcc$trainSet_events
  W_hat_train_adj2_mskcc <- propensity_results_mskcc$W_hat_train_adj2
  testSet_X_mskcc <- propensity_results_mskcc$testSet_X
  testSet_W_mskcc <- propensity_results_mskcc$testSet_W
  testSet_times_mskcc <- propensity_results_mskcc$testSet_times
  testSet_events_mskcc <- propensity_results_mskcc$testSet_events
  W_hat_test_adj2_mskcc <- propensity_results_mskcc$W_hat_test_adj2
  
  # Extract overlap weights for MSKCC analysis
  overlap_weights_train_mskcc <- propensity_results_mskcc$overlap_weights_train
  overlap_weights_test_mskcc <- propensity_results_mskcc$overlap_weights_test
  
  # Convert to matrices
  m_trainSet_X_mskcc <- as.matrix(trainSet_X_mskcc)
  m_trainSet_W_mskcc <- as.matrix(trainSet_W_mskcc)
  m_trainSet_times_mskcc <- as.matrix(trainSet_times_mskcc) 
  m_trainSet_events_mskcc <- as.matrix(trainSet_events_mskcc)
  m_testSet_X_mskcc <- as.matrix(testSet_X_mskcc)
  m_testSet_W_mskcc <- as.matrix(testSet_W_mskcc)
  m_testSet_times_mskcc <- as.matrix(testSet_times_mskcc)
  m_testSet_events_mskcc <- as.matrix(testSet_events_mskcc)
  m_W_hat_train_adj2_mskcc <- as.matrix(W_hat_train_adj2_mskcc)
  m_W_hat_test_adj2_mskcc <- as.matrix(W_hat_test_adj2_mskcc)
  
  # Convert overlap weights to vectors
  m_overlap_weights_train_mskcc <- if (!is.null(overlap_weights_train_mskcc)) as.vector(overlap_weights_train_mskcc) else NULL
  m_overlap_weights_test_mskcc <- if (!is.null(overlap_weights_test_mskcc)) as.vector(overlap_weights_test_mskcc) else NULL
  
  # Run causal forests with MSKCC (using overlap weights)
  cat("Running causal forests WITH MSKCC (using overlap weights)...\n")
  CSF_results_mskcc <- implement_causal_forests(
    m_trainSet_X_mskcc, m_trainSet_W_mskcc, m_trainSet_times_mskcc, m_trainSet_events_mskcc,
    m_testSet_X_mskcc, m_testSet_W_mskcc, m_testSet_times_mskcc, m_testSet_events_mskcc,
    m_W_hat_train_adj2_mskcc, m_W_hat_test_adj2_mskcc,
    m_overlap_weights_train = m_overlap_weights_train_mskcc,
    m_overlap_weights_test = m_overlap_weights_test_mskcc,
    output_dir = "cleaned_data_output/mskcc_sensitivity_analysis/causal_forest_results",
    verbose = DEBUG
  )
  
  # Run time-varying effects analysis with MSKCC
  cat("Running time-varying effects analysis WITH MSKCC...\n")
  time_varying_results_SP_mskcc <- model_temporal_treatment_effects(
    CSF_results_mskcc$results_SP,
    method = c("parametric", "nonparametric"),
    output_dir = "cleaned_data_output/mskcc_sensitivity_analysis/time_varying_effects_results",
    result_type = "SP",
    verbose = DEBUG
  )
  
    cat("✅ MSKCC sensitivity analysis complete\n")
    cat("   - This shows the bias effect of including MSKCC data\n")
    cat("   - Compare with primary analysis (MSKCC excluded) to see the difference\n")
    
  }, error = function(e) {
    cat("Error in MSKCC sensitivity analysis:", e$message, "\n")
  })
} else {
  cat("MSKCC data not found - Skipping MSKCC sensitivity analysis\n")
}

if (DEBUG) debug_log("Analysis complete")
cat("\nAnalysis for Treatment=Radiotherapy, Outcome=PFS complete.\n")
cat("Results saved in cleaned_data_output/ directory.\n")

# Delete Rplots.pdf if it exists
if (file.exists("Rplots.pdf")) {
  file.remove("Rplots.pdf")
}
