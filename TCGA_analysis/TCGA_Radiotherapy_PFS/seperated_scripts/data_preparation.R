# Data preparation functions for glioma analysis

# Function to select survival outcome variables based on user input
select_survival_outcome <- function(data_set, outcome_type = "PFS", verbose = FALSE) {
  if (outcome_type == "OS") {
    if (verbose) cat("Using Overall Survival (OS) as outcome\n")
    times_var <- "OSmonths"
    events_var <- "OSre"
  } 
  else {
    if (verbose) cat("Using Progression-Free Survival (PFS) as outcome\n")
    times_var <- "PFSmonths"
    events_var <- "PFSre"
  }
  
  # Check if the selected variables exist in the dataset
  if (!times_var %in% names(data_set) || !events_var %in% names(data_set)) {
    stop(paste("Selected outcome variables", times_var, "and/or", events_var, "not found in dataset"))
  }
  
  return(list(
    times_var = times_var,
    events_var = events_var
  ))
}

# Function to apply landmark analysis (addresses immortal time bias)
# Excludes patients who died before the landmark time and adjusts survival times
apply_landmark_analysis <- function(data_set, outcome_type = "OS", landmark_time = 6, verbose = FALSE) {
  if (verbose) cat("\n🔍 Applying landmark analysis (landmark =", landmark_time, "months)...\n")
  
  # Get survival outcome variables
  outcome_vars <- select_survival_outcome(data_set, outcome_type, verbose = FALSE)
  times_var <- outcome_vars$times_var
  events_var <- outcome_vars$events_var
  
  # Get survival times and events
  survival_times <- as.numeric(data_set[[times_var]])
  survival_events <- as.numeric(data_set[[events_var]])
  
  # Exclude ALL patients with follow-up time < landmark (events AND censored)
  # This is the correct landmark analysis: patients who exited the study before
  # the landmark provide no post-landmark information and must be excluded.
  before_landmark <- !is.na(survival_times) & survival_times < landmark_time

  n_events_excluded <- sum(before_landmark & survival_events == 1, na.rm = TRUE)
  n_censored_excluded <- sum(before_landmark & survival_events == 0, na.rm = TRUE)
  if (verbose) {
    cat("   Excluding", sum(before_landmark, na.rm = TRUE), "patients with follow-up <", landmark_time, "months\n")
    cat("     (", n_events_excluded, "events +", n_censored_excluded, "censored before landmark)\n")
  }

  # Filter out all patients before landmark
  data_set <- data_set[!before_landmark, ]
  
  # Adjust survival times: subtract landmark_time (restart time from landmark)
  # Only adjust for patients who survived at least to landmark
  if (times_var %in% names(data_set)) {
    data_set[[times_var]] <- data_set[[times_var]] - landmark_time
    # Ensure no negative times (shouldn't happen, but safety check)
    data_set[[times_var]][data_set[[times_var]] < 0] <- 0
    if (verbose) {
      cat("   Adjusted survival times by subtracting", landmark_time, "months\n")
      cat("   Remaining patients:", nrow(data_set), "\n")
    }
  }
  
  return(data_set)
}

handle_missing_values <- function(data_set, critical_vars = NULL, verbose = FALSE) {
  # Default critical_vars set dynamically based on available columns if not provided
  if (is.null(critical_vars)) {
    if ("OSmonths" %in% names(data_set)) {
      critical_vars <- c("OSmonths", "OSre")
    } else {
      critical_vars <- c("PFSmonths", "PFSre")
    }
    if ("Radiotherapy" %in% names(data_set)) critical_vars <- c(critical_vars, "Radiotherapy")
    if ("Chemotherapy" %in% names(data_set)) critical_vars <- c(critical_vars, "Chemotherapy")
  }
  # Check if critical variables exist in the dataset
  missing_critical <- critical_vars[!critical_vars %in% names(data_set)]
  if (length(missing_critical) > 0) {
    if (verbose) cat("Warning: Critical variables missing from dataset:", paste(missing_critical, collapse=", "), "\n")
    critical_vars <- critical_vars[critical_vars %in% names(data_set)]
  }
  
  # Convert "unknown" values to NA
  for (col in names(data_set)) {
    if (is.factor(data_set[[col]]) || is.character(data_set[[col]])) {
      # Convert "unknown", "Unknown", "NA", etc. to actual NA
      data_set[[col]][data_set[[col]] %in% c("unknown", "Unknown", "UNKNOWN", "NA", "na", "N/A", "n/a", "Unknown/NA", "unknown/NA")] <- NA
    }
  }
  
  # Convert Radiotherapy to binary (0/1)
  if ("Radiotherapy" %in% names(data_set)) {
    if (verbose) cat("Converting Radiotherapy to binary (0/1)...\n")
    if (is.factor(data_set$Radiotherapy)) {
      data_set$Radiotherapy <- ifelse(data_set$Radiotherapy == "Radiotherapy", 1, 0)
    } else if (is.character(data_set$Radiotherapy)) {
      data_set$Radiotherapy <- ifelse(data_set$Radiotherapy == "Radiotherapy", 1, 0)
    }
    if (verbose) cat("Radiotherapy values after conversion:", table(data_set$Radiotherapy), "\n")
  }
  
  # Convert PFSre (progression-free survival event indicator) to binary (0/1)
  if ("PFSre" %in% names(data_set)) {
    if (verbose) cat("Converting PFSre to binary (0/1)...\n")
    if (is.factor(data_set$PFSre) || is.character(data_set$PFSre)) {
      # Assuming "Progression" or similar indicates an event (1), and "No Progression" indicates no event (0)
      data_set$PFSre <- ifelse(grepl("Progress|progress|Recur|recur|Event|event|Dead|dead|^1$", data_set$PFSre), 1, 0)
    }
    if (verbose) cat("PFSre values after conversion:", table(data_set$PFSre), "\n")
  }
  
  # Convert OSre (overall survival event indicator) to binary (0/1)
  if ("OSre" %in% names(data_set)) {
    if (verbose) cat("Converting OSre to binary (0/1)...\n")
    if (is.factor(data_set$OSre) || is.character(data_set$OSre)) {
      # Assuming "Dead" or similar indicates an event (1), and "Alive" indicates no event (0)
      data_set$OSre <- ifelse(grepl("Dead|dead|Death|death|Deceased|deceased|^1$", data_set$OSre), 1, 0)
    }
    if (verbose) cat("OSre values after conversion:", table(data_set$OSre), "\n")
  }
  
  # Calculate percentage of missing values in each column
  missing_percentages <- colMeans(is.na(data_set)) * 100
  
  if (verbose) {
    cat("Missing value percentages by column:\n")
    print(sort(missing_percentages[missing_percentages > 0], decreasing = TRUE))
  }
  
  # Identify columns with more than 25% missing values
  cols_to_remove <- names(missing_percentages[missing_percentages > 25])
  
  if (length(cols_to_remove) > 0) {
    if (verbose) {
      cat("\nRemoving", length(cols_to_remove), "columns with >25% missing values:\n")
      print(cols_to_remove)
    }
    data_set <- data_set[, !(names(data_set) %in% cols_to_remove)]
  }
  
  # Recalculate missing percentages after column removal
  missing_percentages <- colMeans(is.na(data_set)) * 100
  
  if (verbose) {
    cat("\nMissing value percentages after column removal:\n")
    print(sort(missing_percentages[missing_percentages > 0], decreasing = TRUE))
  }
  
  # Keep only rows with complete critical variables
  # These are essential and should not be imputed
  if (length(critical_vars) > 0) {
    complete_critical_rows <- complete.cases(data_set[, critical_vars, drop=FALSE])
    if (verbose) {
      cat("\nRows with complete critical variables:", sum(complete_critical_rows), "out of", nrow(data_set), "\n")
    }
    data_set <- data_set[complete_critical_rows, , drop=FALSE]
  }
  
  # Check if there are any rows left after filtering
  if (nrow(data_set) == 0) {
    if (verbose) cat("\nWarning: No rows left after filtering for complete critical variables.\n")
    return(data_set)
  }
  
  # Impute remaining missing values
  if (any(is.na(data_set))) {
    if (verbose) cat("\nImputing remaining missing values...\n")
    
    # Check for large categorical variables that might cause issues with missForest
    max_levels <- max(sapply(data_set, function(x) if(is.factor(x)) length(levels(x)) else 0))
    
    # Try missForest only if we don't have categorical variables with too many levels
    if (max_levels < 50) {
      tryCatch({
        if (verbose) cat("Using missForest for imputation...\n")
        # Exclude outcome and treatment columns from being used as predictors
        # to prevent information leakage (imputed covariates informed by outcome
        # would bias subsequent causal inference).
        outcome_treatment_cols <- intersect(
          c("OSmonths", "OSre", "PFSmonths", "PFSre", "Radiotherapy", "Chemotherapy"),
          names(data_set)
        )
        # missForest doesn't support predictor exclusion directly, so we
        # impute only the non-outcome/treatment columns, then reassemble.
        cols_to_impute <- setdiff(names(data_set), outcome_treatment_cols)
        has_missing_ot <- any(is.na(data_set[, outcome_treatment_cols, drop = FALSE]))

        set.seed(42)
        if (length(cols_to_impute) > 0 && any(is.na(data_set[, cols_to_impute]))) {
          imputed_data <- missForest(data_set[, cols_to_impute, drop = FALSE],
                                     parallelize = "no", verbose = FALSE)
          data_set[, cols_to_impute] <- imputed_data$ximp
        } else {
          imputed_data <- list(OOBerror = NA)
        }
        message("[data_preparation] Imputation method used: missForest (parallelize='no')")
        if (verbose) {
          cat("missForest imputation completed.\n")
          cat("Out-of-bag imputation error estimate:", imputed_data$OOBerror, "\n")
        }
      }, error = function(e) {
        if (verbose) cat("missForest failed:", e$message, "\nFalling back to mice...\n")
        # Continue to mice imputation
      })
    } else {
      if (verbose) cat("Skipping missForest due to large categorical variables (", max_levels, " levels).\n")
    }
    
    # If there are still missing values, try mice
    if (any(is.na(data_set))) {
      tryCatch({
        if (verbose) cat("Using mice for imputation...\n")

        # Prepare data for mice
        data_set_for_mice <- data_set
        factor_cols <- sapply(data_set, is.factor)
        # Store original factor level mappings so we can reconstruct correctly
        factor_level_maps <- list()

        # Convert factors to integer codes for mice
        if (any(factor_cols)) {
          for (col in names(data_set)[factor_cols]) {
            factor_level_maps[[col]] <- levels(data_set[[col]])
            data_set_for_mice[[col]] <- as.integer(data_set[[col]])
          }
        }
        
        # Redirect output to null device to suppress mice output
        sink_connection <- file(nullfile(), open = "wt")
        sink(sink_connection, type = "output")
        sink(sink_connection, type = "message")
        
        # Ensure sink is closed even if there's an error
        on.exit({
          try(sink(type = "output"), silent = TRUE)
          try(sink(type = "message"), silent = TRUE)
          try(close(sink_connection), silent = TRUE)
        })
        
        # Run mice with predictive mean matching
        mice_imp <- mice(data_set_for_mice, m = 5, maxit = 50, method = "pmm", seed = 500, printFlag = FALSE)
        
        # Close sinks
        sink(type = "output")
        sink(type = "message")
        close(sink_connection)
        
        # Get the imputed dataset
        imputed_data <- complete(mice_imp, 1)
        
        # Convert integer codes back to factors using stored level mappings
        if (any(factor_cols)) {
          for (col in names(data_set)[factor_cols]) {
            if (col %in% names(imputed_data) && col %in% names(factor_level_maps)) {
              lvls <- factor_level_maps[[col]]
              # Round to integer (mice pmm may produce non-integer values)
              int_codes <- round(imputed_data[[col]])
              # Clamp to valid range
              int_codes <- pmax(1L, pmin(int_codes, length(lvls)))
              imputed_data[[col]] <- factor(lvls[int_codes], levels = lvls)
            }
          }
        }
        
        data_set <- imputed_data
        message("[data_preparation] Imputation method used: mice (pmm, m=5)")
        if (verbose) cat("mice imputation completed.\n")
      }, error = function(e) {
        if (verbose) cat("mice failed:", e$message, "\nFalling back to median/mode imputation...\n")
        # Continue to median/mode imputation
      })
    }
    
    # If there are still missing values, use median/mode imputation
    if (any(is.na(data_set))) {
      if (verbose) cat("Using median/mode imputation for remaining missing values...\n")
      
      for (col in names(data_set)) {
        if (sum(is.na(data_set[[col]])) > 0) {
          if (verbose) cat("  Imputing column:", col, "- Missing values:", sum(is.na(data_set[[col]])), "\n")
          
          if (is.numeric(data_set[[col]])) {
            med_val <- median(data_set[[col]], na.rm = TRUE)
            data_set[[col]][is.na(data_set[[col]])] <- med_val
            if (verbose) cat("    Imputed with median:", med_val, "\n")
          } else if (is.factor(data_set[[col]]) || is.character(data_set[[col]])) {
            tab <- table(data_set[[col]])
            if (length(tab) > 0) {
              mode_val <- names(tab)[which.max(tab)]
              data_set[[col]][is.na(data_set[[col]])] <- mode_val
              if (verbose) cat("    Imputed with mode:", mode_val, "\n")
            }
          }
        }
      }
      
      message("[data_preparation] Imputation method used: median/mode fallback")
      if (verbose) cat("Median/mode imputation completed.\n")
    }
    
    # Final check for missing values
    missing_count <- sum(is.na(data_set))
    if (missing_count > 0) {
      if (verbose) {
        cat("Warning:", missing_count, "missing values could not be imputed.\n")
        missing_by_col <- colSums(is.na(data_set))
        missing_cols <- missing_by_col[missing_by_col > 0]
        cat("Columns with remaining missing values:\n")
        print(missing_cols)
      }
    } else {
      if (verbose) cat("All missing values successfully imputed.\n")
    }
  }
  
  return(data_set)
}

convert_to_numeric <- function(df, verbose = FALSE) {
  if (verbose) cat("Converting data frame to numeric...\n")
  
  # Handle NA values before conversion
  for (col in names(df)) {
    if (is.numeric(df[[col]])) {
      na_count <- sum(is.na(df[[col]]))
      if (na_count > 0) {
        if (verbose) cat("Imputing", na_count, "NA values in numeric column", col, "with median\n")
        df[[col]][is.na(df[[col]])] <- median(df[[col]], na.rm = TRUE)
      }
    } else if (is.factor(df[[col]]) || is.character(df[[col]])) {
      na_count <- sum(is.na(df[[col]]))
      if (na_count > 0) {
        tab <- table(df[[col]], useNA = "no")
        if (length(tab) > 0) {
          mode_val <- names(tab)[which.max(tab)]
          if (verbose) cat("Imputing", na_count, "NA values in categorical column", col, "with mode:", mode_val, "\n")
          df[[col]][is.na(df[[col]])] <- mode_val
        }
      }
    }
  }
  
  # Convert factors to numeric
  if (verbose) cat("Converting factors to numeric...\n")
  df[] <- lapply(df, function(col) {
    if (is.character(col) || is.factor(col)) {
      factor(col)
    } else {
      col
    }
  })
  
  # Create model matrix
  if (verbose) cat("Creating model matrix...\n")
  tryCatch({
    mm <- model.matrix(~ . - 1, data = df)
    if (verbose) cat("Model matrix created successfully with dimensions:", dim(mm), "\n")
    return(mm)
  }, error = function(e) {
    cat("Error creating model matrix:", e$message, "\n")
    cat("Attempting alternative approach...\n")
    
    # Alternative approach: convert each column individually
    result <- matrix(0, nrow = nrow(df), ncol = 0)
    
    for (col_name in names(df)) {
      col <- df[[col_name]]
      if (is.factor(col)) {
        # Create dummy variables for factor
        levels <- levels(col)
        for (lvl in levels) {
          new_col <- as.numeric(col == lvl)
          result <- cbind(result, new_col)
          colnames(result)[ncol(result)] <- paste0(col_name, lvl)
        }
      } else {
        # For numeric columns, just add them directly
        result <- cbind(result, as.numeric(col))
        colnames(result)[ncol(result)] <- col_name
      }
    }
    
    if (verbose) cat("Alternative matrix created with dimensions:", dim(result), "\n")
    return(result)
  })
}

# New function to handle specific variable transformations
transform_categorical_variables <- function(data_set, verbose = FALSE) {
  if (verbose) cat("Transforming categorical variables...\n")
  
  # 1. One-hot encode Study variable
  if ("Study" %in% names(data_set)) {
    if (verbose) cat("One-hot encoding Study variable...\n")
    
    # Get unique study values (excluding NA)
    unique_studies <- unique(data_set$Study)
    unique_studies <- unique_studies[!is.na(unique_studies)]
    
    if (verbose) cat("Found", length(unique_studies), "unique study values:", paste(unique_studies, collapse = ", "), "\n")
    
    # Create one-hot encoded columns
    for (study in unique_studies) {
      if (study != "" && !is.na(study)) {
        col_name <- paste0("Study_", study)
        data_set[, col_name] <- as.numeric(data_set$Study == study)
        if (verbose) cat("Created column:", col_name, "with", sum(data_set[, col_name]), "positive cases\n")
      }
    }
    
    # Remove original Study column
    data_set$Study <- NULL
    if (verbose) cat("Removed original Study column\n")
  }
  
  # 2. Simplify and one-hot encode Location variable
  if ("Location" %in% names(data_set)) {
    if (verbose) cat("Simplifying and one-hot encoding Location variable...\n")
    
    # Define European locations
    european_locations <- c("Europe", "France", "Germany", "Heidelberg", "Milan", "Italy", "Netherlands", "Amsterdam")
    
    # Create simplified location categories
    data_set$Location_simplified <- ifelse(
      data_set$Location %in% european_locations, 
      "Europe", 
      ifelse(is.na(data_set$Location), NA, "USA")
    )
    
    if (verbose) {
      cat("Location simplification results:\n")
      print(table(data_set$Location_simplified, useNA = "ifany"))
    }
    
    # Create one-hot encoded columns
    data_set$Location_USA <- as.numeric(data_set$Location_simplified == "USA")
    data_set$Location_Europe <- as.numeric(data_set$Location_simplified == "Europe")
    
    # Handle NA values in location - set both to 0
    na_locations <- is.na(data_set$Location_simplified)
    data_set$Location_USA[na_locations] <- 0
    data_set$Location_Europe[na_locations] <- 0
    
    if (verbose) {
      cat("Location_USA distribution:", table(data_set$Location_USA), "\n")
      cat("Location_Europe distribution:", table(data_set$Location_Europe), "\n")
    }
    
    # Remove original Location and simplified columns
    data_set$Location <- NULL
    data_set$Location_simplified <- NULL
    if (verbose) cat("Removed original Location columns\n")
  }
  
  # 3. Convert Chemotherapy to binary (0/1)
  if ("Chemotherapy" %in% names(data_set)) {
    if (verbose) cat("Converting Chemotherapy to binary (0/1)...\n")
    
    if (verbose) {
      cat("Original Chemotherapy values:\n")
      print(table(data_set$Chemotherapy, useNA = "ifany"))
    }
    
    # Check if already numeric - handle 0-3 status codes or 0/1 binary
    if (is.numeric(data_set$Chemotherapy)) {
      unique_vals <- unique(data_set$Chemotherapy[!is.na(data_set$Chemotherapy)])
      if (all(unique_vals %in% c(0, 1))) {
        if (verbose) cat("Chemotherapy is already binary (0/1), skipping conversion\n")
      } else if (any(unique_vals %in% c(2, 3))) {
        # Convert 0-3 status codes to binary: 0 = no chemo, 1-3 = any chemo
        # This handles cases where values 2 or 3 exist (even if other values also exist)
        if (verbose) cat("Converting Chemotherapy from 0-3 status codes to binary (0/1)...\n")
        if (verbose) cat("Original values:", paste(sort(unique_vals), collapse=", "), "\n")
        data_set$Chemotherapy <- ifelse(data_set$Chemotherapy == 0, 0, 
                                       ifelse(data_set$Chemotherapy %in% c(1, 2, 3), 1, NA))
        if (verbose) {
          cat("After conversion - unique values:", paste(sort(unique(data_set$Chemotherapy[!is.na(data_set$Chemotherapy)])), collapse=", "), "\n")
        }
      } else {
        # Convert to binary if not already
        data_set$Chemotherapy <- ifelse(data_set$Chemotherapy == 0, 0, 
                                       ifelse(data_set$Chemotherapy == 1, 1, NA))
      }
    } else {
      # Convert to binary: "No Chemotherapy" = 0, "Chemotherapy" = 1
      if (is.factor(data_set$Chemotherapy)) {
        data_set$Chemotherapy <- as.character(data_set$Chemotherapy)
      }
      
      data_set$Chemotherapy <- ifelse(
        grepl("No|no|None|none|^0$", data_set$Chemotherapy),
        0,
        ifelse(
          grepl("Chemotherapy|chemo|CHT|^1$", data_set$Chemotherapy, ignore.case = TRUE),
          1,
          NA
        )
      )
      
      # Convert to numeric
      data_set$Chemotherapy <- as.numeric(data_set$Chemotherapy)
    }
    
    if (verbose) {
      cat("Chemotherapy after conversion:\n")
      print(table(data_set$Chemotherapy, useNA = "ifany"))
    }
  }
  
  return(data_set)
}

prepare_cancer_data <- function(data_set, outcome_type = "PFS", include_study = TRUE,
                                treatment_var = "Radiotherapy", seed = 99, verbose = TRUE) {
  # Use different seeds for different outcome types to ensure different train/test splits
  outcome_seed <- ifelse(outcome_type == "OS", seed + 1, seed)
  set.seed(outcome_seed)
  
  if (verbose) cat("Starting data preparation...\n")
  
  # Select survival outcome variables
  outcome_vars <- select_survival_outcome(data_set, outcome_type, verbose)
  times_var <- outcome_vars$times_var
  events_var <- outcome_vars$events_var
  
  if (verbose) {
    cat("Using survival outcome:", outcome_type, "\n")
    cat("Time variable:", times_var, "\n")
    cat("Event indicator variable:", events_var, "\n")
  }
  
  # Apply landmark analysis (6-month landmark to address immortal time bias)
  data_set <- apply_landmark_analysis(data_set, outcome_type = outcome_type, landmark_time = 6, verbose = verbose)
  
  # Apply new categorical variable transformations
  data_set <- transform_categorical_variables(data_set, verbose = verbose)
  
  # Convert remaining categorical variables to factors
  # FIXED: Added Codel_1p19q to categorical variables (Connor's comment #1)
  categorical_vars <- c("Sex", "Grade", "MolecularClass", "MGMT", "IDH",
                        "EOR", "EOR2", "EOR3", "PS2", "PS3", "Histology", "TERT",
                        "EGFR", "Ch7", "Ch10", "CDKN2AB", "CHT_regimen", "CHT_TMZ_PCV",
                        "CHT_TMZ_PCV_trip", "Alk_multi_single", "WHO2021",
                        "WHO2021_TERT", "WHO2021_EGFR", "WHO2021_Ch710", "WHO2021_CDKN2AB",
                        "WHO2021_TERT_EGFR_Ch710", "Codel_1p19q")

  # Log new confounders if present
  if ("Codel_1p19q" %in% names(data_set) && verbose) {
    cat("✅ Including 1p/19q codeletion as confounder (n codeleted =", sum(data_set$Codel_1p19q == 1, na.rm = TRUE), ")\n")
  }
  if ("EOR" %in% names(data_set) && verbose) {
    cat("✅ Including Extent of Resection (EOR) as confounder (n non-missing =", sum(!is.na(data_set$EOR)), ")\n")
  }
  
  for(var in categorical_vars) {
    if(var %in% names(data_set)) {
      data_set[[var]] <- as.factor(data_set[[var]])
    }
  }
  
  # Handle special NA indicators
  eor_vars <- c("EOR", "EOR2", "EOR3", "EOR4", "EOR5")
  ps_vars <- c("PS2", "PS3")
  
  for(var in c(eor_vars, ps_vars)) {
    if(var %in% names(data_set)) {
      na_var <- paste0(var, "_NA")
      if(na_var %in% names(data_set)) {
        if (verbose) cat("Setting", sum(data_set[[na_var]] == 1), "values to NA in", var, "based on", na_var, "\n")
        data_set[[var]][data_set[[na_var]] == 1] <- NA
      }
    }
  }
  
  # Update critical variables based on selected outcome and treatment
  critical_vars <- c(times_var, events_var, treatment_var)
  
  # Handle missing values
  if (verbose) cat("Handling missing values...\n")
  data_set <- handle_missing_values(data_set, critical_vars = critical_vars, verbose = verbose)

  # Restore seed after imputation (missForest/mice reset the RNG state internally)
  set.seed(outcome_seed)

  # Create training and test sets
  if (verbose) cat("Creating training and test sets...\n")
  index <- caret::createDataPartition(data_set[[events_var]], p=0.75, list=FALSE)
  trainSet <- data_set[index,]
  testSet <- data_set[-index,]
  
  if (verbose) {
    cat("Training set size:", nrow(trainSet), "rows\n")
    cat("Test set size:", nrow(testSet), "rows\n")
  }
  
  # Create the necessary matrices for the causal forest
  # Always exclude: outcome variables, patient ID, and the treatment variable itself
  exclude_vars <- c("PFSmonths", "PFSre", "OSmonths", "OSre", "Patient", treatment_var)
  if (verbose) cat("Treatment variable:", treatment_var, "(excluded from covariates X)\n")

  # Conditionally exclude Study variables based on parameters
  if (!include_study) {
    study_cols <- names(data_set)[grepl("^Study_", names(data_set))]
    exclude_vars <- c(exclude_vars, study_cols)
    if (verbose) cat("Excluding Study variables from covariates:", paste(study_cols, collapse = ", "), "\n")
  } else {
    study_cols <- names(data_set)[grepl("^Study_", names(data_set))]
    if (verbose) cat("Including Study variables as covariates:", paste(study_cols, collapse = ", "), "\n")
  }
  
  if (verbose) cat("Creating feature matrices...\n")
  
  # Use setdiff to exclude vars safely (avoids -integer(0) returning zero columns)
  trainSet_X <- as.data.frame(trainSet[, setdiff(names(trainSet), exclude_vars), drop = FALSE])
  trainSet_W <- as.numeric(trainSet[[treatment_var]])
  trainSet_times <- as.numeric(trainSet[[times_var]])
  trainSet_events <- as.numeric(trainSet[[events_var]])

  testSet_X <- as.data.frame(testSet[, setdiff(names(testSet), exclude_vars), drop = FALSE])
  testSet_W <- as.numeric(testSet[[treatment_var]])
  testSet_times <- as.numeric(testSet[[times_var]])
  testSet_events <- as.numeric(testSet[[events_var]])
  
  # Convert remaining categorical variables to one-hot encoded matrices
  if (verbose) cat("Converting remaining categorical variables to one-hot encoded matrices...\n")

  # Convert everything to model matrix (this handles remaining categorical variables)
  trainSet_X <- model.matrix(~ . - 1, data = trainSet_X)
  testSet_X <- model.matrix(~ . - 1, data = testSet_X)

  # Align columns: model.matrix() on train/test independently may produce different
  # dummy columns if factor levels differ between splits. Add missing columns (zeros)
  # and reorder both to match.
  all_cols <- union(colnames(trainSet_X), colnames(testSet_X))
  for (col in setdiff(all_cols, colnames(trainSet_X))) {
    trainSet_X <- cbind(trainSet_X, matrix(0, nrow = nrow(trainSet_X), ncol = 1, dimnames = list(NULL, col)))
  }
  for (col in setdiff(all_cols, colnames(testSet_X))) {
    testSet_X <- cbind(testSet_X, matrix(0, nrow = nrow(testSet_X), ncol = 1, dimnames = list(NULL, col)))
  }
  trainSet_X <- trainSet_X[, all_cols, drop = FALSE]
  testSet_X <- testSet_X[, all_cols, drop = FALSE]

  if (verbose) {
    cat("Final feature matrix dimensions - Training:", dim(trainSet_X), "\n")
    cat("Final feature matrix dimensions - Test:", dim(testSet_X), "\n")
    cat("Covariates in X:", paste(colnames(trainSet_X), collapse = ", "), "\n")
    cat("Treatment variable (", treatment_var, ") distribution in training set:", table(trainSet_W), "\n")
    cat("Treatment variable (", treatment_var, ") distribution in test set:", table(testSet_W), "\n")
    cat("Event indicator (", events_var, ") distribution in training set:", table(trainSet_events), "\n")
    cat("Event indicator (", events_var, ") distribution in test set:", table(testSet_events), "\n")
  }
  
  # Create matrices for propensity score modeling
  # Exclude outcome variables, treatment variable, and Patient ID
  propensity_exclude <- c(treatment_var, "PFSmonths", "PFSre", "OSmonths", "OSre", "Patient")

  if (!include_study) {
    study_cols <- names(trainSet)[grepl("^Study_", names(trainSet))]
    propensity_exclude <- c(propensity_exclude, study_cols)
  }

  # Create propensity score matrices
  propensity_vars <- setdiff(names(trainSet), propensity_exclude)

  if (verbose) cat("Variables for propensity score modeling:", paste(propensity_vars, collapse = ", "), "\n")

  # Create model matrices for propensity score estimation
  X_matrix_train <- model.matrix(~ ., data = trainSet[, propensity_vars, drop = FALSE])[,-1]
  Y_vector_train <- as.numeric(trainSet[[treatment_var]])
  X_matrix_test <- model.matrix(~ ., data = testSet[, propensity_vars, drop = FALSE])[,-1]
  
  return(list(
    trainSet = trainSet,
    testSet = testSet,
    trainSet_X = trainSet_X,
    trainSet_W = trainSet_W,
    trainSet_times = trainSet_times,
    trainSet_events = trainSet_events,
    testSet_X = testSet_X,
    testSet_W = testSet_W,
    testSet_times = testSet_times,
    testSet_events = testSet_events,
    X_matrix_train = X_matrix_train,
    Y_vector_train = Y_vector_train,
    X_matrix_test = X_matrix_test,
    treatment_var = treatment_var
  ))
}
