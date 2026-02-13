#!/usr/bin/env Rscript

# Ultimate script to run all scenarios across TCGA and CGGA
# This script runs TCGA (RT-PFS, RT-OS, CHT-PFS, CHT-OS) and CGGA (RT-OS, CHT-OS)

cat("🧠 GLIOMAS ANALYSIS - RUNNING TCGA + CGGA SCENARIOS\n")
cat(paste(rep("=", 50), collapse=""), "\n")

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  pdf(NULL)
}

# Call suppress_pdf at the beginning
suppress_pdf()

# Function to apply Connor's dataset filtering
apply_connor_filters <- function(data, scenario_name) {
  cat("🔍 Applying Connor's dataset filters...\n")
  
  # Filter 1: Exclude EORTC22033 from OS primary analysis (Connor's request)
  if (grepl("OS", scenario_name) && "Study" %in% names(data)) {
    eortc22033_count <- sum(data$Study == "EORTC22033", na.rm = TRUE)
    if (eortc22033_count > 0) {
      data <- data[data$Study != "EORTC22033", ]
      cat("Excluded", eortc22033_count, "EORTC22033 patients from OS primary analysis (PFS-only dataset)\n")
    }
  }
  
  # Filter 2: Exclude Chinese/Japanese cohorts from PFS analysis (Connor's request)
  if (grepl("PFS", scenario_name) && "Study" %in% names(data)) {
    chinese_studies <- c("Chinese", "China", "CGGA", "Chinese_Glioma_Genome")
    japanese_studies <- c("Japanese", "Japan")
    
    excluded_count <- 0
    for (study in c(chinese_studies, japanese_studies)) {
      study_count <- sum(data$Study == study, na.rm = TRUE)
      if (study_count > 0) {
        data <- data[data$Study != study, ]
        excluded_count <- excluded_count + study_count
        cat("Excluded", study_count, "patients from", study, "study (missing EOR/PS data)\n")
      }
    }
    if (excluded_count > 0) {
      cat("Total excluded from Chinese/Japanese cohorts:", excluded_count, "\n")
    }
  }
  
  # Filter 3: Handle MSKCC bias (Connor's major concern)
  if ("Study" %in% names(data)) {
    mskcc_count <- sum(data$Study == "MSKCC", na.rm = TRUE)
    if (mskcc_count > 0) {
      cat("⚠️  MSKCC BIAS WARNING: RT only coded if subsequent surgery (", mskcc_count, " patients)\n")
      cat("   - All MSKCC RT patients have progressed by definition\n")
      cat("   - Including MSKCC in sensitivity analysis only\n")
      
      # Create version without MSKCC for primary analysis
      data <- data[data$Study != "MSKCC", ]
      cat("Primary analysis excludes MSKCC (", nrow(data), " patients)\n")
    }
  }
  
  return(data)
}

# Function to run a scenario
run_scenario <- function(scenario_name, scenario_dir) {
  cat("\n🚀 Starting", scenario_name, "\n")
  cat(paste(rep("-", 50), collapse=""), "\n")
  
  start_time <- Sys.time()
  
  # Change to scenario directory
  original_dir <- getwd()
  setwd(scenario_dir)
  
  # Clean up any test_run.log files (created by PowerShell/IDE, not by R code)
  if (file.exists("test_run.log")) {
    unlink("test_run.log")
  }
  
  tryCatch({
    # Run the scenario in a fresh R process to avoid side effects
    # Use stdout = "" and stderr = "" to show output in real-time (not buffered)
    # This allows you to see progress as it happens
    cat("📝 Running analysis (output will appear below)...\n")
    flush.console()  # Force output to appear immediately
    
    # Use R 4.5.1 explicitly
    rscript_path <- Sys.getenv("RSCRIPT_PATH", unset = "Rscript")
    exit_status <- suppressWarnings(system2(rscript_path, args = c("run_analysis.R"),
                                            stdout = "", stderr = "", wait = TRUE))
    
    # Clean up test_run.log after running (in case it was created)
    if (file.exists("test_run.log")) {
      unlink("test_run.log")
    }
    
    end_time <- Sys.time()
    duration <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 2)

    # system2 returns exit status (0 = success, non-zero = failure)
    success <- is.null(exit_status) || exit_status == 0

    if (success) {
      cat("\n✅", scenario_name, "completed successfully in", duration, "minutes\n")
      cat("📁 Results saved in:", file.path(scenario_dir, "cleaned_data_output"), "\n")
      return(list(success = TRUE, duration = duration, error = NULL))
    } else {
      # Exit status indicates failure
      err_msg <- paste("Exit status:", exit_status, "- Check output above for error details")
      cat("\n❌", scenario_name, "failed after", duration, "minutes\n")
      cat("Error:", err_msg, "\n")
      return(list(success = FALSE, duration = duration, error = err_msg))
    }
    
  }, error = function(e) {
    end_time <- Sys.time()
    duration <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 2)
    
    cat("❌", scenario_name, "failed after", duration, "minutes\n")
    cat("Error:", e$message, "\n")
    
    # Capture the full error message including call stack if available
    error_msg <- tryCatch(paste(e$message, collapse = "\n"), error = function(.) "Unknown error")
    if (!is.null(e$call)) {
      error_msg <- paste0(error_msg, " (Call: ", deparse(e$call), ")")
    }
    
    return(list(success = FALSE, duration = duration, error = error_msg))
    
  }, finally = {
    # Clean up test_run.log before leaving directory
    if (file.exists("test_run.log")) {
      unlink("test_run.log")
    }
    # Return to original directory
    setwd(original_dir)
  })
}

# Define all scenarios (TCGA: 4; CGGA: 2 OS-only)
scenarios <- list(
  list(name = "TCGA: Radiotherapy + PFS", dir = "TCGA_analysis/TCGA_Radiotherapy_PFS"),
  list(name = "TCGA: Radiotherapy + OS",  dir = "TCGA_analysis/TCGA_Radiotherapy_OS"),
  list(name = "TCGA: Chemotherapy + PFS", dir = "TCGA_analysis/TCGA_Chemotherapy_PFS"),
  list(name = "TCGA: Chemotherapy + OS",  dir = "TCGA_analysis/TCGA_Chemotherapy_OS"),
  list(name = "CGGA: Radiotherapy + OS",  dir = "CGGA_analysis/CGGA_Radiotherapy_OS"),
  list(name = "CGGA: Chemotherapy + OS",  dir = "CGGA_analysis/CGGA_Chemotherapy_OS")
)

# Check that all scenario directories exist
cat("🔍 Checking scenario directories...\n")
missing_dirs <- c()
for (scenario in scenarios) {
  if (!dir.exists(scenario$dir)) {
    missing_dirs <- c(missing_dirs, scenario$dir)
  }
}

if (length(missing_dirs) > 0) {
  cat("❌ Missing scenario directories:\n")
  for (dir in missing_dirs) {
    cat("  -", dir, "\n")
  }
  stop("Please ensure all scenario directories exist before running this script.")
}

cat("✅ All scenario directories found\n")

# Record overall start time
overall_start_time <- Sys.time()

# Run all scenarios
results <- list()
for (i in seq_along(scenarios)) {
  scenario <- scenarios[[i]]
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
  cat("📊 RUNNING", toupper(scenario$name), "\n")
  cat("📁 Directory:", scenario$dir, "\n")
  cat("⏰ Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  
  result <- run_scenario(scenario$name, scenario$dir)
  
  # Ensure result is a valid list
  if (is.null(result) || !is.list(result)) {
    result <- list(success = FALSE, duration = 0, error = "No result returned from run_scenario")
  }
  
  # Add scenario metadata
  result$name <- scenario$name
  result$dir <- scenario$dir
  
  results[[i]] <- result
}

# Calculate overall duration
overall_end_time <- Sys.time()
overall_duration <- round(as.numeric(difftime(overall_end_time, overall_start_time, units = "mins")), 2)

# Print summary
cat("\n", paste(rep("=", 60), collapse=""), "\n")
cat("📋 FINAL SUMMARY\n")
cat(paste(rep("=", 60), collapse=""), "\n")
cat("⏰ Total execution time:", overall_duration, "minutes\n")
cat("📅 Completed at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Print results for each scenario
successful_scenarios <- 0
failed_scenarios <- 0

for (i in seq_along(results)) {
  result <- results[[i]]
  
  # Validate result structure
  if (is.null(result) || !is.list(result)) {
    cat("❌ Invalid result structure for scenario", i, "\n")
    failed_scenarios <- failed_scenarios + 1
    next
  }
  
  # Ensure result$success is a valid logical value
  success_value <- if (is.null(result$success) || length(result$success) == 0) FALSE else as.logical(result$success[1])
  status_icon <- if (success_value) "✅" else "❌"
  status_text <- if (success_value) "SUCCESS" else "FAILED"
  
  # Ensure we have a valid name
  scenario_name <- if (is.null(result$name) || result$name == "") paste("Scenario", i) else result$name
  
  # Ensure we have a valid duration
  duration <- if (is.null(result$duration) || is.na(result$duration)) 0 else result$duration
  
  cat(sprintf("%s %s (%s) - %.2f min\n", 
              status_icon, scenario_name, status_text, duration))
  
  if (isTRUE(success_value)) {
    cat(sprintf("   📁 Results: %s/cleaned_data_output/\n", result$dir))
    successful_scenarios <- successful_scenarios + 1
  } else {
    # Normalize error to single-line string
    err <- result$error
    if (is.null(err) || length(err) == 0) {
      err <- "No error message captured"
    } else if (length(err) > 1) {
      err <- paste(err, collapse = " | ")
    }
    cat(sprintf("   ❌ Error: %s\n", err))
    failed_scenarios <- failed_scenarios + 1
  }
  cat("\n")
}

# Final statistics
cat("📊 STATISTICS:\n")
cat(sprintf("   ✅ Successful: %d/%d scenarios\n", successful_scenarios, length(scenarios)))
cat(sprintf("   ❌ Failed: %d/%d scenarios\n", failed_scenarios, length(scenarios)))

if (successful_scenarios == length(scenarios)) {
  cat("\n🎉 ALL SCENARIOS COMPLETED SUCCESSFULLY!\n")
  cat("🔬 You now have comprehensive results for Igor's results section.\n")
  
  cat("\n📁 RESULTS LOCATIONS:\n")
  for (scenario in scenarios) {
    cat(sprintf("   • %s/cleaned_data_output/\n", scenario$dir))
  }
  
} else if (successful_scenarios > 0) {
  cat("\n⚠️  PARTIAL SUCCESS - Some scenarios completed successfully.\n")
  cat("📝 Check the error messages above for failed scenarios.\n")
  
} else {
  cat("\n💥 ALL SCENARIOS FAILED!\n")
  cat("🔧 Please check the error messages and fix issues before retrying.\n")
}

# Create a summary file
summary_file <- "analysis_summary.txt"
cat("\n📄 Creating summary file:", summary_file, "\n")

summary_content <- paste0(
  "GLIOMAS ANALYSIS - ALL SCENARIOS SUMMARY\n",
  "========================================\n",
  "Execution Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n",
  "Total Duration: ", overall_duration, " minutes\n",
  "Successful Scenarios: ", successful_scenarios, "/", length(scenarios), "\n",
  "Failed Scenarios: ", failed_scenarios, "/", length(scenarios), "\n\n",
  "SCENARIO DETAILS:\n",
  paste(sapply(seq_along(results), function(i) {
    result <- results[[i]]
    
    # Validate result structure
    if (is.null(result) || !is.list(result)) {
      return(paste0("- Scenario ", i, ": FAILED (0 min)\n  Error: Invalid result structure\n"))
    }
    
    # Ensure result$success is a valid logical value for summary file
    success_value <- if (is.null(result$success) || length(result$success) == 0) FALSE else result$success
    status <- if (success_value) "SUCCESS" else "FAILED"
    error_msg <- if (is.null(result$error) || result$error == "") "No error message captured" else result$error
    
    # Ensure we have valid values
    scenario_name <- if (is.null(result$name) || result$name == "") paste("Scenario", i) else result$name
    duration <- if (is.null(result$duration) || is.na(result$duration)) 0 else result$duration
    result_dir <- if (is.null(result$dir) || result$dir == "") paste("Scenario", i, "directory") else result$dir
    
    paste0(
      "- ", scenario_name, ": ", status, " (", duration, " min)\n",
      if (success_value) {
        paste0("  Results: ", result_dir, "/cleaned_data_output/\n")
      } else {
        paste0("  Error: ", error_msg, "\n")
      }
    )
  }), collapse = ""),
  "\nRESULTS LOCATIONS:\n",
  paste(sapply(scenarios, function(s) paste0("- ", s$dir, "/cleaned_data_output/")), collapse = "\n")
)

writeLines(summary_content, summary_file)

cat("✅ Summary saved to:", summary_file, "\n")

# Delete any Rplots.pdf files
if (file.exists("Rplots.pdf")) {
  file.remove("Rplots.pdf")
}

cat("\n🏁 Script execution completed!\n")
