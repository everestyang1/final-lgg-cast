#!/usr/bin/env Rscript

# Script to run only CGGA scenarios (Radiotherapy OS and Chemotherapy OS)

cat("🧠 RUNNING CGGA SCENARIOS ONLY\n")
cat(paste(rep("=", 50), collapse=""), "\n")

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  pdf(NULL)
}

# Call suppress_pdf at the beginning
suppress_pdf()

# Function to run a scenario (copied from run_all_scenarios.R)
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
    cat("📝 Running analysis (output will appear below)...\n")
    flush.console()
    
    exit_status <- suppressWarnings(system2("Rscript", args = c("run_analysis.R"), 
                                            stdout = "", stderr = "", wait = TRUE))
    
    # Clean up test_run.log after running (in case it was created)
    if (file.exists("test_run.log")) {
      unlink("test_run.log")
    }
    
    end_time <- Sys.time()
    duration <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 2)

    success <- is.null(exit_status) || exit_status == 0

    if (success) {
      cat("\n✅", scenario_name, "completed successfully in", duration, "minutes\n")
      cat("📁 Results saved in:", file.path(scenario_dir, "cleaned_data_output"), "\n")
      return(list(success = TRUE, duration = duration, error = NULL))
    } else {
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
    setwd(original_dir)
  })
}

# Define only CGGA scenarios
scenarios <- list(
  list(name = "CGGA: Radiotherapy + OS", dir = "CGGA_analysis/CGGA_Radiotherapy_OS"),
  list(name = "CGGA: Chemotherapy + OS", dir = "CGGA_analysis/CGGA_Chemotherapy_OS")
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

# Run both CGGA scenarios
results <- list()
for (i in seq_along(scenarios)) {
  scenario <- scenarios[[i]]
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
  cat("📊 RUNNING", toupper(scenario$name), "\n")
  cat("📁 Directory:", scenario$dir, "\n")
  cat("⏰ Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  
  result <- run_scenario(scenario$name, scenario$dir)
  
  if (is.null(result) || !is.list(result)) {
    result <- list(success = FALSE, duration = 0, error = "No result returned from run_scenario")
  }
  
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

successful_scenarios <- 0
failed_scenarios <- 0

for (i in seq_along(results)) {
  result <- results[[i]]
  
  if (is.null(result) || !is.list(result)) {
    cat("❌ Invalid result structure for scenario", i, "\n")
    failed_scenarios <- failed_scenarios + 1
    next
  }
  
  success_value <- if (is.null(result$success) || length(result$success) == 0) FALSE else as.logical(result$success[1])
  status_icon <- if (success_value) "✅" else "❌"
  status_text <- if (success_value) "SUCCESS" else "FAILED"
  
  scenario_name <- if (is.null(result$name) || result$name == "") paste("Scenario", i) else result$name
  duration <- if (is.null(result$duration) || is.na(result$duration)) 0 else result$duration
  
  cat(sprintf("%s %s (%s) - %.2f min\n", 
              status_icon, scenario_name, status_text, duration))
  
  if (isTRUE(success_value)) {
    cat(sprintf("   📁 Results: %s/cleaned_data_output/\n", result$dir))
    successful_scenarios <- successful_scenarios + 1
  } else {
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

cat("📊 STATISTICS:\n")
cat(sprintf("   ✅ Successful: %d/%d scenarios\n", successful_scenarios, length(scenarios)))
cat(sprintf("   ❌ Failed: %d/%d scenarios\n", failed_scenarios, length(scenarios)))

if (successful_scenarios == length(scenarios)) {
  cat("\n🎉 ALL CGGA SCENARIOS COMPLETED SUCCESSFULLY!\n")
} else if (successful_scenarios > 0) {
  cat("\n⚠️  PARTIAL SUCCESS - Some scenarios completed successfully.\n")
  cat("📝 Check the error messages above for failed scenarios.\n")
} else {
  cat("\n💥 ALL SCENARIOS FAILED!\n")
  cat("🔧 Please check the error messages and fix issues before retrying.\n")
}

# Delete any Rplots.pdf files
if (file.exists("Rplots.pdf")) {
  file.remove("Rplots.pdf")
}

cat("\n🏁 CGGA scenarios execution completed!\n")

