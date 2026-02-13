#!/usr/bin/env Rscript

# Create Table 2: ATE estimates for RMST and SP (train and test) with 95% CIs

library(dplyr)
library(gridExtra)
library(grid)
library(gtable)

# Function to calculate 95% CI
calc_ci <- function(ate, se) {
  lower <- ate - 1.96 * se
  upper <- ate + 1.96 * se
  return(list(lower = lower, upper = upper))
}

# Function to format ATE with CI
format_ate_ci <- function(ate, se) {
  ci <- calc_ci(ate, se)
  sprintf("%.3f (%.3f, %.3f)", ate, ci$lower, ci$upper)
}

# Function to load and process ATE data
load_ate_data <- function(scenario_path, outcome_type) {
  sp_file <- file.path(scenario_path, "cleaned_data_output", "causal_forest_results", "train_and_test_ATE_SP.csv")
  rmst_file <- file.path(scenario_path, "cleaned_data_output", "causal_forest_results", "train_and_test_ATE_RMST.csv")
  
  if (!file.exists(sp_file) || !file.exists(rmst_file)) {
    return(NULL)
  }
  
  sp_data <- read.csv(sp_file, stringsAsFactors = FALSE)
  rmst_data <- read.csv(rmst_file, stringsAsFactors = FALSE)
  
  # Select key horizons: 12, 24, 36, 48, 60, 72, 84, 96, 108, 120
  key_horizons <- c(12, 24, 36, 48, 60, 72, 84, 96, 108, 120)
  sp_data <- sp_data[sp_data$horizon_sel %in% key_horizons, ]
  rmst_data <- rmst_data[rmst_data$horizon_sel %in% key_horizons, ]
  
  # Create formatted strings
  result <- list()
  
  for (i in 1:nrow(sp_data)) {
    horizon <- sp_data$horizon_sel[i]
    
    # Check for matching horizon in RMST data
    rmst_idx <- which(rmst_data$horizon_sel == horizon)
    if (length(rmst_idx) == 0) {
      next  # Skip if horizon not found in RMST data
    }
    rmst_idx <- rmst_idx[1]  # Take first match
    
    # SP: Train
    sp_train <- format_ate_ci(sp_data$ATE_estimate_train_SP[i], sp_data$ATE_se_train_SP[i])
    
    # SP: Test (using conservative SE)
    sp_test <- format_ate_ci(sp_data$ATE_estimate_test_pred_SP[i], sp_data$ATE_se_test_conservative_SP[i])
    
    # RMST: Train
    rmst_train <- format_ate_ci(rmst_data$ATE_estimate_train_RMST[rmst_idx], rmst_data$ATE_se_train_RMST[rmst_idx])
    
    # RMST: Test (using conservative SE)
    rmst_test <- format_ate_ci(rmst_data$ATE_estimate_test_pred_RMST[rmst_idx], rmst_data$ATE_se_test_conservative_RMST[rmst_idx])
    
    result[[as.character(horizon)]] <- list(
      horizon = horizon,
      sp_train = sp_train,
      sp_test = sp_test,
      rmst_train = rmst_train,
      rmst_test = rmst_test
    )
  }
  
  return(result)
}

# Define scenarios
scenarios <- list(
  list(name = "TCGA RT OS", path = "TCGA_analysis/TCGA_Radiotherapy_OS"),
  list(name = "TCGA RT PFS", path = "TCGA_analysis/TCGA_Radiotherapy_PFS"),
  list(name = "TCGA Chemo OS", path = "TCGA_analysis/TCGA_Chemotherapy_OS"),
  list(name = "TCGA Chemo PFS", path = "TCGA_analysis/TCGA_Chemotherapy_PFS"),
  list(name = "CGGA RT OS", path = "CGGA_analysis/CGGA_Radiotherapy_OS"),
  list(name = "CGGA Chemo OS", path = "CGGA_analysis/CGGA_Chemotherapy_OS")
)

# Load all data
all_data <- list()
for (scenario in scenarios) {
  data <- load_ate_data(scenario$path, scenario$name)
  if (!is.null(data)) {
    all_data[[scenario$name]] <- data
  }
}

# Build table - we'll create separate tables for SP and RMST, or combine key horizons
# Let's create a comprehensive table with key time points: 12, 36, 48, 96 months

key_horizons_display <- c(12, 36, 48, 96)
table_rows <- list()

for (scenario_name in names(all_data)) {
  scenario_data <- all_data[[scenario_name]]
  
  for (horizon in key_horizons_display) {
    if (as.character(horizon) %in% names(scenario_data)) {
      h_data <- scenario_data[[as.character(horizon)]]
      
      # Add row for SP
      table_rows[[length(table_rows) + 1]] <- data.frame(
        Scenario = scenario_name,
        Horizon = sprintf("%d months", horizon),
        Outcome = "SP",
        Train = h_data$sp_train,
        Test = h_data$sp_test,
        stringsAsFactors = FALSE
      )
      
      # Add row for RMST
      table_rows[[length(table_rows) + 1]] <- data.frame(
        Scenario = scenario_name,
        Horizon = sprintf("%d months", horizon),
        Outcome = "RMST",
        Train = h_data$rmst_train,
        Test = h_data$rmst_test,
        stringsAsFactors = FALSE
      )
    }
  }
}

# Combine all rows
table_data <- do.call(rbind, table_rows)

# Reorder columns for better display
table_data <- table_data[, c("Scenario", "Horizon", "Outcome", "Train", "Test")]

# Create a more compact format - group by scenario and show horizons as columns
# Actually, let's keep it simple: Scenario | Horizon | SP Train | SP Test | RMST Train | RMST Test

table_compact <- data.frame(
  Scenario = character(),
  Horizon = character(),
  SP_Train = character(),
  SP_Test = character(),
  RMST_Train = character(),
  RMST_Test = character(),
  stringsAsFactors = FALSE
)

for (scenario_name in names(all_data)) {
  scenario_data <- all_data[[scenario_name]]
  
  for (horizon in key_horizons_display) {
    if (as.character(horizon) %in% names(scenario_data)) {
      h_data <- scenario_data[[as.character(horizon)]]
      
      table_compact <- rbind(table_compact, data.frame(
        Scenario = scenario_name,
        Horizon = sprintf("%d", horizon),
        SP_Train = h_data$sp_train,
        SP_Test = h_data$sp_test,
        RMST_Train = h_data$rmst_train,
        RMST_Test = h_data$rmst_test,
        stringsAsFactors = FALSE
      ))
    }
  }
}

# Create table grob
colnames(table_compact) <- c("Scenario", "Horizon\n(months)", "SP Train\nATE (95% CI)", 
                              "SP Test\nATE (95% CI)", "RMST Train\nATE (95% CI)", 
                              "RMST Test\nATE (95% CI)")

tt <- ttheme_default(
  core=list(
    fg_params=list(fontsize=8, fontface="plain"),
    bg_params=list(fill=c("white", "gray95"))
  ),
  colhead=list(
    fg_params=list(fontsize=9, fontface="bold"),
    bg_params=list(fill="gray80")
  ),
  rowhead=list(
    fg_params=list(fontsize=8, fontface="plain"),
    bg_params=list(fill="white")
  )
)

g <- tableGrob(table_compact, theme=tt, rows=NULL)

# Add title
title <- textGrob("Table 2: Average Treatment Effect (ATE) Estimates with 95% Confidence Intervals", 
                  gp=gpar(fontsize=12, fontface="bold"))
padding <- unit(0.5, "line")
g <- gtable_add_rows(g, heights = grobHeight(title) + padding, pos = 0)
g <- gtable_add_grob(g, title, 1, 1, 1, ncol(g))

# Save as PNG
png("Table2.png", width=14, height=10, units="in", res=300, bg="white")
grid.draw(g)
dev.off()

cat("Table 2 saved as: Table2.png\n")
cat("Dimensions: 14 x 10 inches at 300 DPI\n")
cat("\nTable includes ATE estimates for:\n")
cat("- Survival Probability (SP) and Restricted Mean Survival Time (RMST)\n")
cat("- Train and Test data splits\n")
cat("- Key time horizons: 12, 36, 48, 96 months\n")
cat("- All 6 scenarios from Figure 1\n")

