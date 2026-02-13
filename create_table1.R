#!/usr/bin/env Rscript

# Create comprehensive Table 1 with treatment stratification

library(dplyr)
library(gridExtra)
library(grid)
library(gtable)

# Load datasets
# For Table 1, we want comprehensive data showing both RT and Chemo stratification
# IMPORTANT: Use harmonized_input.csv (BEFORE filtering) to get complete patient counts
# The imputed_dataset.rds files have been filtered (EORTC22033, MSKCC excluded)
tcga_chemo_harmonized <- "TCGA_analysis/TCGA_Chemotherapy_OS/cleaned_data_output/harmonized_input.csv"
tcga_rt_harmonized <- "TCGA_analysis/TCGA_Radiotherapy_OS/cleaned_data_output/harmonized_input.csv"
cgga_harmonized <- "CGGA_analysis/CGGA_Radiotherapy_OS/cleaned_data_output/harmonized_input.csv"

# Load TCGA from Chemotherapy OS harmonized input (has all 291 patients, accurate Chemotherapy data)
if (file.exists(tcga_chemo_harmonized)) {
  tcga <- read.csv(tcga_chemo_harmonized, stringsAsFactors = FALSE)
  cat("Loaded TCGA from Chemotherapy OS harmonized_input.csv (complete dataset, n=", nrow(tcga), ").\n")
} else {
  stop("TCGA harmonized_input.csv not found: ", tcga_chemo_harmonized)
}

# Ensure Radiotherapy column exists and has correct values
# If Radiotherapy is missing or has issues, try to get it from Radiotherapy OS harmonized input
if (!"Radiotherapy" %in% names(tcga) || sum(is.na(tcga$Radiotherapy)) > 0) {
  if (file.exists(tcga_rt_harmonized)) {
    cat("Radiotherapy missing or has NAs, loading from Radiotherapy OS harmonized_input.csv...\n")
    tcga_rt <- read.csv(tcga_rt_harmonized, stringsAsFactors = FALSE)
    if ("Radiotherapy" %in% names(tcga_rt)) {
      match_cols <- c("Study", "OSmonths", "OSre", "Age", "Sex", "Grade", "IDH")
      match_cols <- match_cols[match_cols %in% names(tcga) & match_cols %in% names(tcga_rt)]
      
      if (length(match_cols) > 0) {
        tcga_rt_subset <- tcga_rt[, c(match_cols, "Radiotherapy")]
        tcga <- merge(tcga, tcga_rt_subset, by = match_cols, all.x = TRUE)
        cat("Merged Radiotherapy from TCGA_Radiotherapy_OS harmonized_input.csv.\n")
      }
    }
  }
}

# Load CGGA from harmonized input (complete dataset, before filtering)
if (file.exists(cgga_harmonized)) {
  cgga <- read.csv(cgga_harmonized, stringsAsFactors = FALSE)
  cat("Loaded CGGA from Radiotherapy OS harmonized_input.csv (complete dataset, n=", nrow(cgga), ").\n")
} else {
  stop("CGGA harmonized_input.csv not found: ", cgga_harmonized)
}

# Debug: Print column names to see what we have
cat("TCGA columns:", paste(names(tcga), collapse=", "), "\n")
cat("CGGA columns:", paste(names(cgga), collapse=", "), "\n")

# Convert to numeric
if ("OSmonths" %in% names(tcga)) tcga$OSmonths <- as.numeric(as.character(tcga$OSmonths))
if ("PFSmonths" %in% names(tcga)) tcga$PFSmonths <- as.numeric(as.character(tcga$PFSmonths))
if ("OSmonths" %in% names(cgga)) cgga$OSmonths <- as.numeric(as.character(cgga$OSmonths))

# Ensure Chemotherapy and Radiotherapy are numeric
# Check if columns exist, if not, create them with default values
if (!"Chemotherapy" %in% names(tcga)) {
  cat("Warning: Chemotherapy column not found in TCGA data. Creating with default value 0.\n")
  tcga$Chemotherapy <- 0
}
if (!"Radiotherapy" %in% names(tcga)) {
  cat("Warning: Radiotherapy column not found in TCGA data. Creating with default value 0.\n")
  tcga$Radiotherapy <- 0
}
if (!"Chemotherapy" %in% names(cgga)) {
  cat("Warning: Chemotherapy column not found in CGGA data. Creating with default value 0.\n")
  cgga$Chemotherapy <- 0
}
if (!"Radiotherapy" %in% names(cgga)) {
  cat("Warning: Radiotherapy column not found in CGGA data. Creating with default value 0.\n")
  cgga$Radiotherapy <- 0
}

# Convert to numeric and handle NAs
tcga$Chemotherapy <- as.numeric(as.character(tcga$Chemotherapy))
tcga$Radiotherapy <- as.numeric(as.character(tcga$Radiotherapy))
  # NOTE: Missing treatment is assumed to mean "no treatment" -- this is a common
  # convention in TCGA/CGGA annotation but should be verified against the codebook.
tcga$Chemotherapy[is.na(tcga$Chemotherapy)] <- 0
tcga$Radiotherapy[is.na(tcga$Radiotherapy)] <- 0

cgga$Chemotherapy <- as.numeric(as.character(cgga$Chemotherapy))
cgga$Radiotherapy <- as.numeric(as.character(cgga$Radiotherapy))
cgga$Chemotherapy[is.na(cgga$Chemotherapy)] <- 0
cgga$Radiotherapy[is.na(cgga$Radiotherapy)] <- 0

# Helper functions
fmt_cont <- function(x) {
  x_num <- as.numeric(as.character(x))
  x_num <- x_num[!is.na(x_num)]  # Remove NAs
  
  # Handle empty vectors
  if (length(x_num) == 0) {
    return("N/A")
  }
  
  # Calculate statistics
  x_mean <- mean(x_num)
  x_sd <- sd(x_num)
  x_min <- min(x_num)
  x_max <- max(x_num)
  
  # Handle case where sd is NA (only one value)
  if (is.na(x_sd)) {
    x_sd <- 0
  }
  
  # Format: Mean (SD) [Min-Max]
  # This is standard statistical notation: Mean with standard deviation in parentheses,
  # and range (min-max) in square brackets
  sprintf("%.1f (%.1f) [%.1f-%.1f]", x_mean, x_sd, x_min, x_max)
}

fmt_binary <- function(x) {
  x_num <- as.numeric(as.character(x))
  x_num <- x_num[!is.na(x_num)]  # Remove NAs
  
  # Handle empty vectors
  if (length(x_num) == 0) {
    return("0 (0.0%)")
  }
  
  n_yes <- sum(x_num == 1)
  n_tot <- length(x_num)
  pct <- if (n_tot > 0) (n_yes/n_tot)*100 else 0
  sprintf("%d (%.1f%%)", n_yes, pct)
}

fmt_categorical <- function(x) {
  tab <- table(x, useNA = "no")
  pct <- prop.table(tab) * 100
  paste(sprintf("%s: %d (%.1f%%)", names(tab), as.numeric(tab), pct), collapse = "; ")
}

# Function to create stratified table for one cohort
create_stratified_table <- function(data, cohort_name) {
  n_total <- nrow(data)
  
  # Debug: Print available columns
  cat("Available columns in", cohort_name, ":", paste(names(data), collapse=", "), "\n")
  
  # Ensure Radiotherapy and Chemotherapy exist
  if (!"Radiotherapy" %in% names(data)) {
    cat("Warning: Radiotherapy column not found. Available columns:", paste(names(data), collapse=", "), "\n")
    stop("Radiotherapy column not found in ", cohort_name, " data")
  }
  if (!"Chemotherapy" %in% names(data)) {
    cat("Warning: Chemotherapy column not found. Available columns:", paste(names(data), collapse=", "), "\n")
    stop("Chemotherapy column not found in ", cohort_name, " data")
  }
  
  # Convert to numeric, handling factors and character strings
  data$Radiotherapy <- as.numeric(as.character(data$Radiotherapy))
  data$Chemotherapy <- as.numeric(as.character(data$Chemotherapy))
  
  # Handle NAs - replace with 0
  data$Radiotherapy[is.na(data$Radiotherapy)] <- 0
  data$Chemotherapy[is.na(data$Chemotherapy)] <- 0
  
  # Create treatment groups
  # Note: Both Radiotherapy and Chemotherapy can have values > 1 in some datasets
  # (e.g., RT can be 0, 1, or 3; Chemo can be 0-3)
  # So we check for > 0 instead of == 1 to include all treated patients
  data$RT_group <- rep("No RT", nrow(data))
  data$RT_group[data$Radiotherapy > 0] <- "RT"  # Changed from == 1 to > 0
  
  data$Chemo_group <- rep("No Chemo", nrow(data))
  data$Chemo_group[data$Chemotherapy > 0] <- "Chemo"
  
  data$Treatment_combo <- paste(data$RT_group, data$Chemo_group, sep = " + ")
  
  # Overall
  n_overall <- n_total
  
  # RT groups (treat any value > 0 as RT)
  n_rt <- sum(data$Radiotherapy > 0, na.rm=TRUE)  # Changed from == 1 to > 0
  n_no_rt <- sum(data$Radiotherapy == 0, na.rm=TRUE)
  
  # Verify RT counts add up
  if (n_rt + n_no_rt != n_total) {
    cat("Warning: RT + No RT (", n_rt + n_no_rt, ") != Total (", n_total, ") in ", cohort_name, "\n")
  }
  
  # Chemo groups (treat any value > 0 as chemo)
  n_chemo <- sum(data$Chemotherapy > 0, na.rm=TRUE)
  n_no_chemo <- sum(data$Chemotherapy == 0, na.rm=TRUE)
  
  # Verify Chemo counts add up
  if (n_chemo + n_no_chemo != n_total) {
    cat("Warning: Chemo + No Chemo (", n_chemo + n_no_chemo, ") != Total (", n_total, ") in ", cohort_name, "\n")
  }
  
  table_rows <- list()
  
  # Header row
  table_rows[[1]] <- data.frame(
    Variable = "Characteristic",
    Overall = sprintf("n = %d", n_overall),
    RT = sprintf("n = %d", n_rt),
    No_RT = sprintf("n = %d", n_no_rt),
    Chemo = sprintf("n = %d", n_chemo),
    No_Chemo = sprintf("n = %d", n_no_chemo),
    stringsAsFactors = FALSE
  )
  
  # Age
  age_overall <- fmt_cont(data$Age)
  age_rt <- fmt_cont(data$Age[data$Radiotherapy > 0])
  age_no_rt <- fmt_cont(data$Age[data$Radiotherapy == 0])
  age_chemo <- fmt_cont(data$Age[data$Chemotherapy > 0])
  age_no_chemo <- fmt_cont(data$Age[data$Chemotherapy == 0])
  
  table_rows[[2]] <- data.frame(
    Variable = "Age, years",
    Overall = age_overall,
    RT = age_rt,
    No_RT = age_no_rt,
    Chemo = age_chemo,
    No_Chemo = age_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # Sex (Male)
  sex_overall <- fmt_binary(data$Sex)
  sex_rt <- fmt_binary(data$Sex[data$Radiotherapy > 0])
  sex_no_rt <- fmt_binary(data$Sex[data$Radiotherapy == 0])
  sex_chemo <- fmt_binary(data$Sex[data$Chemotherapy > 0])
  sex_no_chemo <- fmt_binary(data$Sex[data$Chemotherapy == 0])
  
  table_rows[[3]] <- data.frame(
    Variable = "Male sex",
    Overall = sex_overall,
    RT = sex_rt,
    No_RT = sex_no_rt,
    Chemo = sex_chemo,
    No_Chemo = sex_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # Grade 2
  grade2_overall <- fmt_binary(ifelse(data$Grade == 2, 1, 0))
  grade2_rt <- fmt_binary(ifelse(data$Grade[data$Radiotherapy > 0] == 2, 1, 0))
  grade2_no_rt <- fmt_binary(ifelse(data$Grade[data$Radiotherapy == 0] == 2, 1, 0))
  grade2_chemo <- fmt_binary(ifelse(data$Grade[data$Chemotherapy > 0] == 2, 1, 0))
  grade2_no_chemo <- fmt_binary(ifelse(data$Grade[data$Chemotherapy == 0] == 2, 1, 0))
  
  table_rows[[4]] <- data.frame(
    Variable = "WHO Grade 2",
    Overall = grade2_overall,
    RT = grade2_rt,
    No_RT = grade2_no_rt,
    Chemo = grade2_chemo,
    No_Chemo = grade2_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # Grade 3
  grade3_overall <- fmt_binary(ifelse(data$Grade == 3, 1, 0))
  grade3_rt <- fmt_binary(ifelse(data$Grade[data$Radiotherapy > 0] == 3, 1, 0))
  grade3_no_rt <- fmt_binary(ifelse(data$Grade[data$Radiotherapy == 0] == 3, 1, 0))
  grade3_chemo <- fmt_binary(ifelse(data$Grade[data$Chemotherapy > 0] == 3, 1, 0))
  grade3_no_chemo <- fmt_binary(ifelse(data$Grade[data$Chemotherapy == 0] == 3, 1, 0))
  
  table_rows[[5]] <- data.frame(
    Variable = "WHO Grade 3",
    Overall = grade3_overall,
    RT = grade3_rt,
    No_RT = grade3_no_rt,
    Chemo = grade3_chemo,
    No_Chemo = grade3_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # IDH-mutant
  idh_mut_overall <- fmt_binary(ifelse(data$IDH == "IDH-mutant", 1, 0))
  idh_mut_rt <- fmt_binary(ifelse(data$IDH[data$Radiotherapy > 0] == "IDH-mutant", 1, 0))
  idh_mut_no_rt <- fmt_binary(ifelse(data$IDH[data$Radiotherapy == 0] == "IDH-mutant", 1, 0))
  idh_mut_chemo <- fmt_binary(ifelse(data$IDH[data$Chemotherapy > 0] == "IDH-mutant", 1, 0))
  idh_mut_no_chemo <- fmt_binary(ifelse(data$IDH[data$Chemotherapy == 0] == "IDH-mutant", 1, 0))
  
  table_rows[[6]] <- data.frame(
    Variable = "IDH-mutant",
    Overall = idh_mut_overall,
    RT = idh_mut_rt,
    No_RT = idh_mut_no_rt,
    Chemo = idh_mut_chemo,
    No_Chemo = idh_mut_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # IDH-wildtype
  idh_wt_overall <- fmt_binary(ifelse(data$IDH == "IDH-wildtype", 1, 0))
  idh_wt_rt <- fmt_binary(ifelse(data$IDH[data$Radiotherapy > 0] == "IDH-wildtype", 1, 0))
  idh_wt_no_rt <- fmt_binary(ifelse(data$IDH[data$Radiotherapy == 0] == "IDH-wildtype", 1, 0))
  idh_wt_chemo <- fmt_binary(ifelse(data$IDH[data$Chemotherapy > 0] == "IDH-wildtype", 1, 0))
  idh_wt_no_chemo <- fmt_binary(ifelse(data$IDH[data$Chemotherapy == 0] == "IDH-wildtype", 1, 0))
  
  table_rows[[7]] <- data.frame(
    Variable = "IDH-wildtype",
    Overall = idh_wt_overall,
    RT = idh_wt_rt,
    No_RT = idh_wt_no_rt,
    Chemo = idh_wt_chemo,
    No_Chemo = idh_wt_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # OS months
  os_overall <- fmt_cont(data$OSmonths)
  os_rt <- fmt_cont(data$OSmonths[data$Radiotherapy > 0])
  os_no_rt <- fmt_cont(data$OSmonths[data$Radiotherapy == 0])
  os_chemo <- fmt_cont(data$OSmonths[data$Chemotherapy > 0])
  os_no_chemo <- fmt_cont(data$OSmonths[data$Chemotherapy == 0])
  
  table_rows[[8]] <- data.frame(
    Variable = "Overall survival, months",
    Overall = os_overall,
    RT = os_rt,
    No_RT = os_no_rt,
    Chemo = os_chemo,
    No_Chemo = os_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # OS events
  os_re_overall <- fmt_binary(data$OSre)
  os_re_rt <- fmt_binary(data$OSre[data$Radiotherapy > 0])
  os_re_no_rt <- fmt_binary(data$OSre[data$Radiotherapy == 0])
  os_re_chemo <- fmt_binary(data$OSre[data$Chemotherapy > 0])
  os_re_no_chemo <- fmt_binary(data$OSre[data$Chemotherapy == 0])
  
  table_rows[[9]] <- data.frame(
    Variable = "OS events (deaths)",
    Overall = os_re_overall,
    RT = os_re_rt,
    No_RT = os_re_no_rt,
    Chemo = os_re_chemo,
    No_Chemo = os_re_no_chemo,
    stringsAsFactors = FALSE
  )
  
  # PFS (if available)
  if ("PFSmonths" %in% names(data) && !all(is.na(data$PFSmonths))) {
    pfs_overall <- fmt_cont(data$PFSmonths)
    pfs_rt <- fmt_cont(data$PFSmonths[data$Radiotherapy > 0])
    pfs_no_rt <- fmt_cont(data$PFSmonths[data$Radiotherapy == 0])
    pfs_chemo <- fmt_cont(data$PFSmonths[data$Chemotherapy > 0])
    pfs_no_chemo <- fmt_cont(data$PFSmonths[data$Chemotherapy == 0])
    
    table_rows[[10]] <- data.frame(
      Variable = "Progression-free survival, months",
      Overall = pfs_overall,
      RT = pfs_rt,
      No_RT = pfs_no_rt,
      Chemo = pfs_chemo,
      No_Chemo = pfs_no_chemo,
      stringsAsFactors = FALSE
    )
    
    pfs_re_overall <- fmt_binary(data$PFSre)
    pfs_re_rt <- fmt_binary(data$PFSre[data$Radiotherapy > 0])
    pfs_re_no_rt <- fmt_binary(data$PFSre[data$Radiotherapy == 0])
    pfs_re_chemo <- fmt_binary(data$PFSre[data$Chemotherapy > 0])
    pfs_re_no_chemo <- fmt_binary(data$PFSre[data$Chemotherapy == 0])
    
    table_rows[[11]] <- data.frame(
      Variable = "PFS events",
      Overall = pfs_re_overall,
      RT = pfs_re_rt,
      No_RT = pfs_re_no_rt,
      Chemo = pfs_re_chemo,
      No_Chemo = pfs_re_no_chemo,
      stringsAsFactors = FALSE
    )
  }
  
  return(do.call(rbind, table_rows))
}

# Create tables for both cohorts
table_tcga <- create_stratified_table(tcga, "TCGA")
table_cgga <- create_stratified_table(cgga, "CGGA")

# Get actual counts for column headers
n_tcga_total <- nrow(tcga)
n_tcga_rt <- sum(tcga$Radiotherapy > 0, na.rm=TRUE)
n_tcga_no_rt <- sum(tcga$Radiotherapy == 0, na.rm=TRUE)
n_tcga_chemo <- sum(tcga$Chemotherapy > 0, na.rm=TRUE)
n_tcga_no_chemo <- sum(tcga$Chemotherapy == 0, na.rm=TRUE)

n_cgga_total <- nrow(cgga)
n_cgga_rt <- sum(cgga$Radiotherapy > 0, na.rm=TRUE)
n_cgga_no_rt <- sum(cgga$Radiotherapy == 0, na.rm=TRUE)
n_cgga_chemo <- sum(cgga$Chemotherapy > 0, na.rm=TRUE)
n_cgga_no_chemo <- sum(cgga$Chemotherapy == 0, na.rm=TRUE)

# Create a more readable format - separate tables for each cohort
# For TCGA
colnames(table_tcga) <- c("Variable", 
                          sprintf("Overall\n(n=%d)", n_tcga_total),
                          sprintf("RT\n(n=%d)", n_tcga_rt),
                          sprintf("No RT\n(n=%d)", n_tcga_no_rt),
                          sprintf("Chemo\n(n=%d)", n_tcga_chemo),
                          sprintf("No Chemo\n(n=%d)", n_tcga_no_chemo))

# For CGGA  
colnames(table_cgga) <- c("Variable",
                          sprintf("Overall\n(n=%d)", n_cgga_total),
                          sprintf("RT\n(n=%d)", n_cgga_rt),
                          sprintf("No RT\n(n=%d)", n_cgga_no_rt),
                          sprintf("Chemo\n(n=%d)", n_cgga_chemo),
                          sprintf("No Chemo\n(n=%d)", n_cgga_no_chemo))

# Remove row names to prevent NA column from appearing
rownames(table_tcga) <- NULL
rownames(table_cgga) <- NULL

# Create table grobs
tt <- ttheme_default(
  core=list(
    fg_params=list(fontsize=7, fontface="plain"),
    bg_params=list(fill=c("white", "gray95"))
  ),
  colhead=list(
    fg_params=list(fontsize=8, fontface="bold"),
    bg_params=list(fill="gray80")
  ),
  rowhead=list(
    fg_params=list(fontsize=7, fontface="plain"),
    bg_params=list(fill="white")
  )
)

g_tcga <- tableGrob(table_tcga, theme=tt, rows=NULL)
g_cgga <- tableGrob(table_cgga, theme=tt, rows=NULL)

# Add titles
title_tcga <- textGrob("TCGA Cohort", gp=gpar(fontsize=11, fontface="bold"))
title_cgga <- textGrob("CGGA Cohort", gp=gpar(fontsize=11, fontface="bold"))
padding <- unit(0.3, "line")

g_tcga <- gtable_add_rows(g_tcga, heights = grobHeight(title_tcga) + padding, pos = 0)
g_tcga <- gtable_add_grob(g_tcga, title_tcga, 1, 1, 1, ncol(g_tcga))

g_cgga <- gtable_add_rows(g_cgga, heights = grobHeight(title_cgga) + padding, pos = 0)
g_cgga <- gtable_add_grob(g_cgga, title_cgga, 1, 1, 1, ncol(g_cgga))

# Combine tables
g_combined <- rbind(g_tcga, g_cgga, size = "first")

# Add main title
main_title <- textGrob("Table 1: Patient Characteristics by Treatment Group", 
                       gp=gpar(fontsize=13, fontface="bold"))
g_combined <- gtable_add_rows(g_combined, heights = grobHeight(main_title) + unit(0.5, "line"), pos = 0)
g_combined <- gtable_add_grob(g_combined, main_title, 1, 1, 1, ncol(g_combined))

# Save as PNG
png("Table1.png", width=16, height=12, units="in", res=300, bg="white")
grid.draw(g_combined)
dev.off()

cat("Comprehensive Table 1 saved as: Table1.png\n")
cat("Dimensions: 16 x 12 inches at 300 DPI\n")
cat("\nTable includes:\n")
cat("- Overall cohort characteristics\n")
cat("- Characteristics stratified by Radiotherapy (RT vs No RT)\n")
cat("- Characteristics stratified by Chemotherapy (Chemo vs No Chemo)\n")
cat("- Both TCGA and CGGA cohorts\n")

