#!/usr/bin/env Rscript

# DAG Evaluation for Glioma Causal Survival Analysis
# Draws and evaluates Directed Acyclic Graphs for both TCGA and CGGA datasets
# to verify that the adjustment set satisfies the backdoor criterion.

# Install packages if needed
for (pkg in c("dagitty", "ggdag", "ggplot2", "gridExtra")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(dagitty)
library(ggdag)
library(ggplot2)
library(gridExtra)

cat("=============================================\n")
cat("  DAG Evaluation for Glioma Causal Analysis  \n")
cat("=============================================\n\n")

# Create output directory
output_dir <- "dag_evaluation_output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# Define causal structure for lower-grade glioma treatment analysis
# ============================================================================
#
# Domain knowledge (neuro-oncology):
#
# Pre-treatment molecular/clinical variables:
#   - IDH mutation: driver molecular alteration; strong prognostic factor;
#     necessary for 1p/19q codeletion; influences grade and treatment selection
#   - 1p/19q codeletion: defines oligodendroglioma subtype; strong prognostic
#     factor; associated with chemosensitivity (especially PCV)
#   - Grade: histological grade (II vs III); influences treatment aggressiveness
#   - Age: strong prognostic factor; influences treatment decisions
#   - Sex: minor prognostic factor; potential influence on treatment
#   - EOR (Extent of Resection): determined at surgery (pre-RT/Chemo);
#     affects prognosis and subsequent treatment decisions
#   - Other_Treatment: the alternative treatment modality (RT when studying
#     Chemo, and vice versa); treatment decisions are typically made together
#     by tumor board, so both are influenced by the same clinical factors
#
# Unmeasured confounders:
#   - KPS (Karnofsky Performance Status): strong prognostic factor and major
#     determinant of treatment decisions; unavailable in TCGA/CGGA
#   - Tumor_Location: eloquent location affects resection extent, treatment
#     decisions, and outcomes; not consistently coded in TCGA/CGGA
#
# Causal relationships:
#   IDH -> 1p/19q (IDH mutation is prerequisite for codeletion)
#   IDH -> Grade (IDH-mutant gliomas tend to be lower grade at presentation)
#   IDH -> Outcome (independent prognostic factor)
#   IDH -> Treatment (molecular status influences treatment decisions)
#   1p/19q -> Outcome (prognostic and predictive marker)
#   1p/19q -> Treatment (codeletion influences chemo recommendations)
#   Grade -> Treatment (higher grade -> more aggressive treatment)
#   Grade -> Outcome (strong prognostic factor)
#   Age -> Treatment (age influences treatment tolerance and decisions)
#   Age -> Outcome (strong prognostic factor)
#   Sex -> Treatment (potential minor influence)
#   Sex -> Outcome (potential minor prognostic factor)
#   EOR -> Treatment (resection extent influences adjuvant therapy plans)
#   EOR -> Outcome (prognostic factor)
#   Other_Tx -> Outcome (alternative treatment has independent effect)
#   KPS -> Treatment (performance status drives treatment decisions)
#   KPS -> Outcome (strong prognostic factor)
#   Tumor_Location -> EOR (eloquent location limits resection)
#   Tumor_Location -> Outcome (location affects prognosis)
#   Treatment -> Outcome (the causal effect of interest)
# ============================================================================

# --- TCGA DAG (has EOR) ---
# When studying Radiotherapy, Other_Tx = Chemotherapy (and vice versa)
# The structure is symmetric, so one DAG captures both scenarios.

tcga_dag_spec <- 'dag {
  bb = "0,0,1,1"

  Age [pos="0.1,0.3"]
  Sex [pos="0.1,0.7"]
  IDH [pos="0.25,0.15"]
  Codel_1p19q [pos="0.25,0.5"]
  Grade [pos="0.25,0.85"]
  EOR [pos="0.4,0.7"]
  Other_Tx [pos="0.55,0.15"]
  KPS [pos="0.55,0.5" latent]
  Tumor_Location [pos="0.4,0.9" latent]
  Treatment [pos="0.7,0.5" exposure]
  Outcome [pos="0.9,0.5" outcome]

  Age -> Treatment
  Age -> Outcome
  Sex -> Treatment
  Sex -> Outcome
  IDH -> Codel_1p19q
  IDH -> Grade
  IDH -> Treatment
  IDH -> Outcome
  Codel_1p19q -> Treatment
  Codel_1p19q -> Outcome
  Grade -> Treatment
  Grade -> Outcome
  EOR -> Treatment
  EOR -> Outcome
  Other_Tx -> Treatment
  Other_Tx -> Outcome
  KPS -> Treatment
  KPS -> Outcome
  Tumor_Location -> EOR
  Tumor_Location -> Outcome
  Treatment -> Outcome
}'

# --- CGGA DAG (no EOR) ---

cgga_dag_spec <- 'dag {
  bb = "0,0,1,1"

  Age [pos="0.1,0.3"]
  Sex [pos="0.1,0.7"]
  IDH [pos="0.25,0.15"]
  Codel_1p19q [pos="0.25,0.5"]
  Grade [pos="0.25,0.85"]
  Other_Tx [pos="0.5,0.15"]
  KPS [pos="0.5,0.5" latent]
  Tumor_Location [pos="0.5,0.85" latent]
  Treatment [pos="0.7,0.5" exposure]
  Outcome [pos="0.9,0.5" outcome]

  Age -> Treatment
  Age -> Outcome
  Sex -> Treatment
  Sex -> Outcome
  IDH -> Codel_1p19q
  IDH -> Grade
  IDH -> Treatment
  IDH -> Outcome
  Codel_1p19q -> Treatment
  Codel_1p19q -> Outcome
  Grade -> Treatment
  Grade -> Outcome
  Other_Tx -> Treatment
  Other_Tx -> Outcome
  KPS -> Treatment
  KPS -> Outcome
  Tumor_Location -> Treatment
  Tumor_Location -> Outcome
  Treatment -> Outcome
}'

# ============================================================================
# Parse and evaluate DAGs
# ============================================================================

evaluate_dag <- function(dag_spec, dataset_name, adjustment_set, output_dir) {

  cat("\n========================================\n")
  cat(" DAG Evaluation:", dataset_name, "\n")
  cat("========================================\n")

  dag <- dagitty(dag_spec)

  # --- 1. Identify all paths from Treatment to Outcome ---
  cat("\n1. Paths from Treatment to Outcome:\n")
  all_paths <- paths(dag, from = "Treatment", to = "Outcome")
  for (i in seq_along(all_paths$paths)) {
    status <- ifelse(all_paths$open[i], "OPEN (backdoor)", "CLOSED")
    cat("   ", all_paths$paths[i], " [", status, "]\n")
  }

  # --- 2. Minimal sufficient adjustment sets ---
  cat("\n2. Minimal sufficient adjustment sets (dagitty):\n")
  adj_sets <- adjustmentSets(dag, exposure = "Treatment", outcome = "Outcome",
                             type = "minimal", effect = "total")
  if (length(adj_sets) == 0) {
    cat("   WARNING: No sufficient adjustment set exists (unmeasured confounding).\n")
  } else {
    for (i in seq_along(adj_sets)) {
      cat("   Set", i, ":", paste(adj_sets[[i]], collapse = ", "), "\n")
    }
  }

  # --- 3. Canonical adjustment set ---
  cat("\n3. Canonical (maximal) adjustment set:\n")
  canon_sets <- adjustmentSets(dag, exposure = "Treatment", outcome = "Outcome",
                               type = "canonical", effect = "total")
  if (length(canon_sets) > 0) {
    cat("   ", paste(canon_sets[[1]], collapse = ", "), "\n")
  }

  # --- 4. Check our actual adjustment set ---
  cat("\n4. Evaluating our adjustment set:\n")
  cat("   Variables adjusted for:", paste(adjustment_set, collapse = ", "), "\n")

  # Check if adjustment set is sufficient
  is_sufficient <- isAdjustmentSet(dag, Z = adjustment_set,
                                    exposure = "Treatment", outcome = "Outcome")
  cat("   Satisfies backdoor criterion: ", is_sufficient, "\n")

  if (!is_sufficient) {
    cat("   ⚠  The adjustment set does NOT block all backdoor paths.\n")
    # Check which paths remain open after conditioning
    cat("   Checking conditional independencies...\n")
    impliedCI <- impliedConditionalIndependencies(dag)
    cat("   Number of implied conditional independencies:", length(impliedCI), "\n")
  } else {
    cat("   ✓  All backdoor paths are blocked by the adjustment set.\n")
  }

  # --- 5. Check for unobserved confounding ---
  cat("\n5. Latent (unmeasured) variables in the DAG:\n")
  latent_vars <- latents(dag)
  if (length(latent_vars) > 0) {
    cat("   ", paste(latent_vars, collapse = ", "), "\n")
    cat("   These variables create potential for residual confounding.\n")

    # Check adjustment sets ignoring latent variables (what's achievable)
    cat("\n   Achievable adjustment sets (treating latent vars as unobserved):\n")
    # dagitty automatically accounts for latent variables
    adj_sets_practical <- adjustmentSets(dag, exposure = "Treatment",
                                          outcome = "Outcome",
                                          type = "minimal", effect = "total")
    if (length(adj_sets_practical) == 0) {
      cat("   WARNING: No sufficient adjustment set exists given unmeasured confounders.\n")
      cat("   Causal identification requires sensitivity analysis for unmeasured confounding.\n")
    } else {
      for (i in seq_along(adj_sets_practical)) {
        cat("   Set", i, ":", paste(adj_sets_practical[[i]], collapse = ", "), "\n")
      }
    }
  } else {
    cat("   None (all confounders measured).\n")
  }

  # --- 6. Instrumental variable check ---
  cat("\n6. Instrumental variable check:\n")
  cat("   Verifying no included variables are instruments (affect outcome only through treatment).\n")
  iv_candidates <- instrumentalVariables(dag, exposure = "Treatment", outcome = "Outcome")
  if (length(iv_candidates) > 0) {
    cat("   Potential instrumental variables found:\n")
    for (iv in iv_candidates) {
      cat("     ", iv$I, "(conditioned on:", paste(iv$Z, collapse = ", "), ")\n")
    }
  } else {
    cat("   No instrumental variables identified.\n")
  }

  # --- 7. Testable implications ---
  cat("\n7. Testable implications of the DAG:\n")
  test_impl <- impliedConditionalIndependencies(dag)
  n_show <- min(length(test_impl), 10)
  if (n_show > 0) {
    for (i in seq_len(n_show)) {
      cat("   ", format(test_impl[[i]]), "\n")
    }
    if (length(test_impl) > n_show) {
      cat("   ... and", length(test_impl) - n_show, "more.\n")
    }
  }
  cat("   Total testable implications:", length(test_impl), "\n")

  # --- 8. Generate DAG plot ---
  cat("\n8. Generating DAG visualization...\n")

  tidy_dag <- tidy_dagitty(dag)
  dag_df <- as.data.frame(tidy_dag)

  # Mark node types for coloring
  dag_df$node_type <- "Confounder"
  dag_df$node_type[dag_df$name == "Treatment"] <- "Treatment"
  dag_df$node_type[dag_df$name == "Outcome"] <- "Outcome"
  dag_df$node_type[dag_df$name %in% latent_vars] <- "Unmeasured"
  dag_df$node_type[dag_df$name %in% adjustment_set] <- "Adjusted"

  p <- ggdag(dag, text = TRUE, use_labels = "name", node_size = 18) +
    theme_dag() +
    ggtitle(paste("Causal DAG:", dataset_name),
            subtitle = paste("Adjustment set sufficient:",
                             ifelse(is_sufficient, "YES", "NO"))) +
    theme(plot.title = element_text(size = 14, face = "bold"),
          plot.subtitle = element_text(size = 11))

  plot_file <- file.path(output_dir, paste0("dag_", tolower(dataset_name), ".png"))
  ggsave(plot_file, p, width = 10, height = 7, dpi = 150)
  cat("   Saved:", plot_file, "\n")

  # --- 9. Generate adjustment set visualization ---
  p_adj <- ggdag_adjustment_set(dag, exposure = "Treatment", outcome = "Outcome",
                                 text = TRUE, use_labels = "name", node_size = 16) +
    theme_dag() +
    ggtitle(paste("Minimal Adjustment Sets:", dataset_name)) +
    theme(plot.title = element_text(size = 14, face = "bold"))

  adj_plot_file <- file.path(output_dir,
                              paste0("dag_adjustment_sets_", tolower(dataset_name), ".png"))
  ggsave(adj_plot_file, p_adj, width = 12, height = 7, dpi = 150)
  cat("   Saved:", adj_plot_file, "\n")

  return(list(
    dag = dag,
    is_sufficient = is_sufficient,
    minimal_sets = adj_sets,
    latent_vars = latent_vars,
    testable_implications = test_impl
  ))
}

# ============================================================================
# Run evaluation for TCGA
# ============================================================================

# TCGA adjustment set: Age, Sex, Grade, IDH, Codel_1p19q, EOR, Other_Tx
tcga_adjustment <- c("Age", "Sex", "Grade", "IDH", "Codel_1p19q", "EOR", "Other_Tx")
tcga_result <- evaluate_dag(tcga_dag_spec, "TCGA", tcga_adjustment, output_dir)

# ============================================================================
# Run evaluation for CGGA
# ============================================================================

# CGGA adjustment set: Age, Sex, Grade, IDH, Codel_1p19q, Other_Tx (no EOR)
cgga_adjustment <- c("Age", "Sex", "Grade", "IDH", "Codel_1p19q", "Other_Tx")
cgga_result <- evaluate_dag(cgga_dag_spec, "CGGA", cgga_adjustment, output_dir)

# ============================================================================
# Summary report
# ============================================================================

cat("\n\n=============================================\n")
cat("            SUMMARY REPORT                   \n")
cat("=============================================\n\n")

cat("TCGA Dataset:\n")
cat("  Measured confounders: Age, Sex, Grade, IDH, 1p/19q, EOR, Other Treatment\n")
cat("  Adjustment set sufficient: ", tcga_result$is_sufficient, "\n")
cat("  Unmeasured confounders: ", paste(tcga_result$latent_vars, collapse = ", "), "\n")
cat("  Number of minimal sufficient sets: ", length(tcga_result$minimal_sets), "\n")
cat("  Testable implications: ", length(tcga_result$testable_implications), "\n\n")

cat("CGGA Dataset:\n")
cat("  Measured confounders: Age, Sex, Grade, IDH, 1p/19q, Other Treatment\n")
cat("  Adjustment set sufficient: ", cgga_result$is_sufficient, "\n")
cat("  Unmeasured confounders: ", paste(cgga_result$latent_vars, collapse = ", "), "\n")
cat("  Number of minimal sufficient sets: ", length(cgga_result$minimal_sets), "\n")
cat("  Testable implications: ", length(cgga_result$testable_implications), "\n\n")

cat("Interpretation:\n")
if (!tcga_result$is_sufficient || !cgga_result$is_sufficient) {
  cat("  ⚠  The current adjustment set is INSUFFICIENT to block all backdoor paths\n")
  cat("     due to unmeasured confounders (KPS, Tumor Location).\n")
  cat("     This means the causal effect estimates may be subject to residual\n")
  cat("     confounding bias. The analysis includes an unobserved confounder\n")
  cat("     sensitivity test (Rosenbaum bounds) to assess the robustness of\n")
  cat("     findings to unmeasured confounding.\n\n")
  cat("  Mitigation strategies employed in this analysis:\n")
  cat("    1. Overlap weighting to focus on comparable patients\n")
  cat("    2. Elastic-net propensity score to balance measured confounders\n")
  cat("    3. Causal survival forest for flexible treatment effect estimation\n")
  cat("    4. Sensitivity analysis for unmeasured confounding (Gamma bounds)\n")
  cat("    5. Placebo treatment test to detect model mis-specification\n")
} else {
  cat("  ✓  The current adjustment set is SUFFICIENT to identify the causal effect.\n")
}

cat("\nNote on unmeasured confounders:\n")
cat("  - KPS (Karnofsky Performance Status): Major prognostic/treatment-selection\n")
cat("    factor unavailable in public TCGA/CGGA datasets. In lower-grade gliomas,\n")
cat("    most patients have high KPS (>70), reducing confounding potential.\n")
cat("  - Tumor Location: Affects resection extent and prognosis. Partially\n")
cat("    captured through EOR in TCGA (not CGGA).\n")

# Save summary to text file
sink(file.path(output_dir, "dag_evaluation_summary.txt"))
cat("DAG Evaluation Summary\n")
cat("Generated:", format(Sys.time()), "\n\n")
cat("TCGA - Backdoor criterion satisfied:", tcga_result$is_sufficient, "\n")
cat("CGGA - Backdoor criterion satisfied:", cgga_result$is_sufficient, "\n\n")

cat("TCGA minimal adjustment sets:\n")
for (i in seq_along(tcga_result$minimal_sets)) {
  cat("  ", paste(tcga_result$minimal_sets[[i]], collapse = ", "), "\n")
}
cat("\nCGGA minimal adjustment sets:\n")
for (i in seq_along(cgga_result$minimal_sets)) {
  cat("  ", paste(cgga_result$minimal_sets[[i]], collapse = ", "), "\n")
}
sink()

cat("\nAll outputs saved to:", output_dir, "/\n")
cat("Done.\n")
