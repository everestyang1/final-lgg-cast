#!/usr/bin/env Rscript
# create_zoomed_cast_curves.R
# Regenerate CAST curve plots with zoomed y-axes so point estimates are visible
# and error bars extend beyond the y-axis limits (clipped, not removed).

library(ggplot2)
library(dplyr)
library(scales)

base_dir <- getwd()

scenarios <- list(
  list(name = "TCGA_Chemo_OS",  path = "TCGA_analysis/TCGA_Chemotherapy_OS"),
  list(name = "TCGA_Chemo_PFS", path = "TCGA_analysis/TCGA_Chemotherapy_PFS"),
  list(name = "TCGA_RT_OS",     path = "TCGA_analysis/TCGA_Radiotherapy_OS"),
  list(name = "TCGA_RT_PFS",    path = "TCGA_analysis/TCGA_Radiotherapy_PFS"),
  list(name = "CGGA_Chemo_OS",  path = "CGGA_analysis/CGGA_Chemotherapy_OS"),
  list(name = "CGGA_RT_OS",     path = "CGGA_analysis/CGGA_Radiotherapy_OS")
)

metrics <- c("SP", "RMST")

# Output directory for zoomed plots
zoomed_dir <- file.path(base_dir, "zoomed_figures")
dir.create(zoomed_dir, showWarnings = FALSE, recursive = TRUE)

make_cast_plot <- function(ate_df, np_df, par_df, metric, scenario_name, output_path) {
  # Determine column names based on metric
  est_col  <- paste0("ATE_estimate_test_pred_", metric)
  se_col   <- paste0("ATE_se_test_eval_", metric)

  # Extract point estimates and compute error bars
  pts <- data.frame(
    horizon = ate_df$horizon_sel,
    est     = ate_df[[est_col]],
    se      = ate_df[[se_col]]
  )
  pts$lower <- pts$est - 1.96 * pts$se
  pts$upper <- pts$est + 1.96 * pts$se

  # Compute smart y-axis limits from point estimates and smooth curves
  all_values <- pts$est
  if (!is.null(np_df) && nrow(np_df) > 0) {
    all_values <- c(all_values, np_df$effect)
    # Include NP confidence band but cap at reasonable range
    np_band_vals <- c(np_df$lower, np_df$upper)
    np_band_vals <- np_band_vals[is.finite(np_band_vals)]
    if (length(np_band_vals) > 0) {
      # Only include NP band values within 3x the point estimate range
      pt_range <- diff(range(pts$est, na.rm = TRUE))
      if (pt_range < 0.01) pt_range <- 0.1
      pt_center <- mean(range(pts$est, na.rm = TRUE))
      reasonable <- np_band_vals[abs(np_band_vals - pt_center) < 3 * pt_range]
      if (length(reasonable) > 0) all_values <- c(all_values, reasonable)
    }
  }
  if (!is.null(par_df) && nrow(par_df) > 0) {
    all_values <- c(all_values, par_df$effect)
  }

  all_values <- all_values[is.finite(all_values)]
  if (length(all_values) == 0) {
    cat("  Skipping", scenario_name, metric, "- no finite values\n")
    return(invisible(NULL))
  }

  val_range <- diff(range(all_values))
  if (val_range < 0.01) val_range <- 0.1  # minimum range
  padding <- val_range * 0.35
  ymin <- min(all_values) - padding
  ymax <- max(all_values) + padding

  # Ensure zero is visible if it's near the data range
  if (ymin > 0 && ymin < val_range * 0.5) ymin <- -padding * 0.3
  if (ymax < 0 && ymax > -val_range * 0.5) ymax <- padding * 0.3

  # Y-axis label
  ylab <- if (metric == "SP") {
    "Average Treatment Effect (Survival Probability)"
  } else {
    "Average Treatment Effect (RMST, months)"
  }

  # Clean scenario name for title
  title_name <- gsub("_", " ", scenario_name)

  # Minimum CI band half-width for visual visibility (0.8% of y-axis range)
  y_range <- ymax - ymin
  min_half_width <- y_range * 0.008

  # Build the plot
  p <- ggplot() +
    # Zero reference line
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5)

  # Add nonparametric band and curve (with visible CI boundary lines)
  if (!is.null(np_df) && nrow(np_df) > 0) {
    np_plot <- np_df
    band_half_width <- (np_plot$upper - np_plot$lower) / 2
    too_narrow <- band_half_width < min_half_width
    if (any(too_narrow)) {
      center <- (np_plot$upper + np_plot$lower) / 2
      np_plot$upper[too_narrow] <- center[too_narrow] + min_half_width
      np_plot$lower[too_narrow] <- center[too_narrow] - min_half_width
    }
    p <- p +
      geom_ribbon(data = np_plot, aes(x = horizons, ymin = lower, ymax = upper),
                  fill = "firebrick3", alpha = 0.20) +
      geom_line(data = np_plot, aes(x = horizons, y = upper),
                color = "firebrick3", linewidth = 0.3, alpha = 0.5) +
      geom_line(data = np_plot, aes(x = horizons, y = lower),
                color = "firebrick3", linewidth = 0.3, alpha = 0.5) +
      geom_line(data = np_df, aes(x = horizons, y = effect),
                color = "firebrick3", linewidth = 1)
  }

  # Add parametric band and curve (with visible CI boundary lines)
  if (!is.null(par_df) && nrow(par_df) > 0) {
    par_plot <- par_df
    band_half_width <- (par_plot$upper - par_plot$lower) / 2
    too_narrow <- band_half_width < min_half_width
    if (any(too_narrow)) {
      center <- (par_plot$upper + par_plot$lower) / 2
      par_plot$upper[too_narrow] <- center[too_narrow] + min_half_width
      par_plot$lower[too_narrow] <- center[too_narrow] - min_half_width
    }
    p <- p +
      geom_ribbon(data = par_plot, aes(x = horizons, ymin = lower, ymax = upper),
                  fill = "steelblue", alpha = 0.15) +
      geom_line(data = par_plot, aes(x = horizons, y = upper),
                color = "steelblue", linewidth = 0.3, alpha = 0.5) +
      geom_line(data = par_plot, aes(x = horizons, y = lower),
                color = "steelblue", linewidth = 0.3, alpha = 0.5) +
      geom_line(data = par_plot, aes(x = horizons, y = effect),
                color = "steelblue", linewidth = 1, linetype = "dashed")
  }

  # Add points with error bars (these will be clipped by coord_cartesian)
  p <- p +
    geom_errorbar(data = pts, aes(x = horizon, ymin = lower, ymax = upper),
                  width = 3, color = "black", linewidth = 0.4) +
    geom_point(data = pts, aes(x = horizon, y = est),
               color = "black", size = 2.5, shape = 16)

  # Apply zoomed y-axis (clips rather than removing data)
  p <- p +
    coord_cartesian(ylim = c(ymin, ymax)) +
    scale_x_continuous(breaks = seq(12, 120, by = 12)) +
    labs(
      title = paste0(title_name, " - ", metric),
      x = "Time Horizon (months)",
      y = ylab
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 11),
      plot.margin = margin(10, 15, 10, 10)
    )

  ggsave(output_path, p, width = 8, height = 5, dpi = 300, bg = "white")
  cat("  Saved:", output_path, "\n")
}

make_subgroup_plot <- function(sg_df, metric, scenario_name, output_path) {
  if (is.null(sg_df) || nrow(sg_df) == 0) {
    cat("  Skipping subgroup", scenario_name, metric, "- no data\n")
    return(invisible(NULL))
  }

  ylab <- if (metric == "SP") {
    "Average Treatment Effect (Survival Probability)"
  } else {
    "Average Treatment Effect (RMST, months)"
  }

  title_name <- gsub("_", " ", scenario_name)

  # Compute smart y-axis from point estimates
  all_est <- sg_df$ATE[is.finite(sg_df$ATE)]
  if (length(all_est) == 0) return(invisible(NULL))

  val_range <- diff(range(all_est))
  if (val_range < 0.01) val_range <- 0.1
  padding <- val_range * 0.35
  ymin <- min(all_est) - padding
  ymax <- max(all_est) + padding
  if (ymin > 0 && ymin < val_range * 0.5) ymin <- -padding * 0.3
  if (ymax < 0 && ymax > -val_range * 0.5) ymax <- padding * 0.3

  p <- ggplot(sg_df, aes(x = Horizon, y = ATE, color = Subgroup, fill = Subgroup)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.1, color = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    coord_cartesian(ylim = c(ymin, ymax)) +
    scale_x_continuous(breaks = seq(12, 120, by = 12)) +
    scale_color_brewer(palette = "Set1") +
    scale_fill_brewer(palette = "Set1") +
    labs(
      title = paste0("Subgroup CAST Curves: ", title_name, " - ", metric),
      x = "Time Horizon (months)",
      y = ylab,
      color = "Subgroup",
      fill = "Subgroup"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      plot.margin = margin(10, 15, 10, 10)
    ) +
    guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

  ggsave(output_path, p, width = 9, height = 6, dpi = 300, bg = "white")
  cat("  Saved:", output_path, "\n")
}

# Main loop
cat("=== Generating zoomed CAST curve plots ===\n\n")

for (sc in scenarios) {
  cat("Processing:", sc$name, "\n")

  results_dir <- file.path(base_dir, sc$path, "cleaned_data_output")
  cf_dir      <- file.path(results_dir, "causal_forest_results")
  tv_dir      <- file.path(results_dir, "time_varying_effects_results")
  sg_dir      <- file.path(results_dir, "subgroup_cast_curves")

  for (m in metrics) {
    # Read ATE data
    ate_file <- file.path(cf_dir, paste0("train_and_test_ATE_", m, ".csv"))
    if (!file.exists(ate_file)) {
      cat("  Missing:", ate_file, "\n")
      next
    }
    ate_df <- read.csv(ate_file)

    # Read nonparametric predictions
    np_file <- file.path(tv_dir, paste0("nonparametric_predictions_", m, ".csv"))
    np_df <- if (file.exists(np_file)) read.csv(np_file) else NULL

    # Read parametric predictions
    par_file <- file.path(tv_dir, paste0("parametric_predictions_", m, ".csv"))
    par_df <- if (file.exists(par_file)) read.csv(par_file) else NULL

    # Generate zoomed CAST curve
    out_file <- file.path(zoomed_dir, paste0("cast_", sc$name, "_", m, ".png"))
    tryCatch(
      make_cast_plot(ate_df, np_df, par_df, m, sc$name, out_file),
      error = function(e) cat("  ERROR:", conditionMessage(e), "\n")
    )

    # Generate zoomed subgroup CAST curve
    sg_file <- file.path(sg_dir, paste0("subgroup_cast_curves_", m, "_data.csv"))
    if (file.exists(sg_file)) {
      sg_df <- read.csv(sg_file)
      sg_out <- file.path(zoomed_dir, paste0("subgroup_", sc$name, "_", m, ".png"))
      tryCatch(
        make_subgroup_plot(sg_df, m, sc$name, sg_out),
        error = function(e) cat("  ERROR subgroup:", conditionMessage(e), "\n")
      )
    }
  }
}

cat("\n=== Done. Zoomed figures saved to:", zoomed_dir, "===\n")
