# Utility functions for glioma analysis

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Open a null PDF device to absorb plotting output.
  # Each call opens one device; close it when done plotting
  # to avoid hitting R's 63-device limit.
  pdf(NULL)
}

# Function to plot distribution of treatment effects
plot_effects_distribution <- function(results, method, horizon) {
  # Prevent Rplots.pdf generation
  suppress_pdf()
  
  effects_df <- data.frame(effects = results$predictions)
  
  if (var(effects_df$effects) == 0) {
    effects_df$effects <- jitter(effects_df$effects, amount = 0.01)
  }
  
  # Calculate the number of bins using the Freedman-Diaconis rule
  iqr <- IQR(effects_df$effects)
  n <- length(effects_df$effects)
  bin_width <- 2 * iqr / (n^(1/3))
  num_bins <- ceiling((max(effects_df$effects) - min(effects_df$effects)) / bin_width)
  
  print(paste("ATE:", results$ate[1]))
  print(paste("Mean of predictions:", mean(effects_df$effects)))
  
  p <- ggplot(effects_df, aes(x = effects)) +
    geom_histogram(bins = num_bins, fill = "lightblue", color = "black") +
    theme_bw() +
    labs(
      title = sprintf("Distribution of Treatment Effects at %d month Horizon (%s)", 
                      horizon, method),
      x = "Individual Treatment Effect",
      y = "Count"
    ) +
    theme(
      plot.title = element_text(size = 15, face = "bold", hjust = -0.1),
      axis.title.x = element_text(size = 18, face = "bold"),
      axis.title.y = element_text(size = 18, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 14, face = "bold")
    )
  
  ggsave(sprintf("treatment_effects_%s_%dm.png", method, horizon), p, 
         width = 7, height = 7)
}

# Function to plot treatment effects by covariate
plot_treatment_effects_by_covariate <- function(predictions, X, var_name, 
                                              keep_indices = NULL,
                                              title = "Treatment Effects by Covariate") {
    # Prevent Rplots.pdf generation
    suppress_pdf()
    if (!is.null(keep_indices)) {
        X <- X[keep_indices, ]
    }
    
    effects_df <- data.frame(
        effect = predictions$predictions,
        covariate = X[, var_name]
    )
    
    # Create appropriate plot based on variable type
    if (is.factor(X[, var_name]) || is.character(X[, var_name])) {
        # For categorical variables, use boxplot
        p <- ggplot(effects_df, aes(x = covariate, y = effect)) +
            geom_boxplot(fill = "lightblue", alpha = 0.7) +
            geom_jitter(width = 0.2, alpha = 0.3) +
            theme_bw() +
            labs(title = paste(title, "-", var_name),
                 x = var_name,
                 y = "Estimated Treatment Effect") +
            theme(axis.text.x = element_text(angle = 45, hjust = 1))
    } else {
        # For continuous variables, use scatter plot with loess
        p <- ggplot(effects_df, aes(x = covariate, y = effect)) +
            geom_point(alpha = 0.5) +
            geom_smooth(method = "loess", se = TRUE, color = "blue") +
            theme_bw() +
            labs(title = paste(title, "-", var_name),
                 x = var_name,
                 y = "Estimated Treatment Effect")
    }
    
    # Add horizontal line at y=0 for reference
    p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "red")
    
    # Save plot with appropriate filename
    filename <- paste0("effects_by_", tolower(gsub(" ", "_", var_name)), ".png")
    ggsave(filename, p, width = 8, height = 6)
    
    return(p)
}

# Function to plot treatment effects by molecular class
plot_treatment_effects_by_molecular_class <- function(predictions, X, 
                                                    title = "Treatment Effects by Molecular Class") {
    # Prevent Rplots.pdf generation
    suppress_pdf()
    effects_df <- data.frame(
        effect = predictions$predictions,
        molecular_class = X$MolecularClass
    )
    
    p <- ggplot(effects_df, aes(x = molecular_class, y = effect)) +
        geom_boxplot(fill = "lightblue", alpha = 0.7) +
        geom_jitter(width = 0.2, alpha = 0.3) +
        theme_bw() +
        labs(title = title,
             x = "Molecular Class",
             y = "Estimated Treatment Effect") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "red")
    
    ggsave("effects_by_molecular_class.png", p, width = 8, height = 6)
    return(p)
}

# Function to plot treatment effects by grade
plot_treatment_effects_by_grade <- function(predictions, X, 
                                          title = "Treatment Effects by Grade") {
    # Prevent Rplots.pdf generation
    suppress_pdf()
    effects_df <- data.frame(
        effect = predictions$predictions,
        grade = X$Grade
    )
    
    p <- ggplot(effects_df, aes(x = grade, y = effect)) +
        geom_boxplot(fill = "lightblue", alpha = 0.7) +
        geom_jitter(width = 0.2, alpha = 0.3) +
        theme_bw() +
        labs(title = title,
             x = "Grade",
             y = "Estimated Treatment Effect") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "red")
    
    ggsave("effects_by_grade.png", p, width = 8, height = 6)
    return(p)
}
