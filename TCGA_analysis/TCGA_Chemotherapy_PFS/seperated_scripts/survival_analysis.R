# Survival analysis functions for glioma analysis

# Function to prevent Rplots.pdf generation
suppress_pdf <- function() {
  # Close any accumulated null devices first to prevent device leak
  while (grDevices::dev.cur() > 1) { grDevices::dev.off() }
  pdf(NULL)
}

# Function to run Kaplan-Meier survival analysis
run_kaplan_meier_analysis <- function(times, events, treatment, output_dir = ".", verbose = FALSE) {
  # Prevent Rplots.pdf generation
  suppress_pdf()
  # Create output directory if it doesn't exist
  dir.create(output_dir, showWarnings = FALSE)
  
  # Print lengths of input vectors for debugging if verbose
  if (verbose) {
    cat("Length of times:", length(times), "\n")
    cat("Length of events:", length(events), "\n")
    cat("Length of treatment:", length(treatment), "\n")
  }
  
  # Ensure all inputs have the same length
  if (length(times) != length(events) || length(times) != length(treatment)) {
    stop("Input vectors must have the same length")
  }
  
  # Check for NA values
  if (verbose) {
    cat("NA values in times:", sum(is.na(times)), "\n")
    cat("NA values in events:", sum(is.na(events)), "\n")
    cat("NA values in treatment:", sum(is.na(treatment)), "\n")
    
    # Check class of treatment variable
    cat("Class of treatment variable:", class(treatment), "\n")
  }
  
  # Convert treatment to factor if it's not already
  if (!is.factor(treatment)) {
    if (verbose) cat("Converting treatment to factor\n")
    treatment <- as.factor(treatment)
  }
  
  # Print levels of treatment factor if verbose
  if (verbose) {
    cat("Levels of treatment factor:", paste(levels(treatment), collapse=", "), "\n")
  }
  
  # Remove rows with NA values
  valid_rows <- !is.na(times) & !is.na(events) & !is.na(treatment)
  times <- times[valid_rows]
  events <- events[valid_rows]
  treatment <- treatment[valid_rows]
  
  if (verbose) {
    cat("After removing NAs - Length of times:", length(times), "\n")
    cat("After removing NAs - Length of events:", length(events), "\n")
    cat("After removing NAs - Length of treatment:", length(treatment), "\n")
  }
  
  # Prepare the data for KM plots
  data_KM <- data.frame(
    times = times,
    events = events,
    treatment = treatment
  )
  
  # Print data_KM dimensions for debugging if verbose
  if (verbose) {
    cat("data_KM dimensions:", dim(data_KM)[1], "rows,", dim(data_KM)[2], "columns\n")
  }
  
  # Create a Surv object
  surv_object_KM <- Surv(time = times, event = events)
  
  # Print surv_object_KM dimensions for debugging if verbose
  if (verbose) {
    cat("surv_object_KM dimensions:", dim(surv_object_KM)[1], "rows,", dim(surv_object_KM)[2], "columns\n")
  }
  
  # Fit the Kaplan-Meier survival curves
  fit_KM <- survfit(surv_object_KM ~ treatment, data = data_KM)
  
  # Print fit_KM summary for debugging if verbose
  if (verbose) {
    cat("fit_KM summary:\n")
    print(summary(fit_KM))
  }
  
  # Initialize p_KM with a basic empty plot as fallback
  p_KM <- ggplot() + 
    geom_text(aes(x = 0, y = 0, label = "Fallback plot - could not create Kaplan-Meier curve")) +
    theme_minimal()
  
  # Try to create the Kaplan-Meier plot with the most basic approach
  if (verbose) cat("Attempting to create basic Kaplan-Meier plot...\n")
  
  # Create a simple plot using base R
  tryCatch({
    # Extract data from fit_KM in the safest way possible
    if (verbose) cat("Extracting survival curve data...\n")
    
    # Get summary data
    km_summary <- summary(fit_KM)
    
    # Print km_summary structure for debugging if verbose
    if (verbose) {
      cat("Structure of km_summary:\n")
      print(str(km_summary))
    }
    
    if (verbose) cat("Skipping base R plot, using enhanced ggplot version only\n")
    
    # Create a better plot with survminer package
    if (verbose) cat("Creating enhanced plot with survminer...\n")
    
    # Define a separate function to create the Kaplan-Meier plots
    create_km_plots <- function(times, events, groups, verbose = FALSE) {
      # Create a data frame for the survival analysis
      km_data <- data.frame(
        time = times,
        event = events,
        group = as.factor(groups)
      )
      
      if (verbose) {
        cat("Creating KM plots with data dimensions:", nrow(km_data), "x", ncol(km_data), "\n")
        cat("Summary of data:\n")
        print(summary(km_data))
      }
      
      # Create the survival object
      surv_obj <- survival::Surv(time = km_data$time, event = km_data$event)
      
      # Fit the survival model
      fit <- survival::survfit(surv_obj ~ group, data = km_data)
      
      # Try to create the plot with survminer
      result <- tryCatch({
        if (verbose) cat("Attempting ggsurvplot with full options...\n")
        
        survminer::ggsurvplot(
          fit = fit,
          data = km_data,
          risk.table = FALSE,
          pval = TRUE,
          conf.int = TRUE,
          palette = c("blue", "red"),
          legend.labs = levels(km_data$group),
          title = "Kaplan-Meier Survival Curves",
          xlab = "Time",
          ylab = "Survival Probability",
          ggtheme = theme_bw()
        )
      }, error = function(e) {
        if (verbose) cat("Full ggsurvplot failed:", e$message, "\n")
        
        # Try with minimal options
        tryCatch({
          if (verbose) cat("Attempting ggsurvplot with minimal options...\n")
          
          survminer::ggsurvplot(
            fit = fit,
            data = km_data,
            risk.table = FALSE
          )
        }, error = function(e2) {
          if (verbose) cat("Minimal ggsurvplot failed:", e2$message, "\n")
          
          # Create a manual plot as last resort
          if (verbose) cat("Creating manual plot...\n")
          
          # Extract data from the fit
          surv_data <- data.frame(
            time = fit$time,
            surv = fit$surv,
            strata = rep(names(fit$strata), fit$strata)
          )
          
          # Create a basic plot
          p <- ggplot(surv_data, aes(x = time, y = surv, color = strata)) +
            geom_step() +
            labs(title = "Kaplan-Meier Survival Curves",
                 x = "Time",
                 y = "Survival Probability") +
            theme_bw() +
            theme(
              plot.title = element_text(size = 25, face = "bold"),
              axis.title.x = element_text(size = 20, face = "bold"),
              axis.title.y = element_text(size = 20, face = "bold"),
              axis.text = element_text(size = 18, face = "bold"),
              legend.title = element_text(size = 18, face = "bold"),
              legend.text = element_text(size = 18, face = "bold")
            )
          
          # Return just the plot
          p
        })
      })
      
      return(result)
    }
    
    # Call the function to create the plot
    surv_plot <- create_km_plots(times, events, treatment, verbose)
    
    # Update p_KM with the survminer plot
    p_KM <- surv_plot
    
    if (verbose) cat("Successfully created enhanced Kaplan-Meier plot with survminer\n")
    
  }, error = function(e) {
    if (verbose) cat("Error creating the plot:", e$message, "\n")
    
    # Try to create a simple ggplot version as fallback
    tryCatch({
      # Use a different approach to create a data frame for ggplot
      # Extract data directly from fit_KM
      times <- fit_KM$time
      surv <- fit_KM$surv
      
      # Create a data frame with one row per time point per strata
      strata_names <- names(fit_KM$strata)
      strata_lengths <- fit_KM$strata
      
      # Create vectors for the data frame
      time_vec <- times
      surv_vec <- surv
      strata_vec <- rep(strata_names, strata_lengths)
      
      # Create the data frame
      surv_df <- data.frame(
        time = time_vec,
        surv = surv_vec,
        strata = strata_vec
      )
      
      # Print the structure of the data frame for debugging if verbose
      if (verbose) {
        cat("Structure of surv_df:\n")
        print(str(surv_df))
      }
      
      # Create a simple ggplot
      p <- ggplot(surv_df, aes(x = time, y = surv, color = strata)) +
        geom_step() +
        labs(title = "Kaplan-Meier Survival Curves",
             x = "Time",
             y = "Survival Probability") +
        theme_bw()
      
      # Update p_KM
      p_KM <- p
      
      if (verbose) cat("Successfully created ggplot version of Kaplan-Meier plot\n")
    }, error = function(e) {
      if (verbose) cat("Could not create ggplot version, using base R version only:", e$message, "\n")
    })
  })
  
  # Customize the plot to make fonts bigger and bold
  km_theme <- theme(
    plot.title = element_text(size = 25, face = "bold"),
    axis.title.x = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18, face = "bold"),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 18, face = "bold"),
    strip.text = element_text(size = 14, face = "bold")
  )
  # ggsurvplot returns a list, not a plain ggplot; apply theme to the $plot element
  if (inherits(p_KM, "ggsurvplot")) {
    p_KM$plot <- p_KM$plot + km_theme
  } else {
    p_KM <- p_KM + km_theme
  }

  # Try to save the ggplot version, but don't fail if it doesn't work
  tryCatch({
    # Extract the correct ggplot object for ggsave
    plot_to_save <- if (inherits(p_KM, "ggsurvplot")) p_KM$plot else p_KM
    ggsave(filename = file.path(output_dir, "Kaplan_Meier_Survival_Curves.png"),
           plot = plot_to_save, dpi = 300, width = 10, height = 8)

    if (verbose) cat("Successfully saved ggplot version of Kaplan-Meier plot\n")
  }, error = function(e) {
    if (verbose) {
      cat("Error saving ggplot version:", e$message, "\n")
      cat("Could not create Kaplan-Meier plot\n")
    }
  })
  
  # Make sure to close any open graphics devices
  while (dev.cur() > 1) {
    dev.off()
  }
  
  return(p_KM)
}
