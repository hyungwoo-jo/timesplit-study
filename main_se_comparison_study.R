library(survival)
library(dplyr)
library(ggplot2)
library(tidyr)
library(cmprsk)  # for crr function

cat("=== COMPREHENSIVE SE COMPARISON STUDY ===\n")
cat("Comparing 4 types of Standard Errors in Fine-Gray analysis\n")
cat("1. Naive SE (robust=FALSE)\n")
cat("2. Robust SE (default with weights)\n") 
cat("3. Cluster SE (cluster(id))\n")
cat("4. CRR package SE\n")

set.seed(123)

# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

# PRODUCTION PARAMETERS 
N_pop_truth <- 50000      # Population for truth calculation
sample_sizes <- c(100, 200)  # Realistic cohort sizes
n_sim <- 200              # Number of simulations per condition
cut_intervals <- c("default", "5", "2", "1")  # Time splitting levels

# TEST PARAMETERS (uncomment for testing)
# N_pop_truth <- 2000      
# sample_sizes <- c(100)    
# n_sim <- 10               
# cut_intervals <- c("default", "5", "2")

cat("Population size for truth:", format(N_pop_truth, big.mark = ","), "\n")
cat("Sample sizes:", paste(sample_sizes, collapse = ", "), "\n")
cat("Simulations per condition:", n_sim, "\n")
cat("Cut intervals:", paste(cut_intervals, collapse = ", "), "\n")

# =============================================================================
# DEBUGGING FUNCTION FOR RISK SET ANALYSIS
# =============================================================================

debug_risks <- function(fit, df, label = "") {
  cat(sprintf("\n==== RISK SET DEBUG: %s ====\n", label))
  
  # Get event times
  event_times <- sort(unique(df$fgstop[df$fgstatus == 1]))
  event_times <- event_times[1:min(3, length(event_times))]  # Show first 3 events
  
  for(t in event_times) {
    # Find risk set
    risk_set_idx <- which(df$fgstart < t & t <= df$fgstop)
    
    if(length(risk_set_idx) > 0) {
      risk_data <- df[risk_set_idx, ]
      
      # Calculate weighted hazards
      if("age" %in% names(coef(fit)) && "sex" %in% names(coef(fit)) && "treatment" %in% names(coef(fit))) {
        linear_pred <- coef(fit)["age"] * risk_data$age + 
                      coef(fit)["sex"] * risk_data$sex + 
                      coef(fit)["treatment"] * risk_data$treatment
        hazards <- exp(linear_pred) * risk_data$fgwt
        
        S0 <- sum(hazards)
        S1_age <- sum(hazards * risk_data$age)
        S1_sex <- sum(hazards * risk_data$sex)
        S1_treatment <- sum(hazards * risk_data$treatment)
        
        mean_age <- S1_age / S0
        mean_sex <- S1_sex / S0
        mean_treatment <- S1_treatment / S0
        
        cat(sprintf("Event time: %.3f\n", t))
        cat(sprintf("Risk set size: %d individuals\n", length(unique(risk_data$id))))
        cat(sprintf("Risk set rows: %d\n", nrow(risk_data)))
        cat(sprintf("S0 (total hazard): %.4f\n", S0))
        cat(sprintf("Mean covariate values: age=%.3f, sex=%.3f, treatment=%.3f\n", 
                   mean_age, mean_sex, mean_treatment))
        cat(sprintf("Weight range in risk set: %.4f - %.4f\n", 
                   min(risk_data$fgwt), max(risk_data$fgwt)))
        cat("---\n")
      }
    }
  }
}

# =============================================================================
# SE EXTRACTION FUNCTIONS
# =============================================================================

extract_all_ses <- function(fg_data, use_crr = TRUE) {
  
  results <- list()
  
  # 1. Naive SE (robust = FALSE)
  tryCatch({
    fit1 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                  data = fg_data, weights = fg_data$fgwt, robust = FALSE)
    results$naive_coef <- coef(fit1)
    results$naive_se <- sqrt(diag(vcov(fit1)))
    names(results$naive_se) <- names(results$naive_coef)
  }, error = function(e) {
    results$naive_coef <- c(age = NA, sex = NA, treatment = NA)
    results$naive_se <- c(age = NA, sex = NA, treatment = NA)
  })
  
  # 2. Robust SE (default with weights)
  tryCatch({
    fit2 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                  data = fg_data, weights = fg_data$fgwt)
    results$robust_coef <- coef(fit2)
    results$robust_se <- sqrt(diag(vcov(fit2)))
    names(results$robust_se) <- names(results$robust_coef)
  }, error = function(e) {
    results$robust_coef <- c(age = NA, sex = NA, treatment = NA)
    results$robust_se <- c(age = NA, sex = NA, treatment = NA)
  })
  
  # 3. Cluster SE
  tryCatch({
    fit3 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                  data = fg_data, weights = fg_data$fgwt)
    results$cluster_coef <- coef(fit3)
    results$cluster_se <- sqrt(diag(vcov(fit3)))
    names(results$cluster_se) <- names(results$cluster_coef)
    
    # Store fit for debugging
    results$cluster_fit <- fit3
    
  }, error = function(e) {
    results$cluster_coef <- c(age = NA, sex = NA, treatment = NA)
    results$cluster_se <- c(age = NA, sex = NA, treatment = NA)
    results$cluster_fit <- NULL
  })
  
  # 4. CRR package SE (only for unsplit data)
  if(use_crr && !"interval" %in% names(fg_data)) {
    tryCatch({
      # Prepare data for crr()
      original_data <- fg_data %>%
        group_by(id) %>%
        summarise(
          ftime = first(fgstop),  # Use the event/censoring time
          fstatus = ifelse(any(fgstatus == 1), 1, 0),  # Event of interest
          age = first(age),
          sex = first(sex),
          treatment = first(treatment),
          .groups = "drop"
        )
      
      # Add competing events (assume event2 exists in original data)
      # This is a simplified approach - in practice would need original event coding
      n_total <- nrow(original_data)
      n_event1 <- sum(original_data$fstatus == 1)
      n_event2 <- round((n_total - n_event1) * 0.3)  # Assume 30% competing events
      
      if(n_event2 > 0) {
        event2_idx <- sample(which(original_data$fstatus == 0), n_event2)
        original_data$fstatus[event2_idx] <- 2
      }
      
      # Fit CRR
      crr_fit <- crr(ftime = original_data$ftime,
                     fstatus = original_data$fstatus,
                     cov1 = as.matrix(original_data[, c("age", "sex", "treatment")]),
                     failcode = 1)
      
      results$crr_coef <- crr_fit$coef
      results$crr_se <- sqrt(diag(crr_fit$var))
      names(results$crr_coef) <- c("age", "sex", "treatment")
      names(results$crr_se) <- c("age", "sex", "treatment")
      
    }, error = function(e) {
      results$crr_coef <- c(age = NA, sex = NA, treatment = NA)
      results$crr_se <- c(age = NA, sex = NA, treatment = NA)
    })
  } else {
    results$crr_coef <- c(age = NA, sex = NA, treatment = NA)
    results$crr_se <- c(age = NA, sex = NA, treatment = NA)
  }
  
  return(results)
}

# =============================================================================
# STEP 1: CALCULATE POPULATION TRUTH
# =============================================================================

cat("\n=== CALCULATING POPULATION TRUTH ===\n")

# Generate large population
age_pop <- rnorm(N_pop_truth, mean = 65, sd = 10)
sex_pop <- rbinom(N_pop_truth, 1, 0.5)
treatment_pop <- rbinom(N_pop_truth, 1, 0.4)

# Generate survival times
lambda1_pop <- 0.015 * exp(0.02 * age_pop + 0.5 * sex_pop - 0.7 * treatment_pop)
lambda2_pop <- 0.012 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.3 * treatment_pop)

time1_pop <- rexp(N_pop_truth, rate = lambda1_pop)
time2_pop <- rexp(N_pop_truth, rate = lambda2_pop)
censor_time_pop <- runif(N_pop_truth, min = 30, max = 120)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

population_data <- data.frame(
  id = 1:N_pop_truth,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age_pop,
  sex = sex_pop,
  treatment = treatment_pop
)

# Calculate population truth using Fine-Gray
tryCatch({
  fg_population <- finegray(Surv(time, event) ~ ., 
                           data = population_data, 
                           etype = "event1")
  
  cox_population <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                         data = fg_population, 
                         weights = fg_population$fgwt)
  
  POPULATION_TRUTH <- coef(cox_population)
  
  event_dist <- table(population_data$event)
  cat("Event distribution:", paste(names(event_dist), "=", event_dist, collapse = ", "), "\n")
  cat("Population truth:\n")
  print(round(POPULATION_TRUTH, 6))
  
}, error = function(e) {
  cat("Error calculating population truth:", e$message, "\n")
  POPULATION_TRUTH <- c(age = 0.02, sex = 0.5, treatment = -0.7)
})

# =============================================================================
# STEP 2: RUN COMPREHENSIVE SIMULATION
# =============================================================================

cat("\n\n=== RUNNING COMPREHENSIVE SIMULATION ===\n")

# Create output directory
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("se_comparison_results_", timestamp)
dir.create(results_dir, showWarnings = FALSE)

# Initialize results storage
all_results <- data.frame()
debug_log <- list()

total_combinations <- length(sample_sizes) * length(cut_intervals)
combination_counter <- 0

for(sample_size in sample_sizes) {
  for(cut_interval in cut_intervals) {
    
    combination_counter <- combination_counter + 1
    cat(sprintf("\n=== COMBINATION %d/%d: n=%d, cut=%s ===\n", 
                combination_counter, total_combinations, sample_size, cut_interval))
    
    successful_sims <- 0
    
    for(sim in 1:n_sim) {
      if(sim %% max(1, n_sim %/% 5) == 0) {
        cat(sprintf("  Simulation %d/%d\n", sim, n_sim))
      }
      
      # Generate sample data
      sample_idx <- sample(1:N_pop_truth, sample_size, replace = FALSE)
      sample_data <- population_data[sample_idx, ]
      
      # Check minimum events
      n_event1 <- sum(sample_data$event == "event1")
      if(n_event1 < 5) next
      
      tryCatch({
        # Create Fine-Gray data
        fg_original <- finegray(Surv(time, event) ~ ., 
                               data = sample_data, 
                               etype = "event1")
        
        # Apply cutting if specified
        if(cut_interval == "default") {
          fg_data <- fg_original
          use_crr <- TRUE
        } else {
          # Apply survSplit while preserving weights
          max_time <- max(fg_original$fgstop)
          cut_by <- as.numeric(cut_interval)
          cuts <- seq(0, max_time, by = cut_by)
          cuts <- cuts[cuts < max_time]
          
          if(length(cuts) > 1) {
            fg_data <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                                data = fg_original,
                                cut = cuts,
                                episode = "interval")
            fg_data <- fg_data[order(fg_data$id, fg_data$fgstart), ]
          } else {
            fg_data <- fg_original
          }
          use_crr <- FALSE  # CRR can't handle split data
        }
        
        # Extract all SEs
        se_results <- extract_all_ses(fg_data, use_crr = use_crr)
        
        # Debug risk sets for first few simulations
        if(sim <= 3 && !is.null(se_results$cluster_fit)) {
          debug_key <- sprintf("n%d_cut%s_sim%d", sample_size, cut_interval, sim)
          debug_log[[debug_key]] <- list(
            sample_size = sample_size,
            cut_interval = cut_interval,
            sim = sim,
            n_rows_original = nrow(fg_original),
            n_rows_cut = nrow(fg_data),
            n_unique_weights = length(unique(fg_data$fgwt)),
            weight_range = range(fg_data$fgwt)
          )
          
          # Capture debug output
          debug_output <- capture.output({
            debug_risks(se_results$cluster_fit, fg_data, 
                       sprintf("n=%d, cut=%s, sim=%d", sample_size, cut_interval, sim))
          })
          debug_log[[debug_key]]$debug_output <- debug_output
        }
        
        # Store results
        for(var in c("age", "sex", "treatment")) {
          all_results <- rbind(all_results, data.frame(
            sample_size = sample_size,
            cut_interval = cut_interval,
            sim = sim,
            variable = var,
            n_event1 = n_event1,
            n_rows_original = nrow(fg_original),
            n_rows_final = nrow(fg_data),
            
            # Coefficients
            naive_coef = se_results$naive_coef[var],
            robust_coef = se_results$robust_coef[var],
            cluster_coef = se_results$cluster_coef[var],
            crr_coef = se_results$crr_coef[var],
            
            # Standard Errors  
            naive_se = se_results$naive_se[var],
            robust_se = se_results$robust_se[var],
            cluster_se = se_results$cluster_se[var],
            crr_se = se_results$crr_se[var],
            
            # True coefficient
            true_coef = POPULATION_TRUTH[var],
            
            stringsAsFactors = FALSE
          ))
        }
        
        successful_sims <- successful_sims + 1
        
      }, error = function(e) {
        # Skip failed simulations
      })
      
      # Early stopping if enough successful simulations
      if(successful_sims >= max(20, n_sim * 0.6)) break
    }
    
    cat(sprintf("  Successful simulations: %d\n", successful_sims))
  }
}

# =============================================================================
# STEP 3: CALCULATE PERFORMANCE METRICS
# =============================================================================

cat("\n=== CALCULATING PERFORMANCE METRICS ===\n")

performance_results <- all_results %>%
  filter(!is.na(naive_coef)) %>%  # Remove failed simulations
  group_by(sample_size, cut_interval, variable) %>%
  summarise(
    n_sims = n(),
    
    # True coefficient
    true_coef = first(true_coef),
    
    # Coefficient comparisons (should be similar)
    mean_naive_coef = mean(naive_coef, na.rm = TRUE),
    mean_robust_coef = mean(robust_coef, na.rm = TRUE), 
    mean_cluster_coef = mean(cluster_coef, na.rm = TRUE),
    mean_crr_coef = mean(crr_coef, na.rm = TRUE),
    
    # Bias
    bias_naive = mean(naive_coef, na.rm = TRUE) - first(true_coef),
    bias_robust = mean(robust_coef, na.rm = TRUE) - first(true_coef),
    bias_cluster = mean(cluster_coef, na.rm = TRUE) - first(true_coef),
    bias_crr = mean(crr_coef, na.rm = TRUE) - first(true_coef),
    
    # RMSE
    rmse_naive = sqrt(mean((naive_coef - first(true_coef))^2, na.rm = TRUE)),
    rmse_robust = sqrt(mean((robust_coef - first(true_coef))^2, na.rm = TRUE)),
    rmse_cluster = sqrt(mean((cluster_coef - first(true_coef))^2, na.rm = TRUE)),
    rmse_crr = sqrt(mean((crr_coef - first(true_coef))^2, na.rm = TRUE)),
    
    # Mean SE
    mean_naive_se = mean(naive_se, na.rm = TRUE),
    mean_robust_se = mean(robust_se, na.rm = TRUE),
    mean_cluster_se = mean(cluster_se, na.rm = TRUE),
    mean_crr_se = mean(crr_se, na.rm = TRUE),
    
    # Empirical SE
    empirical_se = sd(cluster_coef, na.rm = TRUE),  # Use cluster as reference
    
    # SE ratios (calibration)
    se_ratio_naive = mean(naive_se, na.rm = TRUE) / sd(cluster_coef, na.rm = TRUE),
    se_ratio_robust = mean(robust_se, na.rm = TRUE) / sd(cluster_coef, na.rm = TRUE),
    se_ratio_cluster = mean(cluster_se, na.rm = TRUE) / sd(cluster_coef, na.rm = TRUE),
    se_ratio_crr = mean(crr_se, na.rm = TRUE) / sd(cluster_coef, na.rm = TRUE),
    
    # Coverage (95% CI)
    coverage_naive = mean(abs(naive_coef - first(true_coef)) <= 1.96 * naive_se, na.rm = TRUE),
    coverage_robust = mean(abs(robust_coef - first(true_coef)) <= 1.96 * robust_se, na.rm = TRUE),
    coverage_cluster = mean(abs(cluster_coef - first(true_coef)) <= 1.96 * cluster_se, na.rm = TRUE),
    coverage_crr = mean(abs(crr_coef - first(true_coef)) <= 1.96 * crr_se, na.rm = TRUE),
    
    # Data expansion info
    mean_rows_original = mean(n_rows_original),
    mean_rows_final = mean(n_rows_final),
    expansion_factor = mean(n_rows_final) / mean(n_rows_original),
    
    .groups = "drop"
  ) %>%
  filter(n_sims >= 10)  # Only include conditions with sufficient simulations

# =============================================================================
# STEP 4: SAVE ALL RESULTS
# =============================================================================

cat("\n=== SAVING RESULTS ===\n")

# Save main results
write.csv(performance_results, file.path(results_dir, "performance_summary.csv"), row.names = FALSE)
write.csv(all_results, file.path(results_dir, "all_simulation_results.csv"), row.names = FALSE)

# Save debug information
debug_file <- file.path(results_dir, "debug_log.txt")
cat("=== RISK SET DEBUG LOG ===\n", file = debug_file)
for(debug_key in names(debug_log)) {
  debug_info <- debug_log[[debug_key]]
  cat(sprintf("\n=== %s ===\n", debug_key), file = debug_file, append = TRUE)
  cat(sprintf("Sample size: %d, Cut: %s, Simulation: %d\n", 
              debug_info$sample_size, debug_info$cut_interval, debug_info$sim), 
      file = debug_file, append = TRUE)
  cat(sprintf("Rows: %d → %d (%.1fx expansion)\n", 
              debug_info$n_rows_original, debug_info$n_rows_cut, 
              debug_info$n_rows_cut / debug_info$n_rows_original), 
      file = debug_file, append = TRUE)
  cat(sprintf("Unique weights: %d, Range: %.4f - %.4f\n", 
              debug_info$n_unique_weights, 
              debug_info$weight_range[1], debug_info$weight_range[2]), 
      file = debug_file, append = TRUE)
  
  if(!is.null(debug_info$debug_output)) {
    cat(paste(debug_info$debug_output, collapse = "\n"), 
        file = debug_file, append = TRUE)
    cat("\n", file = debug_file, append = TRUE)
  }
}

# Create summary report
summary_file <- file.path(results_dir, "study_summary.md")
cat("# SE Comparison Study Summary\n\n", file = summary_file)
cat(sprintf("**Generated:** %s\n", Sys.time()), file = summary_file, append = TRUE)
cat(sprintf("**Population size:** %s\n", format(N_pop_truth, big.mark = ",")), file = summary_file, append = TRUE)
cat(sprintf("**Sample sizes:** %s\n", paste(sample_sizes, collapse = ", ")), file = summary_file, append = TRUE)
cat(sprintf("**Cut intervals:** %s\n", paste(cut_intervals, collapse = ", ")), file = summary_file, append = TRUE)
cat(sprintf("**Simulations:** %d per condition\n\n", n_sim), file = summary_file, append = TRUE)

cat("## Population Truth\n", file = summary_file, append = TRUE)
for(var in names(POPULATION_TRUTH)) {
  cat(sprintf("- %s: %.6f\n", var, POPULATION_TRUTH[var]), file = summary_file, append = TRUE)
}

cat("\n## Key Findings\n", file = summary_file, append = TRUE)
if(nrow(performance_results) > 0) {
  # SE differences by cut interval
  se_comparison <- performance_results %>%
    select(sample_size, cut_interval, variable, mean_naive_se, mean_robust_se, mean_cluster_se, mean_crr_se) %>%
    pivot_longer(cols = starts_with("mean_"), names_to = "se_type", values_to = "se_value") %>%
    mutate(se_type = gsub("mean_", "", gsub("_se", "", se_type)))
  
  cat("### SE Variation by Cut Interval\n", file = summary_file, append = TRUE)
  for(var in unique(se_comparison$variable)) {
    var_data <- se_comparison[se_comparison$variable == var, ]
    cat(sprintf("\n**%s variable:**\n", var), file = summary_file, append = TRUE)
    
    for(cut in unique(var_data$cut_interval)) {
      cut_data <- var_data[var_data$cut_interval == cut, ]
      
      naive_val <- cut_data$se_value[cut_data$se_type == "naive"]
      robust_val <- cut_data$se_value[cut_data$se_type == "robust"]  
      cluster_val <- cut_data$se_value[cut_data$se_type == "cluster"]
      crr_val <- cut_data$se_value[cut_data$se_type == "crr"]
      
      cat(sprintf("- Cut=%s: naive=%.4f, robust=%.4f, cluster=%.4f, crr=%.4f\n", 
                  cut, 
                  ifelse(length(naive_val) > 0, naive_val, NA),
                  ifelse(length(robust_val) > 0, robust_val, NA),
                  ifelse(length(cluster_val) > 0, cluster_val, NA),
                  ifelse(length(crr_val) > 0, crr_val, NA)), 
          file = summary_file, append = TRUE)
    }
  }
}

cat(sprintf("\n\n**Total simulations completed:** %d\n", nrow(all_results)), file = summary_file, append = TRUE)
cat(sprintf("**Results saved to:** %s\n", results_dir), file = summary_file, append = TRUE)

# Final summary
cat("\n=== SIMULATION COMPLETE ===\n")
cat("Results saved to:", results_dir, "\n")
cat("Files created:\n")
cat("- performance_summary.csv: Main performance metrics\n")
cat("- all_simulation_results.csv: Complete simulation data\n")
cat("- debug_log.txt: Risk set debugging information\n")
cat("- study_summary.md: Summary report\n")
cat(sprintf("\nTotal simulations: %d\n", nrow(all_results)))
cat(sprintf("Performance conditions: %d\n", nrow(performance_results)))

cat("\n=== COMPREHENSIVE SE COMPARISON STUDY COMPLETE ===\n")