library(survival)
library(dplyr)
library(ggplot2)
library(tidyr)
library(parallel)
library(foreach)
library(doParallel)

cat("=== REALISTIC HOSPITAL COHORT SIMULATION (PARALLEL VERSION) ===\n")

set.seed(123)

# =============================================================================
# PARALLEL SETUP
# =============================================================================

# Detect cores and use half
n_cores <- detectCores()
use_cores <- max(1, floor(n_cores / 2))
cat("System cores:", n_cores, "- Using:", use_cores, "cores\n")

# Register parallel backend
cl <- makeCluster(use_cores)
registerDoParallel(cl)

# Export libraries to workers
clusterEvalQ(cl, {
  library(survival)
  library(dplyr)
})

# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

# PRODUCTION PARAMETERS (change these for full run)
N_pop_truth <- 50000      # Population for truth calculation
sample_sizes <- c(50, 100, 200)  # Hospital cohort sizes
n_sim <- 100              # Number of simulations

# # TEST PARAMETERS (small numbers for testing)
# N_pop_truth <- 1000      # Uncomment for testing
# sample_sizes <- c(50)    # Uncomment for testing  
# n_sim <- 10              # Uncomment for testing

# Different event rate scenarios
event_scenarios <- list(
  low_event = list(name = "Low Event Rate", event1_prob = 0.15, event2_prob = 0.10, censor_prob = 0.75),
  moderate_event = list(name = "Moderate Event Rate", event1_prob = 0.30, event2_prob = 0.20, censor_prob = 0.50),
  high_event = list(name = "High Event Rate", event1_prob = 0.45, event2_prob = 0.25, censor_prob = 0.30)
)

# Cut intervals to test  
cut_intervals <- c("default", "10", "5", "2")

# Model types
model_types <- c("standard", "cluster")

# =============================================================================
# STEP 1: CALCULATE POPULATION TRUTH FOR EACH SCENARIO
# =============================================================================

cat("\n=== CALCULATING POPULATION TRUTHS ===\n")

population_truths <- list()

for(scenario_name in names(event_scenarios)) {
  scenario <- event_scenarios[[scenario_name]]
  cat("\n--- Scenario:", scenario$name, "---\n")
  
  # Generate large population
  age_pop <- rnorm(N_pop_truth, mean = 65, sd = 12)
  sex_pop <- rbinom(N_pop_truth, 1, 0.5)
  treatment_pop <- rbinom(N_pop_truth, 1, 0.4)
  
  # Adjusted hazard rates for different event scenarios
  base_hazard1 <- ifelse(scenario_name == "low_event", 0.008,
                        ifelse(scenario_name == "moderate_event", 0.020, 0.035))
  base_hazard2 <- ifelse(scenario_name == "low_event", 0.005, 
                        ifelse(scenario_name == "moderate_event", 0.015, 0.025))
  
  lambda1_pop <- base_hazard1 * exp(0.02 * age_pop + 0.5 * sex_pop - 0.8 * treatment_pop)
  lambda2_pop <- base_hazard2 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.2 * treatment_pop)
  
  time1_pop <- rexp(N_pop_truth, rate = lambda1_pop)
  time2_pop <- rexp(N_pop_truth, rate = lambda2_pop)
  censor_time_pop <- runif(N_pop_truth, min = 20, max = 100)
  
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
  
  # Calculate population truth
  tryCatch({
    fg_population <- finegray(Surv(time, event) ~ ., 
                             data = population_data, 
                             etype = "event1")
    
    cox_population <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                           data = fg_population, 
                           weights = fg_population$fgwt)
    
    population_truths[[scenario_name]] <- cox_population$coefficients
    
    event_dist <- table(population_data$event)
    cat("Event distribution:", paste(names(event_dist), "=", event_dist, collapse = ", "), "\n")
    cat("Population truth:\n")
    print(round(population_truths[[scenario_name]], 6))
    
  }, error = function(e) {
    cat("Error calculating population truth:", e$message, "\n")
    population_truths[[scenario_name]] <- c(age = 0.02, sex = 0.5, treatment = -0.8)
  })
}

# Export population truths to workers
clusterExport(cl, c("population_truths", "event_scenarios"))

# =============================================================================
# STEP 2: PARALLEL SIMULATION FUNCTION
# =============================================================================

# Single simulation function
run_single_simulation <- function(scenario_name, sample_size, cut_interval, model_type, sim_id, population_truth) {
  
  scenario <- event_scenarios[[scenario_name]]
  
  # Generate sample data
  age_sample <- rnorm(sample_size, mean = 65, sd = 12)
  sex_sample <- rbinom(sample_size, 1, 0.5)
  treatment_sample <- rbinom(sample_size, 1, 0.4)
  
  base_hazard1 <- ifelse(scenario_name == "low_event", 0.008,
                        ifelse(scenario_name == "moderate_event", 0.020, 0.035))
  base_hazard2 <- ifelse(scenario_name == "low_event", 0.005,
                        ifelse(scenario_name == "moderate_event", 0.015, 0.025))
  
  lambda1_sample <- base_hazard1 * exp(0.02 * age_sample + 0.5 * sex_sample - 0.8 * treatment_sample)
  lambda2_sample <- base_hazard2 * exp(0.01 * age_sample - 0.3 * sex_sample + 0.2 * treatment_sample)
  
  time1_sample <- rexp(sample_size, rate = lambda1_sample)
  time2_sample <- rexp(sample_size, rate = lambda2_sample)
  censor_time_sample <- runif(sample_size, min = 20, max = 100)
  
  observed_time_sample <- pmin(time1_sample, time2_sample, censor_time_sample)
  event_type_sample <- ifelse(observed_time_sample == time1_sample, 1,
                             ifelse(observed_time_sample == time2_sample, 2, 0))
  
  sample_data <- data.frame(
    id = 1:sample_size,
    time = observed_time_sample,
    event = factor(event_type_sample, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
    age = age_sample,
    sex = sex_sample,
    treatment = treatment_sample
  )
  
  # Check minimum events
  n_event1 <- sum(sample_data$event == "event1")
  if(n_event1 < 3) return(NULL)
  
  tryCatch({
    # Apply Fine-Gray transformation
    if (cut_interval == "default") {
      fg_data <- finegray(Surv(time, event) ~ ., 
                         data = sample_data, 
                         etype = "event1")
    } else {
      # Create base finegray data
      fg_temp <- finegray(Surv(time, event) ~ ., 
                         data = sample_data, 
                         etype = "event1")
      
      # Apply fine splitting
      max_time <- max(sample_data$time)
      cut_by <- as.numeric(cut_interval)
      cuts <- seq(0, max_time, by = cut_by)
      cuts <- cuts[cuts < max(fg_temp$fgstop)]
      
      if (length(cuts) > 1) {
        fg_data <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                            data = fg_temp,
                            cut = cuts,
                            episode = "interval")
        fg_data <- fg_data[order(fg_data$id, fg_data$fgstart), ]
      } else {
        fg_data <- fg_temp
      }
    }
    
    # Fit Cox model based on model type
    if(model_type == "standard") {
      cox_fit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                      data = fg_data, 
                      weights = fg_data$fgwt)
    } else {  # cluster
      cox_fit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                      data = fg_data, 
                      weights = fg_data$fgwt)
    }
    
    # Extract results
    coef_est <- cox_fit$coefficients
    se_est <- sqrt(diag(cox_fit$var))
    names(se_est) <- names(coef_est)
    
    # Calculate confidence intervals
    ci_lower <- coef_est - 1.96 * se_est
    ci_upper <- coef_est + 1.96 * se_est
    
    # Return results for each variable
    results <- data.frame()
    for(var in c("age", "sex", "treatment")) {
      results <- rbind(results, data.frame(
        scenario = scenario_name,
        sample_size = sample_size,
        cut_interval = cut_interval,
        model_type = model_type,
        sim = sim_id,
        variable = var,
        n_event1 = n_event1,
        coef_est = coef_est[var],
        se_est = se_est[var],
        ci_lower = ci_lower[var],
        ci_upper = ci_upper[var],
        true_coef = population_truth[var],
        stringsAsFactors = FALSE
      ))
    }
    
    return(results)
    
  }, error = function(e) {
    return(NULL)
  })
}

# Export function to workers
clusterExport(cl, c("run_single_simulation"))

# =============================================================================
# STEP 3: RUN PARALLEL SIMULATION
# =============================================================================

cat("\n\n=== RUNNING PARALLEL SIMULATION ===\n")

# Create all parameter combinations
param_grid <- expand.grid(
  scenario_name = names(event_scenarios),
  sample_size = sample_sizes,
  cut_interval = cut_intervals,
  model_type = model_types,
  stringsAsFactors = FALSE
)

# Total simulations
total_combinations <- nrow(param_grid)
cat("Total parameter combinations:", total_combinations, "\n")
cat("Simulations per combination:", n_sim, "\n")
cat("Total simulation runs:", total_combinations * n_sim, "\n")

# Progress tracking
start_time <- Sys.time()

# Run simulations for each parameter combination
all_results <- data.frame()

for(i in 1:nrow(param_grid)) {
  params <- param_grid[i, ]
  population_truth <- population_truths[[params$scenario_name]]
  
  cat(sprintf("\nProcessing combination %d/%d: %s, n=%d, cut=%s, model=%s\n", 
              i, nrow(param_grid), params$scenario_name, params$sample_size, 
              params$cut_interval, params$model_type))
  
  # Run simulations in parallel
  sim_results <- foreach(sim_id = 1:n_sim, .combine = rbind, .packages = c('survival', 'dplyr')) %dopar% {
    run_single_simulation(params$scenario_name, params$sample_size, 
                         params$cut_interval, params$model_type, 
                         sim_id, population_truth)
  }
  
  if(!is.null(sim_results)) {
    all_results <- rbind(all_results, sim_results)
    cat(sprintf("  Successful simulations: %d\n", nrow(sim_results)/3))  # Divide by 3 for 3 variables
  }
  
  # Progress update
  elapsed <- as.numeric(Sys.time() - start_time, units = "mins")
  estimated_total <- elapsed * nrow(param_grid) / i
  remaining <- estimated_total - elapsed
  cat(sprintf("  Elapsed: %.1f min, Estimated remaining: %.1f min\n", elapsed, remaining))
}

# Stop cluster
stopCluster(cl)

cat("\nParallel simulation complete!\n")
cat("Total elapsed time:", round(as.numeric(Sys.time() - start_time, units = "mins"), 1), "minutes\n")

# =============================================================================
# STEP 4: CALCULATE PERFORMANCE METRICS
# =============================================================================

cat("\n=== CALCULATING PERFORMANCE METRICS ===\n")

performance_results <- all_results %>%
  group_by(scenario, sample_size, cut_interval, model_type, variable) %>%
  summarise(
    n_sims = n(),
    true_coef = first(true_coef),
    mean_coef = mean(coef_est),
    bias = mean(coef_est) - first(true_coef),
    rmse = sqrt(mean((coef_est - first(true_coef))^2)),
    coverage = mean(ci_lower <= first(true_coef) & ci_upper >= first(true_coef)),
    mean_se = mean(se_est),
    empirical_se = sd(coef_est),
    se_ratio = mean(se_est) / sd(coef_est),
    median_n_event1 = median(n_event1),
    .groups = "drop"
  ) %>%
  filter(n_sims >= 10)  # Only include conditions with sufficient simulations

# =============================================================================
# STEP 5: SAVE RESULTS
# =============================================================================

# Create output directory
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("parallel_cohort_results_", timestamp)
dir.create(results_dir, showWarnings = FALSE)

cat("\n=== SAVING RESULTS ===\n")

# Save comprehensive results
write.csv(performance_results, file.path(results_dir, "comprehensive_performance_results.csv"), row.names = FALSE)
write.csv(all_results, file.path(results_dir, "comprehensive_simulation_data.csv"), row.names = FALSE)

# Key findings summary
cat("\n=== PARALLEL SIMULATION SUMMARY ===\n")
cat("Total simulation runs:", nrow(all_results), "\n")
cat("Unique conditions tested:", nrow(performance_results), "\n")
cat("Results saved to:", results_dir, "\n")
cat("Cores used:", use_cores, "/", n_cores, "\n")

# Quick performance preview
if(nrow(performance_results) > 0) {
  rmse_summary <- performance_results %>%
    group_by(model_type, cut_interval) %>%
    summarise(avg_rmse = mean(rmse), .groups = "drop") %>%
    arrange(avg_rmse)
  
  cat("\nTop 5 RMSE performers:\n")
  print(head(rmse_summary, 5))
  
  coverage_summary <- performance_results %>%
    group_by(model_type, cut_interval) %>%
    summarise(avg_coverage = mean(coverage),
              coverage_accuracy = mean(abs(coverage - 0.95)),
              .groups = "drop") %>%
    arrange(coverage_accuracy)
  
  cat("\nTop 5 coverage accuracy performers:\n")
  print(head(coverage_summary, 5))
}

cat("\n=== PARALLEL REALISTIC HOSPITAL COHORT SIMULATION COMPLETE ===\n")