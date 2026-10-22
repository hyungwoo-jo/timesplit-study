library(survival)
library(dplyr)
library(ggplot2)
library(tidyr)

cat("=== REALISTIC HOSPITAL COHORT SIMULATION ===\n")

set.seed(123)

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
# n_sim <- 5               # Uncomment for testing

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

# Results storage
all_results <- data.frame()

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

# =============================================================================
# STEP 2: RUN COMPREHENSIVE SIMULATION
# =============================================================================

cat("\n\n=== RUNNING COMPREHENSIVE SIMULATION ===\n")

simulation_counter <- 0
total_simulations <- length(event_scenarios) * length(sample_sizes) * 
                    length(cut_intervals) * length(model_types) * n_sim

for(scenario_name in names(event_scenarios)) {
  scenario <- event_scenarios[[scenario_name]]
  population_truth <- population_truths[[scenario_name]]
  
  cat(sprintf("\n=== SCENARIO: %s ===\n", scenario$name))
  
  for(sample_size in sample_sizes) {
    cat(sprintf("\n--- Sample size: %d ---\n", sample_size))
    
    for(cut_interval in cut_intervals) {
      for(model_type in model_types) {
        cat(sprintf("Processing %s, cut=%s, model=%s\n", 
                   scenario$name, cut_interval, model_type))
        
        successful_sims <- 0
        
        for(sim in 1:n_sim) {
          simulation_counter <- simulation_counter + 1
          if(simulation_counter %% 50 == 0) {
            cat(sprintf("Progress: %d/%d (%.1f%%)\n", 
                       simulation_counter, total_simulations, 
                       100*simulation_counter/total_simulations))
          }
          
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
          
          # Check minimum events (allow very low events for realism)
          n_event1 <- sum(sample_data$event == "event1")
          if(n_event1 < 3) next  # Absolute minimum for model fitting
          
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
            
            # Store results for each variable
            for(var in c("age", "sex", "treatment")) {
              all_results <- rbind(all_results, data.frame(
                scenario = scenario_name,
                sample_size = sample_size,
                cut_interval = cut_interval,
                model_type = model_type,
                sim = sim,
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
            
            successful_sims <- successful_sims + 1
            
          }, error = function(e) {
            # Skip failed simulations silently
          })
          
          # Early stopping if enough successful simulations
          if(successful_sims >= max(10, n_sim * 0.5)) break
        }
        
        cat(sprintf("  Successful simulations: %d\n", successful_sims))
      }
    }
  }
}

# =============================================================================
# STEP 3: CALCULATE PERFORMANCE METRICS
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
  filter(n_sims >= 3)  # Only include conditions with minimum simulations (lowered for testing)

# =============================================================================
# STEP 4: COMPREHENSIVE VISUALIZATION
# =============================================================================

cat("\n=== CREATING COMPREHENSIVE VISUALIZATIONS ===\n")

# Create output directory
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("realistic_cohort_results_", timestamp)
dir.create(results_dir, showWarnings = FALSE)

# Check if we have results to plot
if(nrow(performance_results) == 0) {
  cat("No performance results to plot. Check simulation parameters.\n")
} else {
  cat("Creating plots with", nrow(performance_results), "performance records.\n")

# 1. RMSE comparison across all conditions
rmse_plot <- ggplot(performance_results, 
                   aes(x = cut_interval, y = rmse, color = model_type)) +
  geom_line(aes(group = interaction(model_type, sample_size, variable)), linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(scenario ~ paste("n =", sample_size, "|", variable), scales = "free_y") +
  labs(title = "RMSE by Cut Interval: Realistic Hospital Cohorts",
       subtitle = "Comparison across event scenarios, sample sizes, and model types",
       x = "Cut Interval", 
       y = "Root Mean Square Error",
       color = "Model Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 8))

ggsave(file.path(results_dir, "comprehensive_rmse_comparison.png"), rmse_plot, 
       width = 16, height = 12, dpi = 300)

# 2. Coverage comparison
coverage_plot <- ggplot(performance_results, 
                       aes(x = cut_interval, y = coverage, color = model_type)) +
  geom_line(aes(group = interaction(model_type, sample_size, variable)), linewidth = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0.95, linetype = "dashed", alpha = 0.5) +
  facet_grid(scenario ~ paste("n =", sample_size, "|", variable), scales = "free_y") +
  labs(title = "Coverage Probability: Realistic Hospital Cohorts",
       subtitle = "Target coverage = 95% (dashed line)",
       x = "Cut Interval", 
       y = "Coverage Probability",
       color = "Model Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 8))

ggsave(file.path(results_dir, "comprehensive_coverage_comparison.png"), coverage_plot, 
       width = 16, height = 12, dpi = 300)

# 3. SE Ratio comparison
se_ratio_plot <- ggplot(performance_results, 
                       aes(x = cut_interval, y = se_ratio, color = model_type)) +
  geom_line(aes(group = interaction(model_type, sample_size, variable)), linewidth = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 1.0, linetype = "dashed", alpha = 0.5) +
  facet_grid(scenario ~ paste("n =", sample_size, "|", variable), scales = "free_y") +
  labs(title = "SE Ratio (Mean SE / Empirical SE): Realistic Hospital Cohorts",
       subtitle = "Perfect calibration = 1.0 (dashed line)",
       x = "Cut Interval", 
       y = "SE Ratio",
       color = "Model Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 8))

ggsave(file.path(results_dir, "comprehensive_se_ratio_comparison.png"), se_ratio_plot, 
       width = 16, height = 12, dpi = 300)

} # End of plotting if statement

# =============================================================================
# STEP 5: SUMMARY TABLES AND RECOMMENDATIONS
# =============================================================================

cat("\n=== CREATING SUMMARY TABLES ===\n")

# Best performing combinations by RMSE
best_rmse <- performance_results %>%
  group_by(scenario, sample_size, variable) %>%
  arrange(rmse) %>%
  slice_head(n = 2) %>%
  ungroup()

# Coverage accuracy (closest to 0.95)
coverage_accuracy <- performance_results %>%
  mutate(coverage_error = abs(coverage - 0.95)) %>%
  group_by(scenario, sample_size, variable) %>%
  arrange(coverage_error) %>%
  slice_head(n = 2) %>%
  ungroup()

# Save results
write.csv(performance_results, file.path(results_dir, "comprehensive_performance_results.csv"), row.names = FALSE)
write.csv(all_results, file.path(results_dir, "comprehensive_simulation_data.csv"), row.names = FALSE)
write.csv(best_rmse, file.path(results_dir, "best_rmse_combinations.csv"), row.names = FALSE)
write.csv(coverage_accuracy, file.path(results_dir, "best_coverage_combinations.csv"), row.names = FALSE)

# Print summary
cat("\n=== SIMULATION SUMMARY ===\n")
cat("Total simulation runs:", nrow(all_results), "\n")
cat("Unique conditions tested:", nrow(performance_results), "\n")
cat("Results saved to:", results_dir, "\n")

# Key findings summary
cat("\n=== KEY FINDINGS PREVIEW ===\n")

# Average RMSE by model type and cut
rmse_summary <- performance_results %>%
  group_by(model_type, cut_interval) %>%
  summarise(avg_rmse = mean(rmse), .groups = "drop") %>%
  arrange(avg_rmse)

cat("Average RMSE rankings:\n")
print(rmse_summary)

# Coverage performance
coverage_summary <- performance_results %>%
  group_by(model_type, cut_interval) %>%
  summarise(avg_coverage = mean(coverage),
            coverage_accuracy = mean(abs(coverage - 0.95)),
            .groups = "drop") %>%
  arrange(coverage_accuracy)

cat("\nCoverage accuracy rankings (closer to 0.95 is better):\n")
print(coverage_summary)

cat("\n=== REALISTIC HOSPITAL COHORT SIMULATION COMPLETE ===\n")