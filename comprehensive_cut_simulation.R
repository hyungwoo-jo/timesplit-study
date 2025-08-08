library(survival)
library(dplyr)
library(ggplot2)
library(knitr)

set.seed(123)

# =============================================================================
# SIMULATION PARAMETERS (ADJUST HERE FOR TESTING vs PRODUCTION)
# =============================================================================

# TEST PARAMETERS (small n for quick testing)
N_pop_test <- 5000       # Small population for testing
n_sim_test <- 10         # Few simulations for testing  
sample_size_test <- 200  # Small sample size for testing

# PRODUCTION PARAMETERS (large n for final results)
N_pop_prod <- 100000     # Large population for production
n_sim_prod <- 500        # Many simulations for production
sample_size_prod <- 500  # Large sample size for production

# CHOOSE MODE: "test" or "production"
MODE <- "production"  # Change to "production" when ready

# Set parameters based on mode
if (MODE == "test") {
  N_pop <- N_pop_test
  n_sim <- n_sim_test
  sample_size <- sample_size_test
  cat("=== RUNNING IN TEST MODE ===\n")
  cat("Population:", N_pop, ", Simulations:", n_sim, ", Sample size:", sample_size, "\n")
} else {
  N_pop <- N_pop_prod
  n_sim <- n_sim_prod
  sample_size <- sample_size_prod
  cat("=== RUNNING IN PRODUCTION MODE ===\n")
  cat("Population:", N_pop, ", Simulations:", n_sim, ", Sample size:", sample_size, "\n")
}

# Cut intervals to test
cut_intervals <- c("default", "10", "5", "2", "1", "0.5")

# =============================================================================
# OUTPUT FILE SETUP
# =============================================================================

timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("simulation_results_", timestamp)
dir.create(results_dir, showWarnings = FALSE)

output_file <- file.path(results_dir, "simulation_report.md")
txt_file <- file.path(results_dir, "simulation_results.txt")

# Initialize files
write("# Fine-Gray Cut Interval Simulation Study", file = output_file)
write(paste("**Generated:** ", Sys.time()), file = output_file, append = TRUE)
write(paste("**Mode:** ", MODE), file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

cat("Output directory created:", results_dir, "\n")

# =============================================================================
# STEP 1: CREATE FIXED POPULATION
# =============================================================================

cat("\n=== CREATING FIXED POPULATION ===\n")

age_pop <- rnorm(N_pop, mean = 65, sd = 12)
sex_pop <- rbinom(N_pop, 1, 0.5)
treatment_pop <- rbinom(N_pop, 1, 0.4)

lambda1_pop <- 0.015 * exp(0.02 * age_pop + 0.5 * sex_pop - 0.8 * treatment_pop)
lambda2_pop <- 0.012 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.2 * treatment_pop)

time1_pop <- rexp(N_pop, rate = lambda1_pop)
time2_pop <- rexp(N_pop, rate = lambda2_pop)
censor_time_pop <- runif(N_pop, min = 30, max = 150)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

POPULATION <- data.frame(
  id = 1:N_pop,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age_pop,
  sex = sex_pop,
  treatment = treatment_pop
)

event_table <- table(POPULATION$event)
cat("Population size:", format(N_pop, big.mark = ","), "\n")
cat("Event distribution:\n")
print(event_table)

# =============================================================================
# STEP 2: CALCULATE POPULATION TRUTH
# =============================================================================

cat("\n=== CALCULATING POPULATION TRUTH ===\n")

fg_population <- finegray(Surv(time, event) ~ ., 
                         data = POPULATION, 
                         etype = "event1")

cox_population <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_population, 
                       weights = fg_population$fgwt)

POPULATION_TRUTH <- cox_population$coefficients
cat("Population truth:\n")
print(round(POPULATION_TRUTH, 6))

# =============================================================================
# STEP 3: RUN SIMULATION BY CUT INTERVALS
# =============================================================================

cat("\n=== RUNNING SIMULATION BY CUT INTERVALS ===\n")

# Initialize results storage
all_results <- data.frame()

for (cut_interval in cut_intervals) {
  cat("\n--- Processing cut interval:", cut_interval, "---\n")
  
  method_results <- data.frame(
    cut_interval = character(),
    sim = integer(),
    age_coef = numeric(),
    sex_coef = numeric(),
    treatment_coef = numeric(),
    age_se = numeric(),
    sex_se = numeric(),
    treatment_se = numeric(),
    age_ci_lower = numeric(),
    age_ci_upper = numeric(),
    sex_ci_lower = numeric(),
    sex_ci_upper = numeric(),
    treatment_ci_lower = numeric(),
    treatment_ci_upper = numeric(),
    stringsAsFactors = FALSE
  )
  
  successful_sims <- 0
  
  for (i in 1:n_sim) {
    if (i %% max(1, n_sim %/% 5) == 0) cat("  Simulation", i, "of", n_sim, "\n")
    
    # Sample from population
    sample_idx <- sample(1:N_pop, sample_size, replace = FALSE)
    sample_data <- POPULATION[sample_idx, ]
    
    # Skip if too few events
    if (sum(sample_data$event == "event1") < 20) next
    
    tryCatch({
      # Apply method based on cut_interval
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
      
      # Fit Cox model
      cox_fit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                      data = fg_data, 
                      weights = fg_data$fgwt)
      
      # Extract results
      coef_est <- cox_fit$coefficients
      se_est <- sqrt(diag(cox_fit$var))
      names(se_est) <- names(coef_est)
      
      # Calculate confidence intervals
      ci_lower <- coef_est - 1.96 * se_est
      ci_upper <- coef_est + 1.96 * se_est
      
      # Store results
      method_results <- rbind(method_results, data.frame(
        cut_interval = cut_interval,
        sim = i,
        age_coef = coef_est["age"],
        sex_coef = coef_est["sex"],
        treatment_coef = coef_est["treatment"],
        age_se = se_est["age"],
        sex_se = se_est["sex"],
        treatment_se = se_est["treatment"],
        age_ci_lower = ci_lower["age"],
        age_ci_upper = ci_upper["age"],
        sex_ci_lower = ci_lower["sex"],
        sex_ci_upper = ci_upper["sex"],
        treatment_ci_lower = ci_lower["treatment"],
        treatment_ci_upper = ci_upper["treatment"],
        stringsAsFactors = FALSE
      ))
      
      successful_sims <- successful_sims + 1
      
    }, error = function(e) {
      # Silently skip failed simulations
    })
    
    # Stop if we have enough successful simulations
    if (successful_sims >= max(10, n_sim * 0.8)) break
  }
  
  cat("  Successful simulations:", successful_sims, "\n")
  all_results <- rbind(all_results, method_results)
}

# =============================================================================
# STEP 4: CALCULATE PERFORMANCE METRICS
# =============================================================================

cat("\n=== CALCULATING PERFORMANCE METRICS ===\n")

performance_summary <- data.frame()

for (cut_int in cut_intervals) {
  subset_results <- all_results[all_results$cut_interval == cut_int, ]
  
  if (nrow(subset_results) < 5) next  # Skip if too few results
  
  # Calculate metrics for each variable
  variables <- c("age", "sex", "treatment")
  
  for (var in variables) {
    true_value <- POPULATION_TRUTH[var]
    
    coef_col <- paste0(var, "_coef")
    se_col <- paste0(var, "_se")
    ci_lower_col <- paste0(var, "_ci_lower")
    ci_upper_col <- paste0(var, "_ci_upper")
    
    estimates <- subset_results[[coef_col]]
    se_estimates <- subset_results[[se_col]]
    ci_lower <- subset_results[[ci_lower_col]]
    ci_upper <- subset_results[[ci_upper_col]]
    
    # Performance metrics
    bias <- mean(estimates) - true_value
    rmse <- sqrt(mean((estimates - true_value)^2))
    coverage <- mean(ci_lower <= true_value & ci_upper >= true_value)
    avg_se <- mean(se_estimates)
    empirical_se <- sd(estimates)
    se_ratio <- avg_se / empirical_se
    
    performance_summary <- rbind(performance_summary, data.frame(
      cut_interval = cut_int,
      variable = var,
      n_sims = nrow(subset_results),
      bias = bias,
      rmse = rmse,
      coverage = coverage,
      avg_se = avg_se,
      empirical_se = empirical_se,
      se_ratio = se_ratio,
      stringsAsFactors = FALSE
    ))
  }
}

print(performance_summary)

# =============================================================================
# STEP 5: CREATE VISUALIZATIONS
# =============================================================================

cat("\n=== CREATING VISUALIZATIONS ===\n")

# Ensure cut_interval is ordered properly
performance_summary$cut_interval <- factor(performance_summary$cut_interval,
                                          levels = c("default", "10", "5", "2", "1", "0.5"))

# RMSE plot
p1 <- ggplot(performance_summary, aes(x = cut_interval, y = rmse, color = variable, group = variable)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  labs(title = "RMSE by Cut Interval",
       subtitle = paste("Population size:", format(N_pop, big.mark = ","), ", Simulations:", n_sim),
       x = "Cut Interval", y = "RMSE", color = "Variable") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(results_dir, "rmse_by_cut.png"), p1, width = 10, height = 6, dpi = 300)

# Coverage plot
p2 <- ggplot(performance_summary, aes(x = cut_interval, y = coverage, color = variable, group = variable)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
  labs(title = "Coverage Probability by Cut Interval",
       subtitle = "Red line shows nominal 95% coverage",
       x = "Cut Interval", y = "Coverage Probability", color = "Variable") +
  ylim(0, 1) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(results_dir, "coverage_by_cut.png"), p2, width = 10, height = 6, dpi = 300)

# SE Accuracy plot  
p3 <- ggplot(performance_summary, aes(x = cut_interval, y = se_ratio, color = variable, group = variable)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(title = "SE Ratio (Reported SE / Empirical SE) by Cut Interval",
       subtitle = "Values close to 1.0 indicate accurate SE estimation",
       x = "Cut Interval", y = "SE Ratio", color = "Variable") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(results_dir, "se_ratio_by_cut.png"), p3, width = 10, height = 6, dpi = 300)

cat("Plots saved to:", results_dir, "\n")

# =============================================================================
# STEP 6: GENERATE COMPREHENSIVE REPORT
# =============================================================================

cat("\n=== GENERATING REPORT ===\n")

# Write markdown report
write("## Simulation Setup", file = output_file, append = TRUE)
write(paste("- **Mode:**", MODE), file = output_file, append = TRUE)
write(paste("- **Population size:**", format(N_pop, big.mark = ",")), file = output_file, append = TRUE)
write(paste("- **Number of simulations:**", n_sim), file = output_file, append = TRUE)
write(paste("- **Sample size per simulation:**", sample_size), file = output_file, append = TRUE)
write(paste("- **Cut intervals tested:**", paste(cut_intervals, collapse = ", ")), file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

write("## Population Truth", file = output_file, append = TRUE)
write("```", file = output_file, append = TRUE)
for (i in names(POPULATION_TRUTH)) {
  write(paste(i, ":", round(POPULATION_TRUTH[i], 6)), file = output_file, append = TRUE)
}
write("```", file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

write("## Performance Summary", file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

# Create performance table
write("| Cut Interval | Variable | N Sims | Bias | RMSE | Coverage | SE Ratio |", file = output_file, append = TRUE)
write("|---------------|----------|--------|------|------|----------|----------|", file = output_file, append = TRUE)

for (i in 1:nrow(performance_summary)) {
  row <- performance_summary[i, ]
  write(paste("|", row$cut_interval, "|", row$variable, "|", row$n_sims, "|", 
             round(row$bias, 5), "|", round(row$rmse, 5), "|", round(row$coverage, 3), "|", 
             round(row$se_ratio, 3), "|"), file = output_file, append = TRUE)
}

write("", file = output_file, append = TRUE)
write("## Key Findings", file = output_file, append = TRUE)

# Find best performing cut interval
best_rmse <- performance_summary %>%
  group_by(cut_interval) %>%
  summarize(mean_rmse = mean(rmse), .groups = 'drop') %>%
  arrange(mean_rmse)

best_coverage <- performance_summary %>%
  group_by(cut_interval) %>%
  summarize(coverage_accuracy = mean(abs(coverage - 0.95)), .groups = 'drop') %>%
  arrange(coverage_accuracy)

write(paste("- **Best RMSE:** Cut interval", best_rmse$cut_interval[1], "with mean RMSE", round(best_rmse$mean_rmse[1], 6)), file = output_file, append = TRUE)
write(paste("- **Best Coverage:** Cut interval", best_coverage$cut_interval[1], "with coverage accuracy", round(best_coverage$coverage_accuracy[1], 4)), file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

write("## Visualizations", file = output_file, append = TRUE)
write("![RMSE by Cut Interval](rmse_by_cut.png)", file = output_file, append = TRUE)
write("![Coverage by Cut Interval](coverage_by_cut.png)", file = output_file, append = TRUE)
write("![SE Ratio by Cut Interval](se_ratio_by_cut.png)", file = output_file, append = TRUE)

# Save performance data
write.csv(performance_summary, file.path(results_dir, "performance_summary.csv"), row.names = FALSE)
write.csv(all_results, file.path(results_dir, "all_simulation_results.csv"), row.names = FALSE)

cat("\n=== SIMULATION COMPLETE ===\n")
cat("Results saved to directory:", results_dir, "\n")
cat("- Markdown report: simulation_report.md\n")
cat("- Performance data: performance_summary.csv\n")
cat("- All results: all_simulation_results.csv\n")
cat("- Plots: rmse_by_cut.png, coverage_by_cut.png, se_ratio_by_cut.png\n")

if (MODE == "test") {
  cat("\n*** TO RUN FULL SIMULATION: Change MODE to 'production' at the top of the script ***\n")
}