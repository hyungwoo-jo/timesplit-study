#!/usr/bin/env Rscript

# ============================================================================= 
# REALISTIC MODEL MISSPECIFICATION STUDY: Monotonic AGE² vs Linear AGE
# =============================================================================
# 
# Purpose: More realistic misspecification scenario
# Truth: monotonic increasing AGE² effect (not U-shaped)
# Fitted: researcher incorrectly uses linear AGE
# 
# Research question: Which SE method is most robust to realistic misspecification?
# =============================================================================

cat("=== REALISTIC MODEL MISSPECIFICATION STUDY ===\n")
cat("Truth: β_age * (AGE-minimum)² (monotonic increasing)\n")
cat("Fitted: β_age * AGE (linear misspecification)\n")
cat("Question: Which SE method handles realistic misspecification best?\n\n")

# Load required libraries
suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(dplyr)
  library(tidyr)
  library(parallel)
})

set.seed(123)

# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

DEBUG_MODE <- FALSE  # Quick test mode

if(DEBUG_MODE) {
  N_POPULATION <- 2000        # Small population for quick test
  SAMPLE_SIZE <- 100          # Small sample size
  N_SIMULATIONS <- 20         # Few simulations for test
  N_CORES <- 2               # Few cores for test
  cat("*** DEBUG MODE: Quick test parameters ***\n")
} else {
  # PRODUCTION PARAMETERS
  N_POPULATION <- 20000       # Large population for truth
  SAMPLE_SIZE <- 300          # Larger sample size for misspecification
  N_SIMULATIONS <- 200        # Number of simulations
  N_CORES <- 6               # Physical cores
  cat("*** PRODUCTION MODE: Using full parameters ***\n")
}

# Misspecification scenarios
AGE_SCENARIOS <- c("correct", "misspecified")  # correct = AGE², misspecified = AGE
CUT_INTERVALS <- c("none", "2")                # Limited cuts for focus
TIE_METHODS <- c("breslow", "efron")

cat("Population size:", format(N_POPULATION, big.mark = ","), "\n")
cat("Sample size:", SAMPLE_SIZE, "\n")
cat("Simulations:", N_SIMULATIONS, "\n")
cat("Cores:", N_CORES, "\n")
cat("Age scenarios:", paste(AGE_SCENARIOS, collapse = ", "), "\n")
cat("Cut intervals:", paste(CUT_INTERVALS, collapse = ", "), "\n")
cat("Tie methods:", paste(TIE_METHODS, collapse = ", "), "\n\n")

# =============================================================================
# STEP 1: GENERATE POPULATION WITH MONOTONIC AGE² TRUTH
# =============================================================================

cat("=== GENERATING POPULATION WITH MONOTONIC AGE² TRUTH ===\n")

# Generate population covariates
age_pop <- rnorm(N_POPULATION, mean = 65, sd = 12)
age_pop <- pmax(30, pmin(90, age_pop))  # Realistic age range 30-90
sex_pop <- rbinom(N_POPULATION, 1, 0.5)
treatment_pop <- rbinom(N_POPULATION, 1, 0.4)

# TRUE MODEL: MONOTONIC increasing AGE² effect (more realistic)
# Start from minimum age to avoid U-shape
age_min <- min(age_pop)  # Start from minimum age
age_from_min <- age_pop - age_min  # Age from minimum (always >= 0)
age_scaled <- age_from_min / 10  # Scale for numerical stability

# True coefficients for monotonic relationship
TRUE_AGE_QUAD_COEF <- 0.1       # Smaller coefficient for monotonic effect
TRUE_SEX_COEF <- 0.5           # Effect of sex
TRUE_TREATMENT_COEF <- -0.7    # Effect of treatment

# Generate survival times using TRUE monotonic quadratic model
# Event 1 (interest): hazard with monotonic AGE² effect
lambda1_pop <- 0.02 * exp(TRUE_AGE_QUAD_COEF * age_scaled^2 + 
                          TRUE_SEX_COEF * sex_pop + 
                          TRUE_TREATMENT_COEF * treatment_pop)

# Event 2 (competing): different monotonic AGE² effect
lambda2_pop <- 0.015 * exp(0.05 * age_scaled^2 + 
                           -0.3 * sex_pop + 
                           0.4 * treatment_pop)

time1_pop <- rexp(N_POPULATION, rate = lambda1_pop)
time2_pop <- rexp(N_POPULATION, rate = lambda2_pop)
censor_time_pop <- runif(N_POPULATION, min = 20, max = 100)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

population_data <- data.frame(
  id = 1:N_POPULATION,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), 
                 labels = c("censor", "event1", "event2")),
  age = age_pop,
  age_from_min = age_from_min,
  age_scaled = age_scaled,
  age_squared = age_scaled^2,  # True predictor (monotonic)
  sex = sex_pop,
  treatment = treatment_pop
)

# Verify monotonic relationship
cat("\nAge transformation verification:\n")
cat("Original age range:", range(age_pop), "\n")
cat("Age from minimum range:", range(age_from_min), "\n")
cat("Scaled age range:", range(age_scaled), "\n")
cat("Age squared range:", range(age_scaled^2), "\n")

# Check monotonic relationship
sample_ages <- seq(30, 90, by=10)
cat("\nMonotonic AGE² effect verification:\n")
for(age in sample_ages) {
  scaled_age <- (age - age_min) / 10
  quad_effect <- TRUE_AGE_QUAD_COEF * scaled_age^2
  cat(sprintf("Age %d: scaled=%.2f, AGE²effect=%.4f\n", 
              age, scaled_age, quad_effect))
}

# Event distribution summary
event_dist <- table(population_data$event)
cat("\nPopulation event distribution:\n")
print(event_dist)
cat("Event proportions:\n")
print(round(prop.table(event_dist), 3))

# Calculate population truth using CORRECT model (monotonic AGE²)
cat("\nCalculating population truth with CORRECT model (monotonic AGE²)...\n")

# CRR with correct model (AGE²)
tryCatch({
  crr_pop_correct <- crr(ftime = population_data$time,
                        fstatus = as.numeric(population_data$event) - 1,
                        cov1 = as.matrix(population_data[, c("age_squared", "sex", "treatment")]),
                        failcode = 1)
  
  TRUTH_CRR_CORRECT <- crr_pop_correct$coef
  names(TRUTH_CRR_CORRECT) <- c("age_squared", "sex", "treatment")
  cat("CRR truth (correct monotonic AGE²):\n")
  print(round(TRUTH_CRR_CORRECT, 6))
}, error = function(e) {
  TRUTH_CRR_CORRECT <- c(age_squared = NA, sex = NA, treatment = NA)
  cat("CRR truth failed:", e$message, "\n")
})

# Calculate what happens with MISSPECIFIED model (linear AGE)
cat("\nCalculating what happens with MISSPECIFIED model (linear AGE)...\n")

# CRR with misspecified model (linear AGE)
tryCatch({
  crr_pop_mis <- crr(ftime = population_data$time,
                    fstatus = as.numeric(population_data$event) - 1,
                    cov1 = as.matrix(population_data[, c("age_scaled", "sex", "treatment")]),
                    failcode = 1)
  
  TRUTH_CRR_MISSPEC <- crr_pop_mis$coef
  names(TRUTH_CRR_MISSPEC) <- c("age_scaled", "sex", "treatment")
  cat("CRR pseudo-truth (misspecified linear AGE):\n")
  print(round(TRUTH_CRR_MISSPEC, 6))
}, error = function(e) {
  TRUTH_CRR_MISSPEC <- c(age_scaled = NA, sex = NA, treatment = NA)
  cat("CRR misspec failed:", e$message, "\n")
})

# Check correlation between true quadratic and linear approximation
correlation <- cor(population_data$age_scaled, population_data$age_squared)
lm_fit <- lm(age_squared ~ age_scaled, data = population_data)
linear_approx_coef <- coef(lm_fit)[2]

cat(sprintf("\nRealistic misspecification analysis:\n"))
cat(sprintf("Correlation between linear AGE and AGE²: %.3f\n", correlation))
cat(sprintf("Linear approximation coefficient: %.3f\n", linear_approx_coef))
cat(sprintf("True AGE² coefficient: %.3f\n", TRUE_AGE_QUAD_COEF))
cat(sprintf("Misspecified linear coefficient: %.6f\n", TRUTH_CRR_MISSPEC["age_scaled"]))

# Set primary truth for comparison (misspecified model truth)
POPULATION_TRUTH <- TRUTH_CRR_MISSPEC

cat("\nUsing misspecified model truth for SE comparison:\n")
cat("age (linear):  ", sprintf("%.6f", POPULATION_TRUTH["age_scaled"]), "\n")
cat("sex:          ", sprintf("%.6f", POPULATION_TRUTH["sex"]), "\n")
cat("treatment:    ", sprintf("%.6f", POPULATION_TRUTH["treatment"]), "\n")

# =============================================================================
# UTILITY FUNCTIONS (same as before)
# =============================================================================

# Function to extract SEs for both correct and misspecified models
extract_misspec_ses <- function(data, age_scenario = "misspecified", 
                                cut_interval = "none", tie_method = "breslow") {
  
  results <- list()
  results$age_scenario <- age_scenario
  
  # Prepare Fine-Gray data
  tryCatch({
    fg_data <- finegray(Surv(time, event) ~ ., data = data, etype = "event1")
    
    # Apply time splitting if requested
    if(cut_interval != "none") {
      cut_by <- as.numeric(cut_interval)
      max_time <- max(fg_data$fgstop)
      cuts <- seq(0, max_time, by = cut_by)
      cuts <- cuts[cuts < max_time]
      
      if(length(cuts) > 1) {
        fg_data <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                            data = fg_data,
                            cut = cuts,
                            episode = "interval")
        fg_data <- fg_data[order(fg_data$id, fg_data$fgstart), ]
      }
    }
    
    results$n_rows <- nrow(fg_data)
    results$n_unique_ids <- length(unique(fg_data$id))
    
    # Choose formula based on scenario
    if(age_scenario == "correct") {
      formula_str <- "Surv(fgstart, fgstop, fgstatus) ~ age_squared + sex + treatment"
      age_var <- "age_squared"
    } else {
      formula_str <- "Surv(fgstart, fgstop, fgstatus) ~ age_scaled + sex + treatment"
      age_var <- "age_scaled"
    }
    
    formula_obj <- as.formula(formula_str)
    
  }, error = function(e) {
    return(list(error = paste("Fine-Gray preparation failed:", e$message)))
  })
  
  # 1. CRR (only for non-split data)
  if(cut_interval == "none") {
    tryCatch({
      if(age_scenario == "correct") {
        covar_matrix <- as.matrix(data[, c("age_squared", "sex", "treatment")])
      } else {
        covar_matrix <- as.matrix(data[, c("age_scaled", "sex", "treatment")])
      }
      
      crr_fit <- crr(ftime = data$time,
                     fstatus = as.numeric(data$event) - 1,
                     cov1 = covar_matrix,
                     failcode = 1)
      
      results$crr_coef <- crr_fit$coef
      results$crr_se <- sqrt(diag(crr_fit$var))
      names(results$crr_coef) <- c(age_var, "sex", "treatment")
      names(results$crr_se) <- c(age_var, "sex", "treatment")
      
    }, error = function(e) {
      results$crr_coef <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
      results$crr_se <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
    })
  } else {
    results$crr_coef <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
    results$crr_se <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
  }
  
  # 2. Fine-Gray naive
  tryCatch({
    fit_naive <- coxph(formula_obj, data = fg_data, weights = fg_data$fgwt, 
                       robust = FALSE, ties = tie_method)
    
    results$fg_naive_coef <- coef(fit_naive)
    results$fg_naive_se <- sqrt(diag(vcov(fit_naive)))
    
  }, error = function(e) {
    results$fg_naive_coef <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
    results$fg_naive_se <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
  })
  
  # 3. Fine-Gray cluster
  tryCatch({
    fit_cluster <- coxph(formula_obj, data = fg_data, weights = fg_data$fgwt, 
                         cluster = fg_data$id, ties = tie_method)
    
    results$fg_cluster_coef <- coef(fit_cluster)
    results$fg_cluster_se <- sqrt(diag(vcov(fit_cluster)))
    
  }, error = function(e) {
    results$fg_cluster_coef <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
    results$fg_cluster_se <- setNames(c(NA, NA, NA), c(age_var, "sex", "treatment"))
  })
  
  return(results)
}

# =============================================================================
# STEP 2: MAIN SIMULATION FUNCTION (same as before)
# =============================================================================

run_misspec_simulation <- function(sim_id, sample_idx, 
                                  age_scenario, cut_interval, tie_method) {
  
  # Sample data
  sample_data <- population_data[sample_idx, ]
  
  # Check minimum events
  n_event1 <- sum(sample_data$event == "event1")
  if(n_event1 < 10) {  # Higher threshold for misspecification study
    return(NULL)
  }
  
  # Extract SEs for the scenario
  se_results <- extract_misspec_ses(sample_data, age_scenario, cut_interval, tie_method)
  
  if("error" %in% names(se_results)) {
    return(NULL)
  }
  
  # Determine age variable name and truth
  if(age_scenario == "correct") {
    age_var <- "age_squared"
    age_truth <- TRUTH_CRR_CORRECT["age_squared"]
  } else {
    age_var <- "age_scaled"
    age_truth <- POPULATION_TRUTH["age_scaled"]
  }
  
  # Prepare results for each variable
  results_list <- list()
  
  for(var in c(age_var, "sex", "treatment")) {
    # Get appropriate truth value
    if(var == age_var) {
      true_val <- age_truth
    } else {
      true_val <- POPULATION_TRUTH[var]
    }
    
    result_row <- data.frame(
      sim_id = sim_id,
      variable = var,
      age_scenario = age_scenario,
      cut_interval = cut_interval,
      tie_method = tie_method,
      
      sample_size = nrow(sample_data),
      n_event1 = n_event1,
      n_rows = se_results$n_rows %||% NA,
      n_unique_ids = se_results$n_unique_ids %||% NA,
      
      # True coefficient
      true_coef = true_val,
      
      # Results
      crr_coef = se_results$crr_coef[var] %||% NA,
      crr_se = se_results$crr_se[var] %||% NA,
      
      fg_naive_coef = se_results$fg_naive_coef[var] %||% NA,
      fg_naive_se = se_results$fg_naive_se[var] %||% NA,
      
      fg_cluster_coef = se_results$fg_cluster_coef[var] %||% NA,
      fg_cluster_se = se_results$fg_cluster_se[var] %||% NA,
      
      stringsAsFactors = FALSE
    )
    
    results_list[[var]] <- result_row
  }
  
  return(do.call(rbind, results_list))
}

# Helper function for missing values
`%||%` <- function(x, y) if(is.null(x) || is.na(x)) y else x

# =============================================================================
# STEP 3: RUN PARALLEL SIMULATION (same as before but with new name)
# =============================================================================

cat("\n=== RUNNING REALISTIC MISSPECIFICATION SIMULATION ===\n")

# Create output directory
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("realistic_misspec_study_", timestamp)
dir.create(results_dir, showWarnings = FALSE)
cat("Results directory:", results_dir, "\n")

# Generate all combinations
all_combinations <- expand.grid(
  age_scenario = AGE_SCENARIOS,
  cut_interval = CUT_INTERVALS,
  tie_method = TIE_METHODS,
  stringsAsFactors = FALSE
)

cat("Total combinations:", nrow(all_combinations), "\n")
cat("Total simulations:", nrow(all_combinations) * N_SIMULATIONS, "\n\n")

# Pre-generate sample indices for reproducibility
set.seed(456)
all_sample_indices <- replicate(N_SIMULATIONS, 
                                sample(1:N_POPULATION, SAMPLE_SIZE, replace = FALSE), 
                                simplify = FALSE)

# Run simulation for each combination
all_simulation_results <- list()

for(comb_idx in 1:nrow(all_combinations)) {
  combination <- all_combinations[comb_idx, ]
  
  cat(sprintf("=== Combination %d/%d ===\n", comb_idx, nrow(all_combinations)))
  cat(sprintf("Age scenario: %s, Cut: %s, Tie method: %s\n", 
              combination$age_scenario, combination$cut_interval, combination$tie_method))
  
  start_time <- Sys.time()
  
  # Run simulations in parallel
  if(N_CORES > 1 && .Platform$OS.type == "unix") {
    sim_results_list <- mclapply(1:N_SIMULATIONS, function(sim_id) {
      run_misspec_simulation(sim_id = sim_id,
                            sample_idx = all_sample_indices[[sim_id]],
                            age_scenario = combination$age_scenario,
                            cut_interval = combination$cut_interval,
                            tie_method = combination$tie_method)
    }, mc.cores = N_CORES)
  } else {
    # Sequential execution for Windows or single core
    sim_results_list <- lapply(1:N_SIMULATIONS, function(sim_id) {
      run_misspec_simulation(sim_id = sim_id,
                            sample_idx = all_sample_indices[[sim_id]],
                            age_scenario = combination$age_scenario,
                            cut_interval = combination$cut_interval,
                            tie_method = combination$tie_method)
    })
  }
  
  # Combine results
  sim_results <- do.call(rbind, sim_results_list[!sapply(sim_results_list, is.null)])
  
  end_time <- Sys.time()
  duration <- as.numeric(difftime(end_time, start_time, units = "mins"))
  
  if(!is.null(sim_results) && nrow(sim_results) > 0) {
    all_simulation_results[[comb_idx]] <- sim_results
    cat(sprintf("Completed: %d simulations in %.1f minutes\n", 
                nrow(sim_results)/3, duration))  # Divide by 3 for 3 variables
  } else {
    cat("No successful simulations\n")
  }
  
  cat("\n")
}

# =============================================================================
# STEP 4: ANALYZE RESULTS (same analysis as before)
# =============================================================================

cat("=== ANALYZING REALISTIC MISSPECIFICATION RESULTS ===\n")

# Combine all results
final_results <- do.call(rbind, all_simulation_results)

if(is.null(final_results) || nrow(final_results) == 0) {
  cat("ERROR: No simulation results obtained!\n")
  quit(status = 1)
}

cat("Total result rows:", nrow(final_results), "\n")

# Save raw results
write.csv(final_results, file.path(results_dir, "realistic_misspec_raw_results.csv"), row.names = FALSE)

# Calculate performance metrics
cat("Calculating performance metrics...\n")

performance_summary <- final_results %>%
  filter(!is.na(fg_cluster_coef)) %>%
  group_by(variable, age_scenario, cut_interval, tie_method) %>%
  summarise(
    n_sims = n(),
    
    # True coefficient
    true_coef = first(true_coef),
    
    # Mean coefficients
    mean_crr_coef = mean(crr_coef, na.rm = TRUE),
    mean_fg_naive_coef = mean(fg_naive_coef, na.rm = TRUE),
    mean_fg_cluster_coef = mean(fg_cluster_coef, na.rm = TRUE),
    
    # Bias
    bias_crr = mean(crr_coef - true_coef, na.rm = TRUE),
    bias_fg_naive = mean(fg_naive_coef - true_coef, na.rm = TRUE),
    bias_fg_cluster = mean(fg_cluster_coef - true_coef, na.rm = TRUE),
    
    # RMSE
    rmse_crr = sqrt(mean((crr_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_naive = sqrt(mean((fg_naive_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_cluster = sqrt(mean((fg_cluster_coef - true_coef)^2, na.rm = TRUE)),
    
    # Mean SE
    mean_crr_se = mean(crr_se, na.rm = TRUE),
    mean_fg_naive_se = mean(fg_naive_se, na.rm = TRUE),
    mean_fg_cluster_se = mean(fg_cluster_se, na.rm = TRUE),
    
    # Empirical SE
    empirical_se = sd(fg_cluster_coef, na.rm = TRUE),
    
    # SE ratios
    se_ratio_crr = mean(crr_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_naive = mean(fg_naive_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_cluster = mean(fg_cluster_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    
    # Coverage
    coverage_crr = mean(abs(crr_coef - true_coef) <= 1.96 * crr_se, na.rm = TRUE),
    coverage_fg_naive = mean(abs(fg_naive_coef - true_coef) <= 1.96 * fg_naive_se, na.rm = TRUE),
    coverage_fg_cluster = mean(abs(fg_cluster_coef - true_coef) <= 1.96 * fg_cluster_se, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  filter(n_sims >= 5)

# Save performance summary
write.csv(performance_summary, file.path(results_dir, "realistic_misspec_performance_summary.csv"), row.names = FALSE)

cat("Performance summary saved\n")
cat("Results saved to:", results_dir, "\n")

if(DEBUG_MODE) {
  cat("\n*** DEBUG MODE: Remember to set DEBUG_MODE = FALSE for production run! ***\n")
}

cat("\nRealistic model misspecification study completed at:", format(Sys.time()), "\n")
cat("=== END OF REALISTIC MISSPECIFICATION STUDY ===\n")