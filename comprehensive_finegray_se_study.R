#!/usr/bin/env Rscript

# ============================================================================= 
# COMPREHENSIVE FINE-GRAY STANDARD ERROR COMPARISON STUDY
# =============================================================================
# 
# Author: Research Team
# Date: 2025-01-13
# 
# Purpose: Comprehensive comparison of SE calculation methods in Fine-Gray models
# Including tie handling, time-splitting effects, and parallel simulation
# 
# Methods compared:
# 1. CRR package
# 2. Fine-Gray (coxph)
# 3. Fine-Gray cluster(id)
# 4. Time-split variants
# 5. Tie handling methods (Breslow, Efron)
# 
# =============================================================================

cat("=== COMPREHENSIVE FINE-GRAY SE COMPARISON STUDY ===\n")
cat("Starting at:", format(Sys.time()), "\n\n")

# Load required libraries
suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)  # for CRR
  library(dplyr)
  library(tidyr)
  library(parallel)
})

set.seed(123)

# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

# DEBUGGING PARAMETERS (uncomment for quick testing)
DEBUG_MODE <- FALSE
if(DEBUG_MODE) {
  N_POPULATION <- 2000        # Small population for debugging
  SAMPLE_SIZE <- 100          # Small sample size
  N_SIMULATIONS <- 20         # Few simulations
  N_CORES <- 2               # Few cores
  cat("*** DEBUG MODE: Using small parameters ***\n")
} else {
  # PRODUCTION PARAMETERS
  N_POPULATION <- 50000       # Large population for truth
  SAMPLE_SIZE <- 200         # Realistic sample size
  N_SIMULATIONS <- 300       # Number of simulations
  N_CORES <- 6               # Physical cores (8 total - 2 for system)
  cat("*** PRODUCTION MODE: Using full parameters ***\n")
}

# Study parameters
CUT_INTERVALS <- c("none", "5", "2", "1")  # Time splitting intervals
TIE_METHODS <- c("breslow", "efron")       # Tie handling methods
TIE_PROPORTIONS <- c(0, 0.1, 0.3, 0.5)    # Proportion of ties to create

cat("Population size:", format(N_POPULATION, big.mark = ","), "\n")
cat("Sample size:", SAMPLE_SIZE, "\n")
cat("Simulations:", N_SIMULATIONS, "\n")
cat("Cores:", N_CORES, "\n")
cat("Cut intervals:", paste(CUT_INTERVALS, collapse = ", "), "\n")
cat("Tie methods:", paste(TIE_METHODS, collapse = ", "), "\n")
cat("Tie proportions:", paste(TIE_PROPORTIONS, collapse = ", "), "\n\n")

# =============================================================================
# STEP 1: GENERATE POPULATION AND CALCULATE TRUTH
# =============================================================================

cat("=== CALCULATING POPULATION TRUTH ===\n")

# Generate large population with realistic competing risks
age_pop <- rnorm(N_POPULATION, mean = 65, sd = 10)
sex_pop <- rbinom(N_POPULATION, 1, 0.5)
treatment_pop <- rbinom(N_POPULATION, 1, 0.4)

# Generate competing risk survival times
# Event 1 (interest): hazard affected by treatment
lambda1_pop <- 0.015 * exp(0.02 * age_pop + 0.5 * sex_pop - 0.7 * treatment_pop)
# Event 2 (competing): hazard less affected by treatment  
lambda2_pop <- 0.012 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.3 * treatment_pop)

time1_pop <- rexp(N_POPULATION, rate = lambda1_pop)
time2_pop <- rexp(N_POPULATION, rate = lambda2_pop)
censor_time_pop <- runif(N_POPULATION, min = 30, max = 120)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

population_data <- data.frame(
  id = 1:N_POPULATION,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), 
                 labels = c("censor", "event1", "event2")),
  age = age_pop,
  sex = sex_pop,
  treatment = treatment_pop
)

# Calculate population truth using different methods
cat("Calculating population truth...\n")

# 1. CRR truth
tryCatch({
  crr_pop <- crr(ftime = population_data$time,
                 fstatus = as.numeric(population_data$event) - 1,
                 cov1 = as.matrix(population_data[, c("age", "sex", "treatment")]),
                 failcode = 1)
  
  TRUTH_CRR <- crr_pop$coef
  names(TRUTH_CRR) <- c("age", "sex", "treatment")
  
  cat("CRR truth calculated\n")
}, error = function(e) {
  TRUTH_CRR <- c(age = NA, sex = NA, treatment = NA)
  cat("CRR truth failed:", e$message, "\n")
})

# 2. Fine-Gray truth
tryCatch({
  fg_pop <- finegray(Surv(time, event) ~ ., 
                     data = population_data, 
                     etype = "event1")
  
  cox_pop <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                   data = fg_pop, weights = fg_pop$fgwt)
  
  TRUTH_FINEGRAY <- coef(cox_pop)
  
  cat("Fine-Gray truth calculated\n")
}, error = function(e) {
  TRUTH_FINEGRAY <- c(age = NA, sex = NA, treatment = NA)
  cat("Fine-Gray truth failed:", e$message, "\n")
})

# Event distribution summary
event_dist <- table(population_data$event)
cat("\nPopulation event distribution:\n")
print(event_dist)
cat("Event proportions:\n")
print(round(prop.table(event_dist), 3))

cat("\nPopulation truths:\n")
cat("CRR:      ", sprintf("%.6f", TRUTH_CRR), "\n")
cat("Fine-Gray:", sprintf("%.6f", TRUTH_FINEGRAY), "\n")

# Use Fine-Gray as primary truth (more stable)
POPULATION_TRUTH <- TRUTH_FINEGRAY

# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

# Function to create ties by rounding to day units
create_ties <- function(data, tie_proportion = 0.1) {
  if(tie_proportion <= 0) return(data)
  
  # Create copy
  data_tied <- data
  
  # Calculate time range and appropriate rounding
  time_range <- max(data$time) - min(data$time)
  
  if(tie_proportion <= 0.1) {
    # Light ties: round to nearest day
    round_unit <- 1.0
  } else if(tie_proportion <= 0.3) {
    # Medium ties: round to nearest 0.5 days
    round_unit <- 0.5
  } else {
    # Heavy ties: round to nearest 0.2 days
    round_unit <- 0.2
  }
  
  # Apply rounding
  data_tied$time <- round(data_tied$time / round_unit) * round_unit
  
  # Calculate actual tie proportion
  n_unique_original <- length(unique(data$time))
  n_unique_tied <- length(unique(data_tied$time))
  actual_tie_prop <- 1 - (n_unique_tied / n_unique_original)
  
  attr(data_tied, "actual_tie_proportion") <- actual_tie_prop
  attr(data_tied, "round_unit") <- round_unit
  
  return(data_tied)
}

# Function to extract all SE types
extract_all_ses <- function(data, cut_interval = "none", tie_method = "breslow") {
  
  results <- list()
  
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
    results$weight_range <- range(fg_data$fgwt)
    
  }, error = function(e) {
    return(list(error = paste("Fine-Gray preparation failed:", e$message)))
  })
  
  # 1. CRR (only for non-split data)
  if(cut_interval == "none") {
    tryCatch({
      crr_fit <- crr(ftime = data$time,
                     fstatus = as.numeric(data$event) - 1,
                     cov1 = as.matrix(data[, c("age", "sex", "treatment")]),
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
  
  # 2. Fine-Gray naive
  tryCatch({
    fit_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_data, weights = fg_data$fgwt, 
                       robust = FALSE, ties = tie_method)
    
    results$fg_naive_coef <- coef(fit_naive)
    results$fg_naive_se <- sqrt(diag(vcov(fit_naive)))
    
  }, error = function(e) {
    results$fg_naive_coef <- c(age = NA, sex = NA, treatment = NA)
    results$fg_naive_se <- c(age = NA, sex = NA, treatment = NA)
  })
  
  # 3. Fine-Gray robust (WITH id - 기존 비교)
  tryCatch({
    fit_robust_with_id <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                                data = fg_data, weights = fg_data$fgwt, 
                                robust = TRUE, ties = tie_method, id = fg_data$id)
    
    results$fg_robust_coef <- coef(fit_robust_with_id)
    results$fg_robust_se <- sqrt(diag(vcov(fit_robust_with_id)))
    
  }, error = function(e) {
    results$fg_robust_coef <- c(age = NA, sex = NA, treatment = NA)
    results$fg_robust_se <- c(age = NA, sex = NA, treatment = NA)
  })
  
  # 4. Fine-Gray cluster 
  tryCatch({
    fit_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                         data = fg_data, weights = fg_data$fgwt, 
                         cluster = fg_data$id, ties = tie_method)
    
    results$fg_cluster_coef <- coef(fit_cluster)
    results$fg_cluster_se <- sqrt(diag(vcov(fit_cluster)))
    
  }, error = function(e) {
    results$fg_cluster_coef <- c(age = NA, sex = NA, treatment = NA)
    results$fg_cluster_se <- c(age = NA, sex = NA, treatment = NA)
  })
  
  # 5. Fine-Gray robust WITHOUT cluster/id (핵심 새 비교!)
  # 이론적으로는 cluster 없으면 각 행이 독립으로 처리되어 SE가 달라질 수 있음
  # 실제로는 survival 패키지에서 robust=TRUE는 cluster나 id와 함께 사용됨
  # 여기서는 실험적으로 dummy cluster를 각 행마다 다르게 만들어 테스트
  tryCatch({
    # 각 행에 고유한 cluster ID 부여 (각 행을 독립으로 처리)
    fg_data_independent <- fg_data
    fg_data_independent$row_cluster <- 1:nrow(fg_data_independent)
    
    fit_robust_no_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                                   data = fg_data_independent, weights = fg_data_independent$fgwt, 
                                   cluster = fg_data_independent$row_cluster, ties = tie_method)
    
    results$fg_robust_no_cluster_coef <- coef(fit_robust_no_cluster)
    results$fg_robust_no_cluster_se <- sqrt(diag(vcov(fit_robust_no_cluster)))
    
  }, error = function(e) {
    # 오류 발생시 naive와 동일하게 처리
    results$fg_robust_no_cluster_coef <- results$fg_naive_coef
    results$fg_robust_no_cluster_se <- results$fg_naive_se
  })
  
  return(results)
}

# =============================================================================
# STEP 2: MAIN SIMULATION FUNCTION
# =============================================================================

run_single_simulation <- function(sim_id, sample_idx, 
                                  cut_interval, tie_method, tie_proportion) {
  
  # Sample data
  sample_data <- population_data[sample_idx, ]
  
  # Create ties if requested
  if(tie_proportion > 0) {
    sample_data <- create_ties(sample_data, tie_proportion)
    actual_tie_prop <- attr(sample_data, "actual_tie_proportion")
  } else {
    actual_tie_prop <- 0
  }
  
  # Check minimum events
  n_event1 <- sum(sample_data$event == "event1")
  if(n_event1 < 5) {
    return(NULL)
  }
  
  # Extract all SEs
  se_results <- extract_all_ses(sample_data, cut_interval, tie_method)
  
  if("error" %in% names(se_results)) {
    return(NULL)
  }
  
  # Prepare results for each variable
  results_list <- list()
  
  for(var in c("age", "sex", "treatment")) {
    result_row <- data.frame(
      sim_id = sim_id,
      variable = var,
      cut_interval = cut_interval,
      tie_method = tie_method,
      tie_proportion_target = tie_proportion,
      tie_proportion_actual = actual_tie_prop,
      
      sample_size = nrow(sample_data),
      n_event1 = n_event1,
      n_rows = se_results$n_rows %||% NA,
      n_unique_ids = se_results$n_unique_ids %||% NA,
      
      # True coefficients
      true_coef = POPULATION_TRUTH[var],
      
      # CRR results
      crr_coef = se_results$crr_coef[var] %||% NA,
      crr_se = se_results$crr_se[var] %||% NA,
      
      # Fine-Gray naive results
      fg_naive_coef = se_results$fg_naive_coef[var] %||% NA,
      fg_naive_se = se_results$fg_naive_se[var] %||% NA,
      
      # Fine-Gray robust results
      fg_robust_coef = se_results$fg_robust_coef[var] %||% NA,
      fg_robust_se = se_results$fg_robust_se[var] %||% NA,
      
      # Fine-Gray cluster results
      fg_cluster_coef = se_results$fg_cluster_coef[var] %||% NA,
      fg_cluster_se = se_results$fg_cluster_se[var] %||% NA,
      
      # Fine-Gray robust WITHOUT cluster (새 비교)
      fg_robust_no_cluster_coef = se_results$fg_robust_no_cluster_coef[var] %||% NA,
      fg_robust_no_cluster_se = se_results$fg_robust_no_cluster_se[var] %||% NA,
      
      stringsAsFactors = FALSE
    )
    
    results_list[[var]] <- result_row
  }
  
  return(do.call(rbind, results_list))
}

# Helper function for missing values
`%||%` <- function(x, y) if(is.null(x) || is.na(x)) y else x

# =============================================================================
# STEP 3: RUN PARALLEL SIMULATION
# =============================================================================

cat("\n=== RUNNING COMPREHENSIVE SIMULATION ===\n")

# System information
cat("System information:\n")
cat("- Logical cores (threads):", parallel::detectCores(), "\n")
cat("- Physical cores: ~", parallel::detectCores() %/% 2, "\n")
cat("- Using cores:", N_CORES, "\n")
cat("- Memory info:\n")
system("free -h | head -2")

# Setup parallel processing
cat("Using", N_CORES, "cores for parallel processing\n")

# Create output directory
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_dir <- paste0("finegray_se_study_", timestamp)
dir.create(results_dir, showWarnings = FALSE)
cat("Results directory:", results_dir, "\n")

# Generate all combinations
all_combinations <- expand.grid(
  cut_interval = CUT_INTERVALS,
  tie_method = TIE_METHODS,
  tie_proportion = TIE_PROPORTIONS,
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
  cat(sprintf("Cut: %s, Tie method: %s, Tie proportion: %.1f\n", 
              combination$cut_interval, combination$tie_method, combination$tie_proportion))
  
  start_time <- Sys.time()
  
  # Run simulations in parallel using mclapply
  if(N_CORES > 1 && .Platform$OS.type == "unix") {
    sim_results_list <- mclapply(1:N_SIMULATIONS, function(sim_id) {
      run_single_simulation(sim_id = sim_id,
                            sample_idx = all_sample_indices[[sim_id]],
                            cut_interval = combination$cut_interval,
                            tie_method = combination$tie_method,
                            tie_proportion = combination$tie_proportion)
    }, mc.cores = N_CORES)
  } else {
    # Sequential execution for Windows or single core
    sim_results_list <- lapply(1:N_SIMULATIONS, function(sim_id) {
      run_single_simulation(sim_id = sim_id,
                            sample_idx = all_sample_indices[[sim_id]],
                            cut_interval = combination$cut_interval,
                            tie_method = combination$tie_method,
                            tie_proportion = combination$tie_proportion)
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

# Parallel processing complete

# =============================================================================
# STEP 4: COMBINE AND ANALYZE RESULTS
# =============================================================================

cat("=== ANALYZING RESULTS ===\n")

# Combine all results
final_results <- do.call(rbind, all_simulation_results)

if(is.null(final_results) || nrow(final_results) == 0) {
  cat("ERROR: No simulation results obtained!\n")
  quit(status = 1)
}

cat("Total result rows:", nrow(final_results), "\n")
cat("Unique combinations:", length(unique(paste(final_results$cut_interval, 
                                                final_results$tie_method, 
                                                final_results$tie_proportion))), "\n")

# Calculate performance metrics
cat("Calculating performance metrics...\n")

performance_summary <- final_results %>%
  filter(!is.na(fg_cluster_coef)) %>%  # Use cluster as reference
  group_by(variable, cut_interval, tie_method, tie_proportion_target) %>%
  summarise(
    n_sims = n(),
    mean_tie_proportion_actual = mean(tie_proportion_actual, na.rm = TRUE),
    
    # True coefficient
    true_coef = first(true_coef),
    
    # Mean coefficients
    mean_crr_coef = mean(crr_coef, na.rm = TRUE),
    mean_fg_naive_coef = mean(fg_naive_coef, na.rm = TRUE),
    mean_fg_robust_coef = mean(fg_robust_coef, na.rm = TRUE),
    mean_fg_cluster_coef = mean(fg_cluster_coef, na.rm = TRUE),
    mean_fg_robust_no_cluster_coef = mean(fg_robust_no_cluster_coef, na.rm = TRUE),
    
    # Bias
    bias_crr = mean(crr_coef - true_coef, na.rm = TRUE),
    bias_fg_naive = mean(fg_naive_coef - true_coef, na.rm = TRUE),
    bias_fg_robust = mean(fg_robust_coef - true_coef, na.rm = TRUE),
    bias_fg_cluster = mean(fg_cluster_coef - true_coef, na.rm = TRUE),
    bias_fg_robust_no_cluster = mean(fg_robust_no_cluster_coef - true_coef, na.rm = TRUE),
    
    # RMSE
    rmse_crr = sqrt(mean((crr_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_naive = sqrt(mean((fg_naive_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_robust = sqrt(mean((fg_robust_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_cluster = sqrt(mean((fg_cluster_coef - true_coef)^2, na.rm = TRUE)),
    rmse_fg_robust_no_cluster = sqrt(mean((fg_robust_no_cluster_coef - true_coef)^2, na.rm = TRUE)),
    
    # Mean SE
    mean_crr_se = mean(crr_se, na.rm = TRUE),
    mean_fg_naive_se = mean(fg_naive_se, na.rm = TRUE),
    mean_fg_robust_se = mean(fg_robust_se, na.rm = TRUE),
    mean_fg_cluster_se = mean(fg_cluster_se, na.rm = TRUE),
    mean_fg_robust_no_cluster_se = mean(fg_robust_no_cluster_se, na.rm = TRUE),
    
    # Empirical SE (from coefficient variation)
    empirical_se = sd(fg_cluster_coef, na.rm = TRUE),
    
    # SE ratios (SE accuracy)
    se_ratio_crr = mean(crr_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_naive = mean(fg_naive_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_robust = mean(fg_robust_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_cluster = mean(fg_cluster_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    se_ratio_fg_robust_no_cluster = mean(fg_robust_no_cluster_se, na.rm = TRUE) / sd(fg_cluster_coef, na.rm = TRUE),
    
    # Coverage (95% CI)
    coverage_crr = mean(abs(crr_coef - true_coef) <= 1.96 * crr_se, na.rm = TRUE),
    coverage_fg_naive = mean(abs(fg_naive_coef - true_coef) <= 1.96 * fg_naive_se, na.rm = TRUE),
    coverage_fg_robust = mean(abs(fg_robust_coef - true_coef) <= 1.96 * fg_robust_se, na.rm = TRUE),
    coverage_fg_cluster = mean(abs(fg_cluster_coef - true_coef) <= 1.96 * fg_cluster_se, na.rm = TRUE),
    coverage_fg_robust_no_cluster = mean(abs(fg_robust_no_cluster_coef - true_coef) <= 1.96 * fg_robust_no_cluster_se, na.rm = TRUE),
    
    # Data characteristics
    mean_n_rows = mean(n_rows, na.rm = TRUE),
    mean_expansion_factor = mean(n_rows / n_unique_ids, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  filter(n_sims >= 5)  # Only include conditions with sufficient data

# =============================================================================
# STEP 5: SAVE RESULTS AND CREATE REPORT
# =============================================================================

cat("=== SAVING RESULTS ===\n")

# Save data files
write.csv(final_results, file.path(results_dir, "all_simulation_results.csv"), row.names = FALSE)
write.csv(performance_summary, file.path(results_dir, "performance_summary.csv"), row.names = FALSE)

# Create comprehensive markdown report
report_file <- file.path(results_dir, "comprehensive_study_report.md")

cat("# Comprehensive Fine-Gray SE Comparison Study\n\n", file = report_file)
cat(sprintf("**Generated:** %s\n", Sys.time()), file = report_file, append = TRUE)
cat(sprintf("**Population size:** %s\n", format(N_POPULATION, big.mark = ",")), file = report_file, append = TRUE)
cat(sprintf("**Sample size:** %d\n", SAMPLE_SIZE), file = report_file, append = TRUE)
cat(sprintf("**Target simulations:** %d\n", N_SIMULATIONS), file = report_file, append = TRUE)
cat(sprintf("**Cores used:** %d\n", N_CORES), file = report_file, append = TRUE)
cat(sprintf("**Total result rows:** %s\n\n", format(nrow(final_results), big.mark = ",")), file = report_file, append = TRUE)

cat("## Population Truth\n\n", file = report_file, append = TRUE)
cat("Population coefficients (Fine-Gray method):\n", file = report_file, append = TRUE)
for(var in names(POPULATION_TRUTH)) {
  cat(sprintf("- **%s**: %.6f\n", var, POPULATION_TRUTH[var]), file = report_file, append = TRUE)
}

cat("\n## Event Distribution\n\n", file = report_file, append = TRUE)
cat("Population event counts:\n", file = report_file, append = TRUE)
for(i in 1:length(event_dist)) {
  cat(sprintf("- %s: %s (%.1f%%)\n", 
              names(event_dist)[i], 
              format(event_dist[i], big.mark = ","),
              100 * event_dist[i]/sum(event_dist)), 
      file = report_file, append = TRUE)
}

cat("\n## Study Design\n\n", file = report_file, append = TRUE)
cat("**Cut intervals:** ", paste(CUT_INTERVALS, collapse = ", "), "\n", file = report_file, append = TRUE)
cat("**Tie methods:** ", paste(TIE_METHODS, collapse = ", "), "\n", file = report_file, append = TRUE)
cat("**Tie proportions:** ", paste(TIE_PROPORTIONS, collapse = ", "), "\n\n", file = report_file, append = TRUE)

cat("**Methods compared:**\n", file = report_file, append = TRUE)
cat("1. **CRR**: cmprsk package (only for non-split data)\n", file = report_file, append = TRUE)
cat("2. **FG Naive**: Fine-Gray with coxph, robust=FALSE\n", file = report_file, append = TRUE)
cat("3. **FG Robust**: Fine-Gray with coxph, robust=TRUE, id=id (기존 비교)\n", file = report_file, append = TRUE)
cat("4. **FG Cluster**: Fine-Gray with coxph, cluster(id)\n", file = report_file, append = TRUE)
cat("5. **FG Robust No Cluster**: Fine-Gray with coxph, robust=TRUE (cluster 없음)\n\n", file = report_file, append = TRUE)

# Key findings section
cat("## Key Findings\n\n", file = report_file, append = TRUE)

if(nrow(performance_summary) > 0) {
  
  # SE differences by cut interval
  cat("### 1. Effect of Time Splitting on SE\n\n", file = report_file, append = TRUE)
  
  se_by_cut <- performance_summary %>%
    filter(tie_proportion_target == 0, tie_method == "breslow") %>%
    select(variable, cut_interval, 
           mean_fg_naive_se, mean_fg_robust_se, mean_fg_cluster_se, mean_fg_robust_no_cluster_se) %>%
    arrange(variable, cut_interval)
  
  for(var in unique(se_by_cut$variable)) {
    var_data <- se_by_cut[se_by_cut$variable == var, ]
    cat(sprintf("**%s variable:**\n", var), file = report_file, append = TRUE)
    
    for(i in 1:nrow(var_data)) {
      row <- var_data[i, ]
      cat(sprintf("- Cut %s: Naive=%.4f, Robust=%.4f, Cluster=%.4f, RobustNoCluster=%.4f\n",
                  row$cut_interval, row$mean_fg_naive_se, 
                  row$mean_fg_robust_se, row$mean_fg_cluster_se, row$mean_fg_robust_no_cluster_se),
          file = report_file, append = TRUE)
    }
    cat("\n", file = report_file, append = TRUE)
  }
  
  # Tie effects
  cat("### 2. Effect of Ties on SE\n\n", file = report_file, append = TRUE)
  
  se_by_ties <- performance_summary %>%
    filter(cut_interval == "none") %>%
    select(variable, tie_method, tie_proportion_target, mean_tie_proportion_actual,
           mean_fg_naive_se, mean_fg_robust_se, mean_fg_cluster_se, mean_fg_robust_no_cluster_se) %>%
    arrange(variable, tie_method, tie_proportion_target)
  
  for(var in unique(se_by_ties$variable)) {
    for(method in unique(se_by_ties$tie_method)) {
      var_method_data <- se_by_ties[se_by_ties$variable == var & se_by_ties$tie_method == method, ]
      if(nrow(var_method_data) > 0) {
        cat(sprintf("**%s variable, %s method:**\n", var, method), file = report_file, append = TRUE)
        
        for(i in 1:nrow(var_method_data)) {
          row <- var_method_data[i, ]
          cat(sprintf("- Ties %.1f%% → %.1f%%: Naive=%.4f, Robust=%.4f, Cluster=%.4f, RobustNoCluster=%.4f\n",
                      100*row$tie_proportion_target, 100*row$mean_tie_proportion_actual,
                      row$mean_fg_naive_se, row$mean_fg_robust_se, row$mean_fg_cluster_se, row$mean_fg_robust_no_cluster_se),
              file = report_file, append = TRUE)
        }
        cat("\n", file = report_file, append = TRUE)
      }
    }
  }
  
  # Coverage performance
  cat("### 3. Coverage Performance (95% CI)\n\n", file = report_file, append = TRUE)
  
  coverage_summary <- performance_summary %>%
    filter(tie_proportion_target == 0, cut_interval == "none") %>%
    select(variable, coverage_crr, coverage_fg_naive, coverage_fg_robust, coverage_fg_cluster, coverage_fg_robust_no_cluster)
  
  for(i in 1:nrow(coverage_summary)) {
    row <- coverage_summary[i, ]
    cat(sprintf("**%s variable:**\n", row$variable), file = report_file, append = TRUE)
    cat(sprintf("- CRR: %.1f%%, FG Naive: %.1f%%, FG Robust: %.1f%%, FG Cluster: %.1f%%, FG RobustNoCluster: %.1f%%\n\n",
                100*row$coverage_crr, 100*row$coverage_fg_naive, 
                100*row$coverage_fg_robust, 100*row$coverage_fg_cluster, 100*row$coverage_fg_robust_no_cluster),
        file = report_file, append = TRUE)
  }
  
  # Best methods
  cat("### 4. Best Performing Methods\n\n", file = report_file, append = TRUE)
  
  best_methods <- performance_summary %>%
    filter(tie_proportion_target == 0, cut_interval == "none") %>%
    select(variable, rmse_crr, rmse_fg_naive, rmse_fg_robust, rmse_fg_cluster, rmse_fg_robust_no_cluster,
           se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_robust, se_ratio_fg_cluster, se_ratio_fg_robust_no_cluster) %>%
    pivot_longer(cols = -variable, names_to = "metric", values_to = "value") %>%
    separate(metric, into = c("measure", "method"), sep = "_", extra = "merge") %>%
    group_by(variable, measure) %>%
    slice_min(abs(value - ifelse(measure == "rmse", 0, 1)), n = 1)
  
  for(var in unique(best_methods$variable)) {
    var_data <- best_methods[best_methods$variable == var, ]
    cat(sprintf("**%s variable:**\n", var), file = report_file, append = TRUE)
    
    best_rmse <- var_data[var_data$measure == "rmse", ]
    best_se <- var_data[var_data$measure == "se_ratio", ]
    
    if(nrow(best_rmse) > 0) {
      cat(sprintf("- Lowest RMSE: %s (%.6f)\n", best_rmse$method, best_rmse$value), 
          file = report_file, append = TRUE)
    }
    if(nrow(best_se) > 0) {
      cat(sprintf("- Best SE calibration: %s (ratio=%.3f)\n", best_se$method, best_se$value), 
          file = report_file, append = TRUE)
    }
    cat("\n", file = report_file, append = TRUE)
  }
}

# 핵심 질문: cluster 없으면 cut에 따라 SE가 달라지는가?
cat("### 5. 핵심 질문: Cluster 없으면 Cut에 따라 SE가 달라지는가?\n\n", file = report_file, append = TRUE)
cat("**이론적 기대:** cluster(id) 없으면 time-split 행들이 독립적으로 처리되어 SE가 달라질 수 있음\n\n", file = report_file, append = TRUE)

robust_no_cluster_analysis <- performance_summary %>%
  filter(tie_proportion_target == 0, tie_method == "breslow") %>%
  select(variable, cut_interval, mean_fg_robust_no_cluster_se) %>%
  arrange(variable, cut_interval)

for(var in unique(robust_no_cluster_analysis$variable)) {
  var_data <- robust_no_cluster_analysis[robust_no_cluster_analysis$variable == var, ]
  cat(sprintf("**%s variable (Robust SE without cluster):**\n", var), file = report_file, append = TRUE)
  
  for(i in 1:nrow(var_data)) {
    row <- var_data[i, ]
    cat(sprintf("- Cut %s: SE=%.4f\n", row$cut_interval, row$mean_fg_robust_no_cluster_se),
        file = report_file, append = TRUE)
  }
  
  # 변동계수 계산
  valid_se <- var_data$mean_fg_robust_no_cluster_se[!is.na(var_data$mean_fg_robust_no_cluster_se)]
  if(length(valid_se) > 1) {
    robust_no_cluster_cv <- sd(valid_se) / mean(valid_se) * 100
    cat(sprintf("→ SE 변동 (CV%%): %.2f%%\n", robust_no_cluster_cv), file = report_file, append = TRUE)
    
    if(robust_no_cluster_cv < 1) {
      cat("✅ 결론: Cluster 없어도 Cut과 무관하게 SE 일치\n", file = report_file, append = TRUE)
    } else {
      cat("❌ 결론: Cluster 없으면 Cut에 따라 SE 변화 발견\n", file = report_file, append = TRUE)
    }
  } else {
    cat("→ SE 변동 계산 불가 (데이터 부족)\n", file = report_file, append = TRUE)
  }
  cat("\n", file = report_file, append = TRUE)
}

cat("## Files Generated\n\n", file = report_file, append = TRUE)
cat("- `all_simulation_results.csv`: Complete simulation data\n", file = report_file, append = TRUE)
cat("- `performance_summary.csv`: Aggregated performance metrics\n", file = report_file, append = TRUE)
cat("- `comprehensive_study_report.md`: This report\n\n", file = report_file, append = TRUE)

cat(sprintf("**Study completed at:** %s\n", Sys.time()), file = report_file, append = TRUE)

# =============================================================================
# FINAL SUMMARY
# =============================================================================

cat("\n=== STUDY COMPLETE ===\n")
cat("Results saved to:", results_dir, "\n")
cat("Total simulations completed:", nrow(final_results), "\n")
cat("Performance summary conditions:", nrow(performance_summary), "\n")
cat("Report file:", report_file, "\n")

if(DEBUG_MODE) {
  cat("\n*** DEBUG MODE: Remember to set DEBUG_MODE = FALSE for production run! ***\n")
}

cat("\nStudy completed at:", format(Sys.time()), "\n")
cat("=== END OF COMPREHENSIVE FINE-GRAY SE STUDY ===\n")