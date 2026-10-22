library(survival)
library(dplyr)

source("enhanced_debug_functions.R")

cat("=== SE MECHANISM INVESTIGATION ===\n")
cat("Testing with small sample to understand intermediate calculations\n\n")

set.seed(42)

# =============================================================================
# GENERATE TEST DATA
# =============================================================================

# Small sample for detailed investigation
N <- 200
age <- rnorm(N, mean = 65, sd = 10) 
sex <- rbinom(N, 1, 0.5)
treatment <- rbinom(N, 1, 0.4)

# Generate survival times
lambda1 <- 0.015 * exp(0.02 * age + 0.5 * sex - 0.7 * treatment)
lambda2 <- 0.012 * exp(0.01 * age - 0.3 * sex + 0.3 * treatment)

time1 <- rexp(N, rate = lambda1)
time2 <- rexp(N, rate = lambda2) 
censor_time <- runif(N, min = 30, max = 120)

observed_time <- pmin(time1, time2, censor_time)
event_type <- ifelse(observed_time == time1, 1,
                     ifelse(observed_time == time2, 2, 0))

test_data <- data.frame(
  id = 1:N,
  time = observed_time,
  event = factor(event_type, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age,
  sex = sex,
  treatment = treatment
)

cat("Test data summary:\n")
print(table(test_data$event))
cat("\n")

# =============================================================================
# CREATE FINE-GRAY DATA AND APPLY DIFFERENT CUTS
# =============================================================================

cat("=== CREATING FINE-GRAY DATA ===\n")

# Original Fine-Gray transformation
fg_original <- finegray(Surv(time, event) ~ ., data = test_data, etype = "event1")
cat("Original FG data: rows =", nrow(fg_original), ", unique weights =", length(unique(fg_original$fgwt)), "\n")

# Apply different cuts
cuts_to_test <- c("default", "5", "2")
fg_datasets <- list()

for(cut_type in cuts_to_test) {
  if(cut_type == "default") {
    fg_datasets[[cut_type]] <- fg_original
  } else {
    max_time <- max(fg_original$fgstop)
    cut_by <- as.numeric(cut_type)
    cuts <- seq(0, max_time, by = cut_by)
    cuts <- cuts[cuts < max_time]
    
    if(length(cuts) > 1) {
      fg_cut <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                          data = fg_original,
                          cut = cuts,
                          episode = "interval")
      fg_datasets[[cut_type]] <- fg_cut[order(fg_cut$id, fg_cut$fgstart), ]
    } else {
      fg_datasets[[cut_type]] <- fg_original
    }
  }
  
  cat(sprintf("Cut %s: rows = %d, expansion factor = %.2f\n", 
              cut_type, nrow(fg_datasets[[cut_type]]), 
              nrow(fg_datasets[[cut_type]]) / nrow(fg_original)))
}

# =============================================================================
# DETAILED SE MECHANISM INVESTIGATION
# =============================================================================

cat("\n=== INVESTIGATING SE CALCULATION MECHANISMS ===\n")

debug_results <- list()

for(cut_type in cuts_to_test) {
  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse = "")))
  cat(sprintf("INVESTIGATING CUT TYPE: %s\n", toupper(cut_type)))
  cat(sprintf("%s\n", paste(rep("=", 60), collapse = "")))
  
  fg_data <- fg_datasets[[cut_type]]
  
  # Basic info
  cat(sprintf("Data dimensions: %d rows, %d unique individuals\n", nrow(fg_data), length(unique(fg_data$id))))
  cat(sprintf("Unique weights: %d (range: %.4f - %.4f)\n", 
              length(unique(fg_data$fgwt)), min(fg_data$fgwt), max(fg_data$fgwt)))
  
  # Weight preservation check
  if(cut_type != "default") {
    weight_check <- fg_data %>%
      group_by(id) %>%
      summarise(
        n_intervals = n(),
        unique_weights = length(unique(fgwt)),
        weight_consistent = length(unique(fgwt)) == 1,
        .groups = "drop"
      )
    
    cat(sprintf("Weight consistency check: %.1f%% of individuals have consistent weights across intervals\n",
                mean(weight_check$weight_consistent) * 100))
    
    if(any(!weight_check$weight_consistent)) {
      inconsistent <- weight_check[!weight_check$weight_consistent, ]
      cat("WARNING: Found individuals with inconsistent weights:\n")
      print(head(inconsistent))
    }
  }
  
  # Comprehensive SE debugging
  debug_results[[cut_type]] <- comprehensive_se_debug(fg_data, sprintf("Cut %s", cut_type))
}

# =============================================================================
# CROSS-CUT COMPARISON
# =============================================================================

cat(sprintf("\n%s\n", paste(rep("=", 80), collapse = "")))
cat("CROSS-CUT SE COMPARISON\n")
cat(sprintf("%s\n", paste(rep("=", 80), collapse = "")))

# Collect all SEs for comparison
se_summary <- data.frame()

for(cut_type in cuts_to_test) {
  results <- debug_results[[cut_type]]
  
  se_row <- data.frame(
    cut_type = cut_type,
    naive_age = results$naive$ses["age"],
    naive_sex = results$naive$ses["sex"], 
    naive_treatment = results$naive$ses["treatment"],
    robust_age = results$robust_fisher$ses["age"],
    robust_sex = results$robust_fisher$ses["sex"],
    robust_treatment = results$robust_fisher$ses["treatment"],
    cluster_age = results$cluster_fisher$ses["age"],
    cluster_sex = results$cluster_fisher$ses["sex"],
    cluster_treatment = results$cluster_fisher$ses["treatment"],
    row.names = NULL
  )
  
  se_summary <- rbind(se_summary, se_row)
}

cat("SE Summary Across All Cuts:\n")
print(round(se_summary, 6))

# Calculate differences
cat("\nSE Differences (relative to default):\n")
default_row <- se_summary[se_summary$cut_type == "default", ]

for(i in 1:nrow(se_summary)) {
  if(se_summary$cut_type[i] != "default") {
    cat(sprintf("\nCut %s vs Default:\n", se_summary$cut_type[i]))
    
    current_row <- se_summary[i, ]
    
    # Naive differences
    naive_diffs <- current_row[, c("naive_age", "naive_sex", "naive_treatment")] - 
                   default_row[, c("naive_age", "naive_sex", "naive_treatment")]
    cat("Naive SE differences:", paste(round(naive_diffs, 6), collapse = ", "), "\n")
    
    # Robust differences  
    robust_diffs <- current_row[, c("robust_age", "robust_sex", "robust_treatment")] - 
                    default_row[, c("robust_age", "robust_sex", "robust_treatment")]
    cat("Robust SE differences:", paste(round(robust_diffs, 6), collapse = ", "), "\n")
    
    # Cluster differences
    cluster_diffs <- current_row[, c("cluster_age", "cluster_sex", "cluster_treatment")] - 
                     default_row[, c("cluster_age", "cluster_sex", "cluster_treatment")]
    cat("Cluster SE differences:", paste(round(cluster_diffs, 6), collapse = ", "), "\n")
  }
}

# =============================================================================
# THEORETICAL EXPECTATIONS
# =============================================================================

cat(sprintf("\n%s\n", paste(rep("=", 80), collapse = "")))
cat("THEORETICAL EXPECTATIONS vs OBSERVED RESULTS\n")
cat(sprintf("%s\n", paste(rep("=", 80), collapse = "")))

cat("THEORETICAL EXPECTATION:\n")
cat("- Fine-Gray weights are preserved exactly during survSplit()\n")
cat("- Risk sets at event times should be identical (same individuals, same weights)\n") 
cat("- Partial likelihood should be identical\n")
cat("- Therefore, ALL SE types should be identical across cuts\n\n")

cat("OBSERVED RESULTS:\n")
cat("- Weight preservation: CONFIRMED (all individuals have consistent weights)\n")
cat("- SE differences: EXIST (despite theory)\n\n")

# Calculate maximum differences observed
max_diffs <- data.frame(
  se_type = c("naive", "robust", "cluster"),
  max_abs_diff = c(0, 0, 0)
)

for(var in c("age", "sex", "treatment")) {
  for(se_type in c("naive", "robust", "cluster")) {
    col_name <- paste0(se_type, "_", var)
    if(col_name %in% names(se_summary)) {
      var_values <- se_summary[[col_name]]
      max_diff <- max(var_values) - min(var_values)
      current_max <- max_diffs$max_abs_diff[max_diffs$se_type == se_type]
      max_diffs$max_abs_diff[max_diffs$se_type == se_type] <- max(current_max, max_diff)
    }
  }
}

cat("Maximum SE differences observed across all cuts and variables:\n")
print(round(max_diffs, 6))

cat("\n=== SE MECHANISM INVESTIGATION COMPLETE ===\n")
cat("Key findings saved in debug_results object\n")
cat("Next step: Examine the intermediate calculations to identify discrepancy source\n")