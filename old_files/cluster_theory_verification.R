library(survival)
library(dplyr)

cat("=== CLUSTER SE THEORY VERIFICATION ===\n")

set.seed(123)

# Generate simple test data
n <- 500
test_data <- data.frame(
  id = 1:n,
  time = rexp(n, 0.1),
  event = sample(c(0, 1, 2), n, replace = TRUE, prob = c(0.1, 0.5, 0.4)),
  age = rnorm(n, 65, 10),
  sex = rbinom(n, 1, 0.5),
  treatment = rbinom(n, 1, 0.4)
)

# Convert to factor
test_data$event <- factor(test_data$event, levels = c(0, 1, 2), 
                         labels = c("censor", "event1", "event2"))

# Ensure we have enough events
cat("Event distribution:\n")
print(table(test_data$event))

if(sum(test_data$event == "event1") < 50) {
  cat("WARNING: Too few event1 cases, adjusting...\n")
  test_data$event[sample(which(test_data$event != "event1"), 100)] <- "event1"
}

cat("\nAdjusted event distribution:\n")
print(table(test_data$event))

# =============================================================================
# TEST 1: Fine-Gray weights preservation after survSplit
# =============================================================================

cat("\n\n=== TEST 1: Fine-Gray WEIGHTS PRESERVATION ===\n")

# Original Fine-Gray
fg_original <- finegray(Surv(time, event) ~ ., 
                       data = test_data, 
                       etype = "event1")

cat("Original Fine-Gray data dimensions:", dim(fg_original), "\n")
cat("Original weights range:", range(fg_original$fgwt), "\n")

# Split with different cut intervals
cuts_to_test <- c(10, 5, 2, 1)

for(cut_val in cuts_to_test) {
  cat("\n--- Testing cut =", cut_val, "---\n")
  
  # Apply survSplit to Fine-Gray data
  max_time <- max(fg_original$fgstop)
  cuts <- seq(0, max_time, by = cut_val)
  cuts <- cuts[cuts < max_time]
  
  if(length(cuts) > 1) {
    fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                         data = fg_original,
                         cut = cuts,
                         episode = "interval")
    
    cat("Split Fine-Gray dimensions:", dim(fg_split), "\n")
    cat("Split weights range:", range(fg_split$fgwt), "\n")
    
    # Check if weights are preserved for each individual
    weight_check <- fg_split %>%
      group_by(id) %>%
      summarise(
        n_rows = n(),
        weight_unique = length(unique(fgwt)),
        weight_consistent = all(fgwt == first(fgwt)),
        .groups = "drop"
      )
    
    cat("Weight consistency per individual:\n")
    cat("- All individuals have consistent weights:", all(weight_check$weight_consistent), "\n")
    cat("- Individuals with inconsistent weights:", sum(!weight_check$weight_consistent), "\n")
    
    if(sum(!weight_check$weight_consistent) > 0) {
      cat("Examples of inconsistent weights:\n")
      print(head(weight_check[!weight_check$weight_consistent, ]))
    }
  } else {
    cat("No cuts applied (cut_val too large)\n")
  }
}

# =============================================================================
# CRITICAL INVESTIGATION: Why do Fine-Gray weights change?
# =============================================================================

cat("\n\n=== CRITICAL: WHY DO FINE-GRAY WEIGHTS CHANGE? ===\n")

# Take one specific individual and examine closely
target_id <- 2
fg_target <- fg_original[fg_original$id == target_id, ]

cat("Individual", target_id, "original Fine-Gray data:\n")
print(fg_target[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt")])

# Split with cut = 5
max_time <- max(fg_target$fgstop)
cuts_5 <- seq(0, max_time, by = 5)
cuts_5 <- cuts_5[cuts_5 < max_time]

if(length(cuts_5) > 1) {
  fg_target_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                              data = fg_target,
                              cut = cuts_5,
                              episode = "interval")
  
  cat("\nAfter survSplit (cut=5):\n")
  print(fg_target_split[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "interval")])
  
  cat("\nUnique weights for this individual:\n")
  cat("Original:", unique(fg_target$fgwt), "\n")
  cat("After split:", paste(unique(fg_target_split$fgwt), collapse = ", "), "\n")
  
  # Check if this is the root cause
  cat("\nWeight differences in split data:\n")
  weight_diff <- fg_target_split %>%
    arrange(fgstart) %>%
    mutate(weight_diff = c(0, diff(fgwt)))
  
  print(weight_diff[, c("fgstart", "fgstop", "fgwt", "weight_diff")])
}

# =============================================================================
# TEST 2: Simple Cox model (no weights) cluster effect  
# =============================================================================

cat("\n\n=== TEST 2: SIMPLE COX MODEL CLUSTER EFFECT ===\n")

# Create simple survival data (no competing risks) with enough events
simple_data <- test_data %>%
  mutate(
    simple_event = ifelse(event == "event1", 1, 0),
    simple_time = time
  )

# Keep all data (don't filter censored) to avoid empty data
cat("Simple Cox data - events:", sum(simple_data$simple_event), 
    ", total:", nrow(simple_data), "\n")

# Test one specific cut
cut_val <- 5
cat("\n--- Simple Cox with cut =", cut_val, "---\n")

max_time <- max(simple_data$simple_time)
cuts <- seq(0, max_time, by = cut_val)
cuts <- cuts[cuts < max_time]

if(length(cuts) > 1) {
  simple_split <- survSplit(Surv(simple_time, simple_event) ~ ., 
                           data = simple_data,
                           cut = cuts,
                           episode = "interval")
  
  # Fit models with and without cluster
  tryCatch({
    cox_no_cluster <- coxph(Surv(tstart, simple_time, simple_event) ~ age + sex + treatment,
                           data = simple_split)
    
    cox_with_cluster <- coxph(Surv(tstart, simple_time, simple_event) ~ age + sex + treatment + cluster(id),
                             data = simple_split)
    
    # Compare standard errors
    se_no_cluster <- sqrt(diag(cox_no_cluster$var))
    se_with_cluster <- sqrt(diag(cox_with_cluster$var))
    
    cat("Standard errors comparison:\n")
    comparison_df <- data.frame(
      Variable = names(se_no_cluster),
      No_Cluster = round(se_no_cluster, 6),
      With_Cluster = round(se_with_cluster, 6),
      Ratio = round(se_with_cluster / se_no_cluster, 4)
    )
    print(comparison_df)
    
  }, error = function(e) {
    cat("Error in Cox model fitting:", e$message, "\n")
  })
}

# =============================================================================
# TEST 3: Direct martingale residual calculation
# =============================================================================

cat("\n\n=== TEST 3: MARTINGALE RESIDUALS VERIFICATION ===\n")

# Take a specific example: cut = 5 vs cut = 2
cat("Comparing cut=5 vs cut=2 for Fine-Gray model...\n")

# Fine-Gray with cut = 5
max_time <- max(fg_original$fgstop)
cuts_5 <- seq(0, max_time, by = 5)
cuts_5 <- cuts_5[cuts_5 < max_time]

if(length(cuts_5) > 1) {
  fg_cut5 <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original,
                      cut = cuts_5,
                      episode = "interval")
} else {
  fg_cut5 <- fg_original
}

# Fine-Gray with cut = 2  
cuts_2 <- seq(0, max_time, by = 2)
cuts_2 <- cuts_2[cuts_2 < max_time]

if(length(cuts_2) > 1) {
  fg_cut2 <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original,
                      cut = cuts_2,
                      episode = "interval")
} else {
  fg_cut2 <- fg_original
}

# Fit models
cox_cut5 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                 data = fg_cut5, weights = fg_cut5$fgwt)

cox_cut2 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                 data = fg_cut2, weights = fg_cut2$fgwt)

# Compare coefficients and SEs
cat("\nCoefficient comparison (should be identical):\n")
coef_comparison <- data.frame(
  Variable = names(coef(cox_cut5)),
  Cut_5 = coef(cox_cut5),
  Cut_2 = coef(cox_cut2),
  Difference = coef(cox_cut5) - coef(cox_cut2)
)
print(coef_comparison)

cat("\nStandard error comparison (theory: should be identical with cluster(id)):\n")
se_cut5 <- sqrt(diag(cox_cut5$var))
se_cut2 <- sqrt(diag(cox_cut2$var))

se_comparison <- data.frame(
  Variable = names(se_cut5),
  Cut_5 = se_cut5,
  Cut_2 = se_cut2,
  Ratio = se_cut5 / se_cut2,
  Abs_Diff = abs(se_cut5 - se_cut2)
)
print(se_comparison)

# =============================================================================
# TEST 4: Investigate survSplit behavior in detail
# =============================================================================

cat("\n\n=== TEST 4: DETAILED survSplit INVESTIGATION ===\n")

# Take first 3 subjects and examine in detail
sample_ids <- head(unique(fg_original$id), 3)
fg_sample <- fg_original[fg_original$id %in% sample_ids, ]

cat("Original sample data:\n")
print(fg_sample[, c("id", "fgstart", "fgstop", "fgstatus", "age", "sex", "treatment", "fgwt")])

# Split with cut = 2
cuts_detail <- seq(0, max(fg_sample$fgstop), by = 2)
cuts_detail <- cuts_detail[cuts_detail < max(fg_sample$fgstop)]

if(length(cuts_detail) > 1) {
  fg_split_detail <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                              data = fg_sample,
                              cut = cuts_detail,
                              episode = "interval")
  
  cat("\nAfter survSplit (cut=2):\n")
  print(fg_split_detail[, c("id", "fgstart", "fgstop", "fgstatus", "age", "sex", "treatment", "fgwt", "interval")])
  
  # Check if weights are truly identical
  for(id_val in sample_ids) {
    original_weight <- fg_sample$fgwt[fg_sample$id == id_val][1]
    split_weights <- unique(fg_split_detail$fgwt[fg_split_detail$id == id_val])
    
    cat(sprintf("ID %d - Original weight: %.6f, Split weights: %s\n", 
                id_val, original_weight, paste(sprintf("%.6f", split_weights), collapse = ", ")))
    
    if(length(split_weights) > 1 || abs(split_weights[1] - original_weight) > 1e-10) {
      cat("*** WEIGHT INCONSISTENCY DETECTED ***\n")
    }
  }
}

cat("\n=== VERIFICATION COMPLETE ===\n")
cat("Check results above to understand why cluster(id) SE still varies with cuts.\n")