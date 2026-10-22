library(survival)
library(dplyr)

cat("=== WEIGHT PRESERVATION DEEP INVESTIGATION ===\n")
cat("Investigating why survSplit() doesn't preserve weights 100%\n\n")

set.seed(42)

# Generate minimal test case
N <- 20  # Very small for detailed inspection
age <- rnorm(N, mean = 65, sd = 5) 
sex <- rbinom(N, 1, 0.5)
treatment <- rbinom(N, 1, 0.4)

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

cat("Test data (N =", N, "):\n")
print(table(test_data$event))
cat("\n")

# =============================================================================
# STEP 1: DETAILED FINE-GRAY WEIGHT ANALYSIS
# =============================================================================

cat("=== STEP 1: ANALYZING FINE-GRAY WEIGHTS ===\n")

fg_original <- finegray(Surv(time, event) ~ ., data = test_data, etype = "event1")

cat("Original Fine-Gray data:\n")
cat("- Total rows:", nrow(fg_original), "\n")
cat("- Unique IDs:", length(unique(fg_original$id)), "\n")
cat("- Unique weights:", length(unique(fg_original$fgwt)), "\n")
cat("- Weight range:", round(min(fg_original$fgwt), 4), "-", round(max(fg_original$fgwt), 4), "\n\n")

# Show weight distribution
weight_summary <- fg_original %>%
  group_by(id) %>%
  summarise(
    weight = first(fgwt),
    fgstart = first(fgstart),
    fgstop = first(fgstop),
    fgstatus = first(fgstatus),
    .groups = "drop"
  ) %>%
  left_join(test_data %>% select(id, event), by = "id") %>%
  arrange(id)

cat("Individual weights (first 10):\n")
print(head(weight_summary, 10))
cat("\n")

# =============================================================================
# STEP 2: SURVPLIT DETAILED ANALYSIS
# =============================================================================

cat("=== STEP 2: DETAILED SURVPLIT ANALYSIS ===\n")

max_time <- max(fg_original$fgstop)
cat("Maximum follow-up time:", round(max_time, 2), "\n")

cut_by <- 5
cuts <- seq(0, max_time, by = cut_by)
cuts <- cuts[cuts < max_time]
cat("Cut points:", paste(round(cuts, 2), collapse = ", "), "\n\n")

# Apply survSplit with detailed tracking
fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original,
                      cut = cuts,
                      episode = "interval")

fg_split <- fg_split[order(fg_split$id, fg_split$fgstart), ]

cat("Split data:\n")
cat("- Total rows:", nrow(fg_split), "\n")
cat("- Expansion factor:", round(nrow(fg_split) / nrow(fg_original), 2), "\n\n")

# =============================================================================
# STEP 3: WEIGHT PRESERVATION DETAILED CHECK
# =============================================================================

cat("=== STEP 3: WEIGHT PRESERVATION DETAILED CHECK ===\n")

# For each individual, check if weights are consistent
weight_analysis <- fg_split %>%
  group_by(id) %>%
  summarise(
    n_intervals = n(),
    unique_weights = length(unique(fgwt)),
    min_weight = min(fgwt),
    max_weight = max(fgwt),
    weight_consistent = length(unique(fgwt)) == 1,
    original_weight = first(fgwt), # This should be the original weight
    .groups = "drop"
  ) %>%
  left_join(weight_summary %>% select(id, weight), by = "id", suffix = c("", "_orig"))

cat("Weight consistency analysis:\n")
print(weight_analysis)
cat("\n")

# Find problematic cases
inconsistent_ids <- weight_analysis$id[!weight_analysis$weight_consistent]
cat("IDs with inconsistent weights:", paste(inconsistent_ids, collapse = ", "), "\n\n")

if(length(inconsistent_ids) > 0) {
  cat("=== PROBLEMATIC CASES DETAILED EXAMINATION ===\n")
  
  for(prob_id in head(inconsistent_ids, 3)) {
    cat(sprintf("\n--- ID %d ---\n", prob_id))
    
    # Original data for this ID
    orig_row <- fg_original[fg_original$id == prob_id, ]
    cat("Original FG row:\n")
    print(orig_row[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "event")])
    
    # Split data for this ID  
    split_rows <- fg_split[fg_split$id == prob_id, ]
    cat("Split FG rows:\n")
    print(split_rows[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "interval")])
    
    # Weight differences
    weight_diff <- max(split_rows$fgwt) - min(split_rows$fgwt)
    cat("Weight difference:", round(weight_diff, 6), "\n")
  }
}

# =============================================================================
# STEP 4: THEORETICAL EXPECTATION vs REALITY
# =============================================================================

cat("\n=== STEP 4: THEORETICAL vs OBSERVED ===\n")

cat("THEORETICAL EXPECTATION:\n")
cat("- survSplit() should preserve all covariates exactly\n")
cat("- Fine-Gray weights (fgwt) are covariates\n") 
cat("- Therefore, fgwt should be identical across all intervals for each individual\n\n")

cat("OBSERVED REALITY:\n")
n_consistent <- sum(weight_analysis$weight_consistent)
n_total <- nrow(weight_analysis)
consistency_pct <- round(n_consistent / n_total * 100, 1)

cat(sprintf("- Weight consistency: %d/%d individuals (%.1f%%)\n", 
            n_consistent, n_total, consistency_pct))
cat(sprintf("- Inconsistent individuals: %d (%.1f%%)\n", 
            n_total - n_consistent, 100 - consistency_pct))

if(consistency_pct < 100) {
  cat("\n*** WEIGHT PRESERVATION VIOLATION CONFIRMED ***\n")
  cat("This explains why SE calculations differ!\n")
} else {
  cat("\nWeight preservation is perfect - issue must be elsewhere\n")
}

# =============================================================================
# STEP 5: MANUAL WEIGHT VERIFICATION
# =============================================================================

cat("\n=== STEP 5: MANUAL WEIGHT VERIFICATION ===\n")

# Try to understand WHY weights change
# Check if it's related to event times, censoring, or competing events

problematic_analysis <- weight_analysis %>%
  filter(!weight_consistent) %>%
  left_join(test_data %>% select(id, time, event), by = "id")

if(nrow(problematic_analysis) > 0) {
  cat("Problematic cases characteristics:\n")
  print(problematic_analysis %>% 
        select(id, event, time, n_intervals, min_weight, max_weight))
  
  # Check if problems are related to specific event types
  problem_by_event <- table(problematic_analysis$event)
  cat("\nProblems by event type:\n")
  print(problem_by_event)
  
  # Check if problems are related to follow-up time
  cat("\nFollow-up time distribution for problematic cases:\n")
  print(summary(problematic_analysis$time))
}

cat("\n=== WEIGHT PRESERVATION INVESTIGATION COMPLETE ===\n")
cat("Next: Investigate how this affects partial likelihood calculation\n")