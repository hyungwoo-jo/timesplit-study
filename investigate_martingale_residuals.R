library(survival)
library(dplyr)

cat("=== MARTINGALE RESIDUALS DEEP INVESTIGATION ===\n")
cat("Investigating how time-splitting affects Martingale residuals and SE calculations\n\n")

set.seed(42)

# Use the same data as previous test
N <- 20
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

# Create Fine-Gray data
fg_original <- finegray(Surv(time, event) ~ ., data = test_data, etype = "event1")

# Create split data
max_time <- max(fg_original$fgstop)
cuts <- seq(0, max_time, by = 5)
cuts <- cuts[cuts < max_time]

fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original,
                      cut = cuts,
                      episode = "interval")
fg_split <- fg_split[order(fg_split$id, fg_split$fgstart), ]

cat("Data summary:\n")
cat("- Original FG rows:", nrow(fg_original), "\n")
cat("- Split FG rows:", nrow(fg_split), "\n")
cat("- Events:", sum(fg_original$fgstatus), "\n\n")

# =============================================================================
# STEP 1: FIT MODELS AND EXTRACT RESIDUALS
# =============================================================================

cat("=== STEP 1: FITTING MODELS AND EXTRACTING RESIDUALS ===\n")

# Original data models
fit_orig_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_original, weights = fg_original$fgwt, robust = FALSE)

fit_orig_robust <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                        data = fg_original, weights = fg_original$fgwt)

fit_orig_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                         data = fg_original, weights = fg_original$fgwt)

# Split data models
fit_split_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                        data = fg_split, weights = fg_split$fgwt, robust = FALSE)

fit_split_robust <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                         data = fg_split, weights = fg_split$fgwt)

fit_split_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                          data = fg_split, weights = fg_split$fgwt)

cat("Models fitted successfully\n\n")

# =============================================================================
# STEP 2: COMPARE COEFFICIENTS
# =============================================================================

cat("=== STEP 2: COEFFICIENT COMPARISON ===\n")

coef_comparison <- data.frame(
  variable = c("age", "sex", "treatment"),
  orig_naive = coef(fit_orig_naive),
  split_naive = coef(fit_split_naive),
  orig_robust = coef(fit_orig_robust),
  split_robust = coef(fit_split_robust),
  orig_cluster = coef(fit_orig_cluster),
  split_cluster = coef(fit_split_cluster)
)

cat("Coefficient comparison:\n")
coef_formatted <- coef_comparison
coef_formatted[, -1] <- round(coef_formatted[, -1], 6)
print(coef_formatted)

coef_diffs <- data.frame(
  variable = c("age", "sex", "treatment"),
  naive_diff = coef(fit_split_naive) - coef(fit_orig_naive),
  robust_diff = coef(fit_split_robust) - coef(fit_orig_robust),
  cluster_diff = coef(fit_split_cluster) - coef(fit_orig_cluster)
)

cat("\nCoefficient differences (split - original):\n")
coef_diffs_formatted <- coef_diffs
coef_diffs_formatted[, -1] <- round(coef_diffs_formatted[, -1], 8)
print(coef_diffs_formatted)
cat("\n")

# =============================================================================
# STEP 3: MARTINGALE RESIDUALS ANALYSIS
# =============================================================================

cat("=== STEP 3: MARTINGALE RESIDUALS DETAILED ANALYSIS ===\n")

# Extract Martingale residuals
resid_orig_naive <- residuals(fit_orig_naive, type = "martingale")
resid_split_naive <- residuals(fit_split_naive, type = "martingale")
resid_orig_robust <- residuals(fit_orig_robust, type = "martingale") 
resid_split_robust <- residuals(fit_split_robust, type = "martingale")
resid_orig_cluster <- residuals(fit_orig_cluster, type = "martingale")
resid_split_cluster <- residuals(fit_split_cluster, type = "martingale")

cat("Martingale residuals summary:\n")
cat("Original data:\n")
cat("- Naive model:", length(resid_orig_naive), "residuals, range:", 
    round(range(resid_orig_naive), 4), "\n")
cat("- Robust model:", length(resid_orig_robust), "residuals, range:", 
    round(range(resid_orig_robust), 4), "\n")
cat("- Cluster model:", length(resid_orig_cluster), "residuals, range:", 
    round(range(resid_orig_cluster), 4), "\n")

cat("\nSplit data:\n")
cat("- Naive model:", length(resid_split_naive), "residuals, range:", 
    round(range(resid_split_naive), 4), "\n")
cat("- Robust model:", length(resid_split_robust), "residuals, range:", 
    round(range(resid_split_robust), 4), "\n")
cat("- Cluster model:", length(resid_split_cluster), "residuals, range:", 
    round(range(resid_split_cluster), 4), "\n\n")

# =============================================================================
# STEP 4: RESIDUAL AGGREGATION BY INDIVIDUAL
# =============================================================================

cat("=== STEP 4: RESIDUAL AGGREGATION BY INDIVIDUAL ===\n")

# For split data, aggregate residuals by individual ID
split_residual_summary <- data.frame(
  id = fg_split$id,
  naive_resid = resid_split_naive,
  robust_resid = resid_split_robust,  
  cluster_resid = resid_split_cluster,
  weight = fg_split$fgwt
) %>%
  group_by(id) %>%
  summarise(
    naive_resid_sum = sum(naive_resid),
    robust_resid_sum = sum(robust_resid),
    cluster_resid_sum = sum(cluster_resid),
    naive_resid_weighted = sum(naive_resid * weight),
    robust_resid_weighted = sum(robust_resid * weight),
    cluster_resid_weighted = sum(cluster_resid * weight),
    n_intervals = n(),
    .groups = "drop"
  ) %>%
  arrange(id)

# Original data residuals by ID
orig_residual_summary <- data.frame(
  id = fg_original$id,
  naive_resid = resid_orig_naive,
  robust_resid = resid_orig_robust,
  cluster_resid = resid_orig_cluster
) %>%
  arrange(id)

# Compare aggregated vs original
residual_comparison <- merge(orig_residual_summary, split_residual_summary, by = "id", suffixes = c("_orig", "_split_agg"))

cat("Residual comparison (first 10 individuals):\n")
cat("Column names in residual_comparison:", names(residual_comparison), "\n")
print(head(residual_comparison[, c("id", names(residual_comparison)[2:6])], 10))

# Calculate differences
residual_comparison$naive_diff <- residual_comparison$naive_resid_sum - residual_comparison$naive_resid_orig
residual_comparison$robust_diff <- residual_comparison$robust_resid_sum - residual_comparison$robust_resid_orig
residual_comparison$cluster_diff <- residual_comparison$cluster_resid_sum - residual_comparison$cluster_resid_orig

cat("\nResidual differences (aggregated split - original):\n")
cat("Naive residuals - Max abs diff:", round(max(abs(residual_comparison$naive_diff)), 8), "\n")
cat("Robust residuals - Max abs diff:", round(max(abs(residual_comparison$robust_diff)), 8), "\n") 
cat("Cluster residuals - Max abs diff:", round(max(abs(residual_comparison$cluster_diff)), 8), "\n\n")

# =============================================================================
# STEP 5: MANUAL SANDWICH COMPUTATION
# =============================================================================

cat("=== STEP 5: MANUAL SANDWICH ESTIMATOR COMPUTATION ===\n")

manual_sandwich_comparison <- function(fit_orig, fit_split, fg_orig, fg_split, label) {
  cat(sprintf("\n--- %s ---\n", label))
  
  # Original data sandwich
  X_orig <- model.matrix(fit_orig)
  resid_orig <- residuals(fit_orig, type = "martingale")
  weights_orig <- fg_orig$fgwt
  
  U_orig <- X_orig * resid_orig * weights_orig
  meat_orig <- crossprod(U_orig)
  
  # Split data sandwich
  X_split <- model.matrix(fit_split)
  resid_split <- residuals(fit_split, type = "martingale") 
  weights_split <- fg_split$fgwt
  
  U_split <- X_split * resid_split * weights_split
  
  # Aggregate by individual for split data
  U_split_by_id <- data.frame(
    id = fg_split$id,
    age = U_split[, "age"],
    sex = U_split[, "sex"],
    treatment = U_split[, "treatment"]
  ) %>%
    group_by(id) %>%
    summarise(
      age = sum(age),
      sex = sum(sex), 
      treatment = sum(treatment),
      .groups = "drop"
    ) %>%
    arrange(id)
  
  U_split_agg <- as.matrix(U_split_by_id[, c("age", "sex", "treatment")])
  meat_split_agg <- crossprod(U_split_agg)
  
  # Raw split (no aggregation)
  meat_split_raw <- crossprod(U_split)
  
  cat("Meat matrix comparison:\n")
  cat("Original data meat matrix:\n")
  print(round(meat_orig, 6))
  cat("Split data (aggregated by ID) meat matrix:\n")
  print(round(meat_split_agg, 6))
  cat("Split data (raw, no aggregation) meat matrix:\n")
  print(round(meat_split_raw, 6))
  
  cat("Meat matrix differences:\n")
  cat("Split aggregated - Original:\n")
  print(round(meat_split_agg - meat_orig, 8))
  cat("Split raw - Original:\n") 
  print(round(meat_split_raw - meat_orig, 8))
  
  return(list(
    meat_orig = meat_orig,
    meat_split_agg = meat_split_agg, 
    meat_split_raw = meat_split_raw
  ))
}

# Compare sandwich estimators
robust_sandwich <- manual_sandwich_comparison(fit_orig_robust, fit_split_robust, 
                                            fg_original, fg_split, "ROBUST SANDWICH")

cat("\n=== MARTINGALE RESIDUALS INVESTIGATION COMPLETE ===\n")
cat("Key findings will reveal where the SE differences originate\n")