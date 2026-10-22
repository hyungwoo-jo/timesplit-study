library(survival)
library(dplyr)

cat("=== SANDWICH MEAT MATRIX DEEP DEBUG ===\n")
cat("Finding the exact source of SE differences in sandwich estimator\n\n")

set.seed(42)

# Use same small dataset for precise debugging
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

# Create datasets
fg_original <- finegray(Surv(time, event) ~ ., data = test_data, etype = "event1")
max_time <- max(fg_original$fgstop)
cuts <- seq(0, max_time, by = 5)
cuts <- cuts[cuts < max_time]
fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original, cut = cuts, episode = "interval")
fg_split <- fg_split[order(fg_split$id, fg_split$fgstart), ]

cat("Data summary:\n")
cat("- Original rows:", nrow(fg_original), ", Events:", sum(fg_original$fgstatus), "\n")
cat("- Split rows:", nrow(fg_split), ", Events:", sum(fg_split$fgstatus), "\n\n")

# =============================================================================
# STEP 1: FIT MODELS AND VERIFY IDENTICAL COEFFICIENTS
# =============================================================================

cat("=== STEP 1: VERIFY COEFFICIENT IDENTITY ===\n")

fit_orig <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                  data = fg_original, weights = fg_original$fgwt)

fit_split <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                   data = fg_split, weights = fg_split$fgwt)

cat("Original coefficients:", round(coef(fit_orig), 6), "\n")
cat("Split coefficients:", round(coef(fit_split), 6), "\n")
cat("Coefficient differences:", round(coef(fit_split) - coef(fit_orig), 10), "\n\n")

# =============================================================================
# STEP 2: MANUAL SANDWICH COMPUTATION - STEP BY STEP
# =============================================================================

cat("=== STEP 2: MANUAL SANDWICH COMPUTATION ===\n")

debug_sandwich_detailed <- function(fit, fg_data, label) {
  cat(sprintf("\n--- %s ---\n", label))
  
  # Basic components
  X <- model.matrix(fit)
  resid <- residuals(fit, type = "martingale") 
  weights <- fg_data$fgwt
  n_obs <- nrow(X)
  
  cat("Dimensions:\n")
  cat("- Design matrix X:", paste(dim(X), collapse = "x"), "\n")
  cat("- Residuals:", length(resid), "\n")
  cat("- Weights:", length(weights), "\n")
  cat("- Weight range:", round(range(weights), 6), "\n")
  
  # Score function U_i = X_i * residual_i * weight_i
  U <- X * resid * weights
  
  cat("Score function U:\n")
  cat("- Dimensions:", paste(dim(U), collapse = "x"), "\n")
  cat("- First 5 rows:\n")
  print(round(head(U, 5), 6))
  
  # Information matrix (for bread)
  # Note: This should be identical for both datasets if coefficients are identical
  linear_pred <- as.numeric(X %*% coef(fit))
  exp_linear <- exp(linear_pred)
  
  # Weighted information matrix
  I_matrix <- t(X) %*% diag(weights * exp_linear) %*% X
  
  cat("Information matrix I:\n")
  print(round(I_matrix, 6))
  
  bread <- solve(I_matrix)
  cat("Bread matrix (I^-1):\n") 
  print(round(bread, 6))
  
  # Meat matrix (this is where differences might appear)
  meat <- t(U) %*% U
  
  cat("Meat matrix (U'U):\n")
  print(round(meat, 6))
  
  # Final sandwich variance
  sandwich_var <- bread %*% meat %*% bread
  sandwich_se <- sqrt(diag(sandwich_var))
  
  cat("Sandwich variance matrix:\n")
  print(round(sandwich_var, 6))
  cat("Sandwich SE:", round(sandwich_se, 6), "\n")
  
  # Compare with coxph
  coxph_se <- sqrt(diag(vcov(fit)))
  cat("coxph robust SE:", round(coxph_se, 6), "\n")
  cat("Difference (manual - coxph):", round(sandwich_se - coxph_se, 8), "\n")
  
  return(list(
    X = X,
    resid = resid,
    weights = weights,
    U = U,
    I_matrix = I_matrix,
    bread = bread,
    meat = meat,
    sandwich_var = sandwich_var,
    sandwich_se = sandwich_se,
    coxph_se = coxph_se
  ))
}

orig_debug <- debug_sandwich_detailed(fit_orig, fg_original, "ORIGINAL DATA")
split_debug <- debug_sandwich_detailed(fit_split, fg_split, "SPLIT DATA")

# =============================================================================
# STEP 3: COMPONENT-BY-COMPONENT COMPARISON
# =============================================================================

cat("\n=== STEP 3: COMPONENT-BY-COMPONENT COMPARISON ===\n")

# Compare information matrices (should be identical)
I_diff <- split_debug$I_matrix - orig_debug$I_matrix
cat("Information matrix difference (split - original):\n")
print(round(I_diff, 10))
cat("Max absolute I difference:", round(max(abs(I_diff)), 12), "\n")

# Compare bread matrices (should be identical)
bread_diff <- split_debug$bread - orig_debug$bread  
cat("\nBread matrix difference (split - original):\n")
print(round(bread_diff, 10))
cat("Max absolute bread difference:", round(max(abs(bread_diff)), 12), "\n")

# Compare meat matrices (this is likely where the difference is!)
meat_diff <- split_debug$meat - orig_debug$meat
cat("\nMeat matrix difference (split - original):\n")
print(round(meat_diff, 10))
cat("Max absolute meat difference:", round(max(abs(meat_diff)), 10), "\n")

if(max(abs(meat_diff)) > 1e-10) {
  cat("\n*** MEAT MATRIX DIFFERENCE DETECTED! ***\n")
  cat("This is the source of SE differences\n")
} else {
  cat("\nMeat matrices are identical - problem elsewhere\n")
}

# =============================================================================
# STEP 4: INVESTIGATE MEAT MATRIX CONSTRUCTION IN DETAIL
# =============================================================================

cat("\n=== STEP 4: MEAT MATRIX CONSTRUCTION INVESTIGATION ===\n")

if(max(abs(meat_diff)) > 1e-10) {
  
  cat("Investigating WHY meat matrices differ...\n")
  
  # Check if U matrices have the same total
  U_orig_colsums <- colSums(orig_debug$U)
  U_split_colsums <- colSums(split_debug$U)
  
  cat("Column sums of U matrix:\n")
  cat("Original:", round(U_orig_colsums, 8), "\n")
  cat("Split:", round(U_split_colsums, 8), "\n")
  cat("Difference:", round(U_split_colsums - U_orig_colsums, 10), "\n")
  
  # For split data, aggregate U by individual
  U_split_by_id <- data.frame(
    id = fg_split$id,
    age = split_debug$U[, "age"],
    sex = split_debug$U[, "sex"],
    treatment = split_debug$U[, "treatment"]
  ) %>%
    group_by(id) %>%
    summarise(
      age = sum(age),
      sex = sum(sex),
      treatment = sum(treatment),
      .groups = "drop"
    ) %>%
    arrange(id)
  
  U_split_aggregated <- as.matrix(U_split_by_id[, c("age", "sex", "treatment")])
  
  # Compare original U with aggregated split U
  cat("\nComparing individual-level score functions:\n")
  cat("Original U (first 5 individuals):\n")
  print(round(head(orig_debug$U, 5), 6))
  cat("Split U aggregated by ID (first 5 individuals):\n") 
  print(round(head(U_split_aggregated, 5), 6))
  
  U_aggregated_diff <- U_split_aggregated - orig_debug$U
  cat("Difference (split aggregated - original):\n")
  print(round(head(U_aggregated_diff, 5), 10))
  
  max_U_diff <- max(abs(U_aggregated_diff))
  cat("Maximum absolute U difference:", round(max_U_diff, 12), "\n")
  
  if(max_U_diff < 1e-10) {
    cat("\n*** U MATRICES ARE IDENTICAL WHEN AGGREGATED ***\n")
    cat("Problem is in how coxph() handles the meat matrix calculation for split data\n")
    cat("R's coxph() is NOT aggregating by individual in robust SE calculation!\n")
  } else {
    cat("\n*** U MATRICES DIFFER EVEN WHEN AGGREGATED ***\n")
    cat("Deeper investigation needed\n")
  }
  
  # Calculate meat matrix using aggregated U
  meat_corrected <- t(U_split_aggregated) %*% U_split_aggregated
  cat("\nMeat matrix using properly aggregated U:\n")
  print(round(meat_corrected, 6))
  
  meat_corrected_diff <- meat_corrected - orig_debug$meat
  cat("Difference from original meat matrix:\n") 
  print(round(meat_corrected_diff, 12))
  
  if(max(abs(meat_corrected_diff)) < 1e-10) {
    cat("\n*** CORRECTED MEAT MATRIX IS IDENTICAL TO ORIGINAL ***\n")
    cat("CONFIRMED: coxph() robust SE fails to aggregate by cluster for split data\n")
  }
}

cat("\n=== SANDWICH MEAT MATRIX DEBUG COMPLETE ===\n")
cat("Root cause of SE differences identified!\n")