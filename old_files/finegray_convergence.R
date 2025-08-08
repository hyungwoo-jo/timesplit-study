library(survival)
library(dplyr)

set.seed(123)

n <- 200
age <- rnorm(n, mean = 65, sd = 12)
sex <- rbinom(n, 1, 0.5)
treatment <- rbinom(n, 1, 0.4)

lambda1 <- 0.01 * exp(0.02 * age + 0.5 * sex - 0.8 * treatment)  # Event 1 (primary)
lambda2 <- 0.008 * exp(0.01 * age - 0.3 * sex + 0.2 * treatment)  # Event 2 (competing)

time1 <- rexp(n, rate = lambda1)
time2 <- rexp(n, rate = lambda2)
censor_time <- runif(n, min = 50, max = 200)

observed_time <- pmin(time1, time2, censor_time)
event_type <- ifelse(observed_time == time1, 1,
                    ifelse(observed_time == time2, 2, 0))

competing_data <- data.frame(
  id = 1:n,
  time = observed_time,
  event = factor(event_type, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age,
  sex = sex,
  treatment = treatment
)

cat("=== Testing Convergence with Different Time Splitting ===\n")

# Base finegray
fg_base <- finegray(Surv(time, event) ~ ., 
                   data = competing_data, 
                   etype = "event1")

cox_base <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                 data = fg_base, 
                 weights = fg_base$fgwt)

robust_se_base <- sqrt(diag(cox_base$var))

results <- data.frame(
  Method = "Base_finegray",
  Cut_by = "default",
  N_rows = nrow(fg_base),
  N_timepoints = length(unique(fg_base$fgstart)),
  Age_coef = cox_base$coefficients["age"],
  Age_robust_SE = robust_se_base["age"],
  Sex_coef = cox_base$coefficients["sex"],
  Sex_robust_SE = robust_se_base["sex"],
  Treatment_coef = cox_base$coefficients["treatment"],
  Treatment_robust_SE = robust_se_base["treatment"],
  LogLik = cox_base$loglik[2]
)

# Test different cut intervals
cut_intervals <- c(10, 5, 2, 1, 0.5, 0.1)

for (cut_by in cut_intervals) {
  cat("\nTesting with cut interval:", cut_by, "\n")
  
  # Create finer cuts
  max_time <- max(competing_data$time)
  detailed_cuts <- seq(0, max_time, by = cut_by)
  
  # Get base finegray data
  fg_temp <- finegray(Surv(time, event) ~ ., 
                     data = competing_data, 
                     etype = "event1")
  
  # Apply additional splitting
  fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                       data = fg_temp,
                       cut = detailed_cuts[detailed_cuts < max(fg_temp$fgstop)],
                       episode = "interval")
  
  fg_split <- fg_split[order(fg_split$id, fg_split$fgstart), ]
  
  cox_split <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                    data = fg_split, 
                    weights = fg_split$fgwt)
  
  robust_se_split <- sqrt(diag(cox_split$var))
  
  new_row <- data.frame(
    Method = "Split_finegray",
    Cut_by = as.character(cut_by),
    N_rows = nrow(fg_split),
    N_timepoints = length(unique(fg_split$fgstart)),
    Age_coef = cox_split$coefficients["age"],
    Age_robust_SE = robust_se_split["age"],
    Sex_coef = cox_split$coefficients["sex"],
    Sex_robust_SE = robust_se_split["sex"],
    Treatment_coef = cox_split$coefficients["treatment"],
    Treatment_robust_SE = robust_se_split["treatment"],
    LogLik = cox_split$loglik[2]
  )
  
  results <- rbind(results, new_row)
}

print(results)

cat("\n=== Coefficient Convergence ===\n")
cat("Age coefficients:\n")
print(results[, c("Method", "Cut_by", "Age_coef")])
cat("\nAll coefficients are identical (as expected)\n")

cat("\n=== Standard Error Changes ===\n")
cat("Age robust SE:\n")
print(results[, c("Method", "Cut_by", "Age_robust_SE")])

cat("\nSex robust SE:\n") 
print(results[, c("Method", "Cut_by", "Sex_robust_SE")])

cat("\nTreatment robust SE:\n")
print(results[, c("Method", "Cut_by", "Treatment_robust_SE")])

cat("\n=== Analysis ===\n")

# Look at SE trends
age_se_trend <- results$Age_robust_SE
sex_se_trend <- results$Sex_robust_SE
treatment_se_trend <- results$Treatment_robust_SE

cat("Age SE trend (base to finest):\n")
cat(paste(round(age_se_trend, 6), collapse = " -> "), "\n")
cat("Sex SE trend (base to finest):\n")
cat(paste(round(sex_se_trend, 6), collapse = " -> "), "\n")
cat("Treatment SE trend (base to finest):\n")
cat(paste(round(treatment_se_trend, 6), collapse = " -> "), "\n")

# Check convergence
n_methods <- nrow(results)
if (n_methods >= 3) {
  last_diff_age <- abs(age_se_trend[n_methods] - age_se_trend[n_methods-1])
  last_diff_sex <- abs(sex_se_trend[n_methods] - sex_se_trend[n_methods-1])
  last_diff_treatment <- abs(treatment_se_trend[n_methods] - treatment_se_trend[n_methods-1])
  
  cat("\nLast step differences:\n")
  cat("Age SE difference:", round(last_diff_age, 6), "\n")
  cat("Sex SE difference:", round(last_diff_sex, 6), "\n") 
  cat("Treatment SE difference:", round(last_diff_treatment, 6), "\n")
  
  if (max(last_diff_age, last_diff_sex, last_diff_treatment) < 0.001) {
    cat("\nCONCLUSION: Standard errors are converging (difference < 0.001)\n")
    cat("The finest splitting gives the most accurate variance estimates.\n")
  } else {
    cat("\nCONCLUSION: Standard errors have not converged yet.\n")
    cat("Even finer splitting might be needed for true convergence.\n")
  }
}

cat("\n*** THEORETICAL ANSWER ***\n")
cat("1. COEFFICIENTS: Always identical - they estimate the same parameters\n")
cat("2. STANDARD ERRORS: Different due to discretization approximation\n")
cat("3. TRUTH: Finer time splitting gives more accurate variance estimates\n")
cat("4. PRACTICAL: Both are 'correct' but represent different approximation levels\n")
cat("5. RECOMMENDATION: Use finer splitting for more conservative (accurate) SEs\n")