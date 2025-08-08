library(survival)
library(dplyr)

set.seed(123)

n <- 100
age <- rnorm(n, mean = 60, sd = 20)
sex <- rbinom(n, 1, 0.5)  
treatment <- rbinom(n, 1, 0.4)
baseline_risk <- runif(n, 0.5, 2.0)

lambda <- 0.005 * baseline_risk * exp(0.02 * age + 0.8 * sex - 1.2 * treatment)
time_to_event <- rexp(n, rate = lambda)

censor_time <- runif(n, min = 200, max = 500)
observed_time <- pmin(time_to_event, censor_time)
status <- as.numeric(time_to_event <= censor_time)

original_data <- data.frame(
  id = 1:n,
  time = observed_time,
  status = status,
  age = age,
  sex = sex,
  treatment = treatment,
  baseline_risk = baseline_risk
)

cat("Original data summary:\n")
print(summary(original_data))
cat("\nEvent rate:", mean(original_data$status), "\n")

cox_original <- coxph(Surv(time, status) ~ age + sex + treatment, 
                     data = original_data)

cat("\n=== Standard Cox Regression Results ===\n")
print(summary(cox_original))

split_data <- survSplit(Surv(time, status) ~ ., 
                       data = original_data,
                       cut = seq(0, max(original_data$time), by = 50),
                       episode = "interval")

split_data <- split_data[order(split_data$id, split_data$tstart), ]

cat("\n=== Time-Split Data Structure ===\n")
cat("Original data rows:", nrow(original_data), "\n")
cat("Split data rows:", nrow(split_data), "\n")
cat("First few rows of split data:\n")
print(head(split_data, 10))

cox_split <- coxph(Surv(tstart, time, status) ~ age + sex + treatment, 
                  data = split_data)

cat("\n=== Time-Split Cox Regression Results ===\n")
print(summary(cox_split))

cat("\n=== COMPARISON OF RESULTS ===\n")
cat("\nCoefficients Comparison (common variables):\n")
common_vars <- intersect(names(cox_original$coefficients), names(cox_split$coefficients))
coef_comparison <- data.frame(
  Variable = common_vars,
  Original_Coef = cox_original$coefficients[common_vars],
  Split_Coef = cox_split$coefficients[common_vars],
  Difference = cox_split$coefficients[common_vars] - cox_original$coefficients[common_vars]
)
print(coef_comparison)

cat("\nStandard Errors Comparison (common variables):\n")
orig_se <- sqrt(diag(cox_original$var))
names(orig_se) <- names(cox_original$coefficients)
split_se <- sqrt(diag(cox_split$var))
names(split_se) <- names(cox_split$coefficients)

se_comparison <- data.frame(
  Variable = common_vars,
  Original_SE = orig_se[common_vars],
  Split_SE = split_se[common_vars],
  SE_Difference = split_se[common_vars] - orig_se[common_vars]
)
print(se_comparison)


cat("\nLog-likelihood Comparison:\n")
cat("Original model log-likelihood:", cox_original$loglik[2], "\n")
cat("Split model log-likelihood:", cox_split$loglik[2], "\n")
cat("Difference:", cox_split$loglik[2] - cox_original$loglik[2], "\n")

cat("\nAIC Comparison:\n")
cat("Original model AIC:", AIC(cox_original), "\n")
cat("Split model AIC:", AIC(cox_split), "\n")

cat("\n=== CONCLUSION ===\n")
max_coef_diff <- max(abs(coef_comparison$Difference))
max_se_diff <- max(abs(se_comparison$SE_Difference))

cat("Maximum coefficient difference (common variables):", max_coef_diff, "\n")
cat("Maximum SE difference (common variables):", max_se_diff, "\n")

cat("\n*** Key Point: ***\n")
cat("Both models use identical covariates (age, sex, treatment).\n")
cat("The only difference is the data structure: standard vs time-split.\n")
if (max_coef_diff < 1e-10 && max_se_diff < 1e-10) {
  cat("CONCLUSION: Time-splitting alone does NOT change results.\n")
} else {
  cat("CONCLUSION: There are differences even with identical covariates.\n")
}