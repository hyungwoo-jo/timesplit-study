library(survival)
library(dplyr)

set.seed(123)

# Step 1: Create LARGE population to establish true parameters
cat("=== CREATING POPULATION TRUTH ===\n")

N_pop <- 50000  # Large population
age_pop <- rnorm(N_pop, mean = 65, sd = 12)
sex_pop <- rbinom(N_pop, 1, 0.5)
treatment_pop <- rbinom(N_pop, 1, 0.4)

# Known hazard parameters (we set these!)
true_age_coef <- 0.02
true_sex_coef <- 0.5  
true_treatment_coef <- -0.8

# Generate competing risks with known parameters
lambda1_pop <- 0.01 * exp(true_age_coef * age_pop + true_sex_coef * sex_pop + true_treatment_coef * treatment_pop)
lambda2_pop <- 0.008 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.2 * treatment_pop)

time1_pop <- rexp(N_pop, rate = lambda1_pop)
time2_pop <- rexp(N_pop, rate = lambda2_pop)
censor_time_pop <- runif(N_pop, min = 50, max = 200)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

population_data <- data.frame(
  id = 1:N_pop,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age_pop,
  sex = sex_pop,
  treatment = treatment_pop
)

cat("Population size:", N_pop, "\n")
cat("Event distribution:\n")
print(table(population_data$event))
cat("Event rates:\n")
print(prop.table(table(population_data$event)))

# Step 2: Get "TRUE" Fine-Gray coefficients from the full population
cat("\n=== CALCULATING POPULATION TRUTH ===\n")

fg_truth <- finegray(Surv(time, event) ~ ., 
                    data = population_data, 
                    etype = "event1")

cox_truth <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                  data = fg_truth, 
                  weights = fg_truth$fgwt)

true_coefficients <- cox_truth$coefficients
true_se <- sqrt(diag(cox_truth$var))

cat("TRUE Population Fine-Gray Coefficients:\n")
cat("Age:", true_coefficients["age"], "\n")
cat("Sex:", true_coefficients["sex"], "\n") 
cat("Treatment:", true_coefficients["treatment"], "\n")
cat("\nCompare with input hazard parameters:\n")
cat("Input Age:", true_age_coef, "vs FG:", true_coefficients["age"], "\n")
cat("Input Sex:", true_sex_coef, "vs FG:", true_coefficients["sex"], "\n")
cat("Input Treatment:", true_treatment_coef, "vs FG:", true_coefficients["treatment"], "\n")

# Step 3: Simulation study
cat("\n=== SIMULATION STUDY ===\n")

n_sim <- 100  # Number of simulations
sample_size <- 500  # Sample size for each simulation

results_standard <- data.frame(
  sim = integer(n_sim),
  age_coef = numeric(n_sim),
  sex_coef = numeric(n_sim),
  treatment_coef = numeric(n_sim),
  age_se = numeric(n_sim),
  sex_se = numeric(n_sim),
  treatment_se = numeric(n_sim)
)

results_fine <- data.frame(
  sim = integer(n_sim),
  age_coef = numeric(n_sim),
  sex_coef = numeric(n_sim),
  treatment_coef = numeric(n_sim),
  age_se = numeric(n_sim),
  sex_se = numeric(n_sim),
  treatment_se = numeric(n_sim)
)

cat("Running", n_sim, "simulations with sample size", sample_size, "\n")

for (i in 1:n_sim) {
  if (i %% 50 == 0) cat("Simulation", i, "of", n_sim, "\n")
  
  # Sample from population
  sample_idx <- sample(1:N_pop, sample_size, replace = FALSE)
  sample_data <- population_data[sample_idx, ]
  
  # Standard finegray
  tryCatch({
    fg_standard <- finegray(Surv(time, event) ~ ., 
                           data = sample_data, 
                           etype = "event1")
    
    cox_standard <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                         data = fg_standard, 
                         weights = fg_standard$fgwt)
    
    se_standard <- sqrt(diag(cox_standard$var))
    
    results_standard[i, ] <- c(
      i,
      cox_standard$coefficients["age"],
      cox_standard$coefficients["sex"], 
      cox_standard$coefficients["treatment"],
      se_standard["age"],
      se_standard["sex"],
      se_standard["treatment"]
    )
  }, error = function(e) {
    results_standard[i, ] <- c(i, rep(NA, 6))
  })
  
  # Fine-grained finegray
  tryCatch({
    fg_temp <- finegray(Surv(time, event) ~ ., 
                       data = sample_data, 
                       etype = "event1")
    
    # Add fine splitting
    max_time <- max(sample_data$time)
    fine_cuts <- seq(0, max_time, by = 1)  # 1 unit intervals
    
    fg_fine <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                        data = fg_temp,
                        cut = fine_cuts[fine_cuts < max(fg_temp$fgstop)],
                        episode = "interval")
    
    fg_fine <- fg_fine[order(fg_fine$id, fg_fine$fgstart), ]
    
    cox_fine <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                     data = fg_fine, 
                     weights = fg_fine$fgwt)
    
    se_fine <- sqrt(diag(cox_fine$var))
    
    results_fine[i, ] <- c(
      i,
      cox_fine$coefficients["age"],
      cox_fine$coefficients["sex"], 
      cox_fine$coefficients["treatment"],
      se_fine["age"],
      se_fine["sex"],
      se_fine["treatment"]
    )
  }, error = function(e) {
    results_fine[i, ] <- c(i, rep(NA, 6))
  })
}

# Remove failed simulations
results_standard <- results_standard[complete.cases(results_standard), ]
results_fine <- results_fine[complete.cases(results_fine), ]

cat("\nSuccessful simulations - Standard:", nrow(results_standard), "Fine:", nrow(results_fine), "\n")

# Step 4: Compare methods
cat("\n=== COMPARISON WITH TRUTH ===\n")

# Bias calculation
bias_standard <- data.frame(
  age = mean(results_standard$age_coef) - true_coefficients["age"],
  sex = mean(results_standard$sex_coef) - true_coefficients["sex"],
  treatment = mean(results_standard$treatment_coef) - true_coefficients["treatment"]
)

bias_fine <- data.frame(
  age = mean(results_fine$age_coef) - true_coefficients["age"],
  sex = mean(results_fine$sex_coef) - true_coefficients["sex"],
  treatment = mean(results_fine$treatment_coef) - true_coefficients["treatment"]
)

# Variance calculation
var_standard <- data.frame(
  age = var(results_standard$age_coef),
  sex = var(results_standard$sex_coef),
  treatment = var(results_standard$treatment_coef)
)

var_fine <- data.frame(
  age = var(results_fine$age_coef),
  sex = var(results_fine$sex_coef),
  treatment = var(results_fine$treatment_coef)
)

# MSE = Bias^2 + Variance
mse_standard <- bias_standard^2 + var_standard
mse_fine <- bias_fine^2 + var_fine

cat("BIAS COMPARISON:\n")
cat("Standard method bias:\n")
print(bias_standard)
cat("Fine method bias:\n")
print(bias_fine)

cat("\nVARIANCE COMPARISON:\n")
cat("Standard method variance:\n")
print(var_standard)
cat("Fine method variance:\n")
print(var_fine)

cat("\nMSE COMPARISON (Bias^2 + Variance):\n")
cat("Standard method MSE:\n")
print(mse_standard)
cat("Fine method MSE:\n")
print(mse_fine)

cat("\nSE ACCURACY (Mean SE vs Actual SD):\n")
cat("Standard - Actual SD vs Mean SE:\n")
actual_sd_standard <- c(sd(results_standard$age_coef), sd(results_standard$sex_coef), sd(results_standard$treatment_coef))
mean_se_standard <- c(mean(results_standard$age_se), mean(results_standard$sex_se), mean(results_standard$treatment_se))
se_accuracy_standard <- data.frame(
  Variable = c("age", "sex", "treatment"),
  Actual_SD = actual_sd_standard,
  Mean_SE = mean_se_standard,
  SE_Ratio = mean_se_standard / actual_sd_standard
)
print(se_accuracy_standard)

cat("\nFine - Actual SD vs Mean SE:\n")
actual_sd_fine <- c(sd(results_fine$age_coef), sd(results_fine$sex_coef), sd(results_fine$treatment_coef))
mean_se_fine <- c(mean(results_fine$age_se), mean(results_fine$sex_se), mean(results_fine$treatment_se))
se_accuracy_fine <- data.frame(
  Variable = c("age", "sex", "treatment"),
  Actual_SD = actual_sd_fine,
  Mean_SE = mean_se_fine,
  SE_Ratio = mean_se_fine / actual_sd_fine
)
print(se_accuracy_fine)

cat("\n=== FINAL VERDICT ===\n")

# Which method has lower MSE?
mse_comparison <- data.frame(
  Variable = c("age", "sex", "treatment"),
  Standard_MSE = c(mse_standard$age, mse_standard$sex, mse_standard$treatment),
  Fine_MSE = c(mse_fine$age, mse_fine$sex, mse_fine$treatment),
  Winner = ifelse(c(mse_standard$age, mse_standard$sex, mse_standard$treatment) < 
                 c(mse_fine$age, mse_fine$sex, mse_fine$treatment), "Standard", "Fine")
)

print(mse_comparison)

# SE accuracy comparison
se_accuracy_comparison <- data.frame(
  Variable = c("age", "sex", "treatment"),
  Standard_SE_Accuracy = abs(1 - se_accuracy_standard$SE_Ratio),
  Fine_SE_Accuracy = abs(1 - se_accuracy_fine$SE_Ratio),
  SE_Winner = ifelse(abs(1 - se_accuracy_standard$SE_Ratio) < abs(1 - se_accuracy_fine$SE_Ratio), "Standard", "Fine")
)

cat("\nSE Accuracy (closer to 1.0 is better):\n")
print(se_accuracy_comparison)

overall_mse_standard <- mean(c(mse_standard$age, mse_standard$sex, mse_standard$treatment))
overall_mse_fine <- mean(c(mse_fine$age, mse_fine$sex, mse_fine$treatment))

cat("\nOVERALL WINNER:\n")
cat("Standard method overall MSE:", overall_mse_standard, "\n")
cat("Fine method overall MSE:", overall_mse_fine, "\n")
cat("Overall winner:", ifelse(overall_mse_standard < overall_mse_fine, "Standard", "Fine"), "method\n")