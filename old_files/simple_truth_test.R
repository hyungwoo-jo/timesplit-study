library(survival)
library(dplyr)

set.seed(123)

# Create large population to establish truth
cat("=== CREATING POPULATION TRUTH ===\n")
N_pop <- 10000

generate_data <- function(n) {
  age <- rnorm(n, mean = 65, sd = 12)
  sex <- rbinom(n, 1, 0.5)
  treatment <- rbinom(n, 1, 0.4)
  
  lambda1 <- 0.015 * exp(0.02 * age + 0.5 * sex - 0.8 * treatment)
  lambda2 <- 0.012 * exp(0.01 * age - 0.3 * sex + 0.2 * treatment)
  
  time1 <- rexp(n, rate = lambda1)
  time2 <- rexp(n, rate = lambda2)
  censor_time <- runif(n, min = 30, max = 150)
  
  observed_time <- pmin(time1, time2, censor_time)
  event_type <- ifelse(observed_time == time1, 1,
                      ifelse(observed_time == time2, 2, 0))
  
  data.frame(
    id = 1:n,
    time = observed_time,
    event = factor(event_type, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
    age = age,
    sex = sex,
    treatment = treatment
  )
}

# Generate large population
population_data <- generate_data(N_pop)

cat("Population events:\n")
print(table(population_data$event))

# Get population truth
fg_truth <- finegray(Surv(time, event) ~ ., 
                    data = population_data, 
                    etype = "event1")

cox_truth <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                  data = fg_truth, 
                  weights = fg_truth$fgwt)

true_coef <- cox_truth$coefficients
cat("\nPopulation TRUE coefficients:\n")
print(true_coef)

# Simulation study
cat("\n=== SIMULATION STUDY ===\n")

n_sim <- 100
sample_size <- 400

results <- data.frame(
  method = character(),
  sim = integer(),
  age_coef = numeric(),
  sex_coef = numeric(),
  treatment_coef = numeric(),
  age_se = numeric(),
  sex_se = numeric(),
  treatment_se = numeric(),
  stringsAsFactors = FALSE
)

successful_sims <- 0

for (i in 1:n_sim) {
  if (i %% 20 == 0) cat("Simulation", i, "\n")
  
  # Generate sample
  sample_data <- generate_data(sample_size)
  
  # Skip if too few events
  if (sum(sample_data$event == "event1") < 20) next
  
  # Method 1: Standard finegray
  tryCatch({
    fg_std <- finegray(Surv(time, event) ~ ., 
                      data = sample_data, 
                      etype = "event1")
    
    cox_std <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                    data = fg_std, 
                    weights = fg_std$fgwt)
    
    se_std <- sqrt(diag(cox_std$var))
    names(se_std) <- names(cox_std$coefficients)
    
    results <- rbind(results, data.frame(
      method = "standard",
      sim = i,
      age_coef = cox_std$coefficients["age"],
      sex_coef = cox_std$coefficients["sex"],
      treatment_coef = cox_std$coefficients["treatment"],
      age_se = se_std["age"],
      sex_se = se_std["sex"],
      treatment_se = se_std["treatment"]
    ))
  }, error = function(e) {})
  
  # Method 2: Fine splitting
  tryCatch({
    fg_temp <- finegray(Surv(time, event) ~ ., 
                       data = sample_data, 
                       etype = "event1")
    
    # Fine splitting by 2 units
    max_time <- max(sample_data$time)
    cuts <- seq(0, max_time, by = 2)
    cuts <- cuts[cuts < max(fg_temp$fgstop)]
    
    if (length(cuts) > 1) {
      fg_fine <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                          data = fg_temp,
                          cut = cuts,
                          episode = "interval")
      
      fg_fine <- fg_fine[order(fg_fine$id, fg_fine$fgstart), ]
      
      cox_fine <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_fine, 
                       weights = fg_fine$fgwt)
      
      se_fine <- sqrt(diag(cox_fine$var))
      names(se_fine) <- names(cox_fine$coefficients)
      
      results <- rbind(results, data.frame(
        method = "fine",
        sim = i,
        age_coef = cox_fine$coefficients["age"],
        sex_coef = cox_fine$coefficients["sex"],
        treatment_coef = cox_fine$coefficients["treatment"],
        age_se = se_fine["age"],
        sex_se = se_fine["sex"],
        treatment_se = se_fine["treatment"]
      ))
      
      successful_sims <- successful_sims + 1
    }
  }, error = function(e) {})
  
  if (successful_sims >= 50) break  # Stop when we have enough
}

# Analyze results
results_std <- results[results$method == "standard", ]
results_fine <- results[results$method == "fine", ]

cat("\nCompleted simulations - Standard:", nrow(results_std), "Fine:", nrow(results_fine), "\n")

if (nrow(results_std) > 10 && nrow(results_fine) > 10) {
  
  cat("\n=== BIAS ANALYSIS ===\n")
  
  # Calculate bias
  bias_std <- c(
    age = mean(results_std$age_coef) - true_coef["age"],
    sex = mean(results_std$sex_coef) - true_coef["sex"],
    treatment = mean(results_std$treatment_coef) - true_coef["treatment"]
  )
  
  bias_fine <- c(
    age = mean(results_fine$age_coef) - true_coef["age"],
    sex = mean(results_fine$sex_coef) - true_coef["sex"],
    treatment = mean(results_fine$treatment_coef) - true_coef["treatment"]
  )
  
  cat("Standard method bias:\n")
  print(bias_std)
  cat("Fine method bias:\n")
  print(bias_fine)
  
  cat("\n=== VARIANCE ANALYSIS ===\n")
  
  # Calculate empirical variance
  var_std <- c(
    age = var(results_std$age_coef),
    sex = var(results_std$sex_coef),
    treatment = var(results_std$treatment_coef)
  )
  
  var_fine <- c(
    age = var(results_fine$age_coef),
    sex = var(results_fine$sex_coef),
    treatment = var(results_fine$treatment_coef)
  )
  
  cat("Standard method variance:\n")
  print(var_std)
  cat("Fine method variance:\n")
  print(var_fine)
  
  cat("\n=== MSE COMPARISON ===\n")
  
  mse_std <- bias_std^2 + var_std
  mse_fine <- bias_fine^2 + var_fine
  
  cat("Standard method MSE:\n")
  print(mse_std)
  cat("Fine method MSE:\n")
  print(mse_fine)
  
  cat("\n=== SE ACCURACY ===\n")
  
  # Actual SD vs Mean reported SE
  actual_sd_std <- c(sd(results_std$age_coef), sd(results_std$sex_coef), sd(results_std$treatment_coef))
  mean_se_std <- c(mean(results_std$age_se), mean(results_std$sex_se), mean(results_std$treatment_se))
  
  actual_sd_fine <- c(sd(results_fine$age_coef), sd(results_fine$sex_coef), sd(results_fine$treatment_coef))
  mean_se_fine <- c(mean(results_fine$age_se), mean(results_fine$sex_se), mean(results_fine$treatment_se))
  
  se_comparison <- data.frame(
    Variable = c("age", "sex", "treatment"),
    Std_Actual_SD = actual_sd_std,
    Std_Mean_SE = mean_se_std,
    Std_SE_Ratio = mean_se_std / actual_sd_std,
    Fine_Actual_SD = actual_sd_fine,
    Fine_Mean_SE = mean_se_fine,
    Fine_SE_Ratio = mean_se_fine / actual_sd_fine
  )
  
  print(se_comparison)
  
  cat("\n=== FINAL VERDICT ===\n")
  
  overall_mse_std <- mean(mse_std)
  overall_mse_fine <- mean(mse_fine)
  
  cat("Overall MSE - Standard:", round(overall_mse_std, 6), "Fine:", round(overall_mse_fine, 6), "\n")
  
  winner <- ifelse(overall_mse_std < overall_mse_fine, "Standard", "Fine")
  cat("WINNER (lower MSE):", winner, "\n")
  
  # SE accuracy (closer to 1 is better)
  se_accuracy_std <- mean(abs(1 - se_comparison$Std_SE_Ratio))
  se_accuracy_fine <- mean(abs(1 - se_comparison$Fine_SE_Ratio))
  
  cat("SE Accuracy - Standard:", round(se_accuracy_std, 4), "Fine:", round(se_accuracy_fine, 4), "\n")
  
  se_winner <- ifelse(se_accuracy_std < se_accuracy_fine, "Standard", "Fine")
  cat("SE WINNER (more accurate):", se_winner, "\n")
  
} else {
  cat("Insufficient successful simulations for comparison\n")
}