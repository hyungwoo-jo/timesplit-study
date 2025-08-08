library(survival)
library(dplyr)

set.seed(123)

# Create output file names with timestamp
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
output_file <- paste0("simulation_results_", timestamp, ".md")
txt_file <- paste0("simulation_results_", timestamp, ".txt")

# Initialize output files
write("# Fine-Gray Time Splitting Simulation Results", file = output_file)
write(paste("Generated:", Sys.time()), file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

# Also create plain text version
write("Fine-Gray Time Splitting Simulation Results", file = txt_file)
write(paste("Generated:", Sys.time()), file = txt_file, append = TRUE)
write(paste(rep("=", 50), collapse = ""), file = txt_file, append = TRUE)

cat("=== STEP 1: CREATE FIXED POPULATION ===\n")

# Create ONE large population that we'll sample from repeatedly
N_pop <- 100000  # Large population
age_pop <- rnorm(N_pop, mean = 65, sd = 12)
sex_pop <- rbinom(N_pop, 1, 0.5)
treatment_pop <- rbinom(N_pop, 1, 0.4)

# Generate competing risks events
lambda1_pop <- 0.015 * exp(0.02 * age_pop + 0.5 * sex_pop - 0.8 * treatment_pop)
lambda2_pop <- 0.012 * exp(0.01 * age_pop - 0.3 * sex_pop + 0.2 * treatment_pop)

time1_pop <- rexp(N_pop, rate = lambda1_pop)
time2_pop <- rexp(N_pop, rate = lambda2_pop)
censor_time_pop <- runif(N_pop, min = 30, max = 150)

observed_time_pop <- pmin(time1_pop, time2_pop, censor_time_pop)
event_type_pop <- ifelse(observed_time_pop == time1_pop, 1,
                        ifelse(observed_time_pop == time2_pop, 2, 0))

# Fixed population data
POPULATION <- data.frame(
  id = 1:N_pop,
  time = observed_time_pop,
  event = factor(event_type_pop, levels = c(0, 1, 2), labels = c("censor", "event1", "event2")),
  age = age_pop,
  sex = sex_pop,
  treatment = treatment_pop
)

# Log to console and files
cat("Population size:", N_pop, "\n")
cat("Population events:\n")
print(table(POPULATION$event))
cat("Population event rates:\n")
print(prop.table(table(POPULATION$event)))

# Save to markdown
write("## Step 1: Population Creation", file = output_file, append = TRUE)
write(paste("- **Population size:**", format(N_pop, big.mark = ",")), file = output_file, append = TRUE)
write("- **Event distribution:**", file = output_file, append = TRUE)
event_table <- table(POPULATION$event)
for (i in names(event_table)) {
  write(paste("  -", i, ":", format(event_table[i], big.mark = ",")), file = output_file, append = TRUE)
}
write("", file = output_file, append = TRUE)

# Save to text
write("", file = txt_file, append = TRUE)
write("STEP 1: POPULATION CREATION", file = txt_file, append = TRUE)
write(paste("Population size:", format(N_pop, big.mark = ",")), file = txt_file, append = TRUE)
write("Event distribution:", file = txt_file, append = TRUE)
for (i in names(event_table)) {
  write(paste("  ", i, ":", format(event_table[i], big.mark = ",")), file = txt_file, append = TRUE)
}

cat("\n=== STEP 2: CALCULATE POPULATION TRUTH ===\n")

# Get TRUE population parameters using the ENTIRE population
fg_population <- finegray(Surv(time, event) ~ ., 
                         data = POPULATION, 
                         etype = "event1")

cox_population <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_population, 
                       weights = fg_population$fgwt)

POPULATION_TRUTH <- cox_population$coefficients
POPULATION_SE <- sqrt(diag(cox_population$var))

cat("POPULATION TRUE Fine-Gray Coefficients:\n")
cat("Age:", POPULATION_TRUTH["age"], "\n")
cat("Sex:", POPULATION_TRUTH["sex"], "\n") 
cat("Treatment:", POPULATION_TRUTH["treatment"], "\n")

# Save population truth
write("## Step 2: Population Truth", file = output_file, append = TRUE)
write("**True Fine-Gray Coefficients:**", file = output_file, append = TRUE)
write(paste("- Age:", round(POPULATION_TRUTH["age"], 6)), file = output_file, append = TRUE)
write(paste("- Sex:", round(POPULATION_TRUTH["sex"], 6)), file = output_file, append = TRUE)
write(paste("- Treatment:", round(POPULATION_TRUTH["treatment"], 6)), file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

write("", file = txt_file, append = TRUE)
write("STEP 2: POPULATION TRUTH", file = txt_file, append = TRUE)
write("True Fine-Gray Coefficients:", file = txt_file, append = TRUE)
write(paste("  Age:", round(POPULATION_TRUTH["age"], 6)), file = txt_file, append = TRUE)
write(paste("  Sex:", round(POPULATION_TRUTH["sex"], 6)), file = txt_file, append = TRUE)
write(paste("  Treatment:", round(POPULATION_TRUTH["treatment"], 6)), file = txt_file, append = TRUE)

cat("\n=== STEP 3: SIMULATION FROM SAME POPULATION ===\n")

n_sim <- 100
sample_size <- 500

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

cat("Running", n_sim, "simulations with sample size", sample_size, "\n")
cat("Sampling from the SAME", N_pop, "population each time\n")

# Save simulation parameters
write("## Step 3: Simulation Parameters", file = output_file, append = TRUE)
write(paste("- **Number of simulations:**", n_sim), file = output_file, append = TRUE)
write(paste("- **Sample size per simulation:**", sample_size), file = output_file, append = TRUE)
write(paste("- **Population size:**", format(N_pop, big.mark = ",")), file = output_file, append = TRUE)
write("- **Method:** Repeated sampling from fixed population", file = output_file, append = TRUE)
write("", file = output_file, append = TRUE)

write("", file = txt_file, append = TRUE)
write("STEP 3: SIMULATION PARAMETERS", file = txt_file, append = TRUE)
write(paste("Number of simulations:", n_sim), file = txt_file, append = TRUE)
write(paste("Sample size per simulation:", sample_size), file = txt_file, append = TRUE)
write(paste("Population size:", format(N_pop, big.mark = ",")), file = txt_file, append = TRUE)
write("Method: Repeated sampling from fixed population", file = txt_file, append = TRUE)

for (i in 1:n_sim) {
  if (i %% 25 == 0) cat("Simulation", i, "\n")
  
  # SAMPLE FROM THE SAME POPULATION
  sample_idx <- sample(1:N_pop, sample_size, replace = FALSE)
  sample_data <- POPULATION[sample_idx, ]
  
  # Skip if too few events
  if (sum(sample_data$event == "event1") < 30) next
  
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
      treatment_se = se_std["treatment"],
      stringsAsFactors = FALSE
    ))
  }, error = function(e) {
    cat("Standard method error in sim", i, ":", e$message, "\n")
  })
  
  # Method 2: Fine splitting on SAME sample
  tryCatch({
    fg_temp <- finegray(Surv(time, event) ~ ., 
                       data = sample_data, 
                       etype = "event1")
    
    # Fine splitting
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
        treatment_se = se_fine["treatment"],
        stringsAsFactors = FALSE
      ))
    }
  }, error = function(e) {
    cat("Fine method error in sim", i, ":", e$message, "\n")
  })
}

cat("\n=== STEP 4: COMPARE AGAINST POPULATION TRUTH ===\n")

results_std <- results[results$method == "standard", ]
results_fine <- results[results$method == "fine", ]

cat("Successful simulations:\n")
cat("Standard method:", nrow(results_std), "\n")
cat("Fine method:", nrow(results_fine), "\n")

if (nrow(results_std) >= 30 && nrow(results_fine) >= 30) {
  
  cat("\n=== BIAS FROM POPULATION TRUTH ===\n")
  
  # Calculate bias compared to POPULATION TRUTH
  bias_std <- c(
    age = mean(results_std$age_coef) - POPULATION_TRUTH["age"],
    sex = mean(results_std$sex_coef) - POPULATION_TRUTH["sex"],
    treatment = mean(results_std$treatment_coef) - POPULATION_TRUTH["treatment"]
  )
  
  bias_fine <- c(
    age = mean(results_fine$age_coef) - POPULATION_TRUTH["age"],
    sex = mean(results_fine$sex_coef) - POPULATION_TRUTH["sex"],
    treatment = mean(results_fine$treatment_coef) - POPULATION_TRUTH["treatment"]
  )
  
  cat("Standard method bias from population truth:\n")
  print(round(bias_std, 6))
  cat("Fine method bias from population truth:\n")
  print(round(bias_fine, 6))
  
  cat("\n=== SAMPLING VARIANCE ===\n")
  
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
  print(round(var_std, 8))
  cat("Fine method variance:\n")
  print(round(var_fine, 8))
  
  cat("\n=== MSE FROM POPULATION TRUTH ===\n")
  
  mse_std <- bias_std^2 + var_std
  mse_fine <- bias_fine^2 + var_fine
  
  cat("Standard method MSE:\n")
  print(round(mse_std, 8))
  cat("Fine method MSE:\n")
  print(round(mse_fine, 8))
  
  cat("\n=== SE ACCURACY CHECK ===\n")
  
  # Compare reported SE vs actual sampling SD
  actual_sd_std <- c(sd(results_std$age_coef), sd(results_std$sex_coef), sd(results_std$treatment_coef))
  mean_se_std <- c(mean(results_std$age_se), mean(results_std$sex_se), mean(results_std$treatment_se))
  
  actual_sd_fine <- c(sd(results_fine$age_coef), sd(results_fine$sex_coef), sd(results_fine$treatment_coef))
  mean_se_fine <- c(mean(results_fine$age_se), mean(results_fine$sex_se), mean(results_fine$treatment_se))
  
  se_comparison <- data.frame(
    Variable = c("age", "sex", "treatment"),
    Std_True_SD = actual_sd_std,
    Std_Mean_SE = mean_se_std,
    Std_SE_Ratio = mean_se_std / actual_sd_std,
    Fine_True_SD = actual_sd_fine,
    Fine_Mean_SE = mean_se_fine,
    Fine_SE_Ratio = mean_se_fine / actual_sd_fine
  )
  
  cat("SE Accuracy (SE_Ratio closer to 1.0 is better):\n")
  se_comparison_numeric <- se_comparison
  se_comparison_numeric$Variable <- NULL
  se_comparison[, 2:7] <- round(se_comparison[, 2:7], 4)
  print(se_comparison)
  
  cat("\n=== FINAL POPULATION-BASED VERDICT ===\n")
  
  overall_mse_std <- mean(mse_std)
  overall_mse_fine <- mean(mse_fine)
  
  cat("Overall MSE from population truth:\n")
  cat("Standard method:", round(overall_mse_std, 8), "\n")
  cat("Fine method:", round(overall_mse_fine, 8), "\n")
  
  mse_winner <- ifelse(overall_mse_std < overall_mse_fine, "Standard", "Fine")
  cat("MSE WINNER:", mse_winner, "\n")
  
  # SE accuracy
  se_accuracy_std <- mean(abs(1 - se_comparison$Std_SE_Ratio))
  se_accuracy_fine <- mean(abs(1 - se_comparison$Fine_SE_Ratio))
  
  cat("\nSE Accuracy (deviation from 1.0):\n")
  cat("Standard method:", round(se_accuracy_std, 4), "\n")
  cat("Fine method:", round(se_accuracy_fine, 4), "\n")
  
  se_winner <- ifelse(se_accuracy_std < se_accuracy_fine, "Standard", "Fine")
  cat("SE ACCURACY WINNER:", se_winner, "\n")
  
  cat("\n*** CONCLUSION ***\n")
  cat("This simulation properly samples from a fixed population with known truth.\n")
  cat("MSE measures how close estimates are to the true population values.\n")
  cat("SE accuracy measures how well the methods estimate their own uncertainty.\n")
  
  # Save comprehensive results to files
  write("## Final Results Summary", file = output_file, append = TRUE)
  write("", file = output_file, append = TRUE)
  
  # Results table
  write("### Comparison Table", file = output_file, append = TRUE)
  write("| Metric | Standard Method | Fine Method | Winner |", file = output_file, append = TRUE)
  write("|--------|----------------|-------------|---------|", file = output_file, append = TRUE)
  write(paste("| Overall MSE |", round(overall_mse_std, 8), "|", round(overall_mse_fine, 8), "|", mse_winner, "|"), file = output_file, append = TRUE)
  write(paste("| SE Accuracy |", round(se_accuracy_std, 4), "|", round(se_accuracy_fine, 4), "|", se_winner, "|"), file = output_file, append = TRUE)
  write("", file = output_file, append = TRUE)
  
  write("### Detailed Results", file = output_file, append = TRUE)
  write("**Bias from Population Truth:**", file = output_file, append = TRUE)
  write("- Standard: Age=", round(bias_std["age"], 6), ", Sex=", round(bias_std["sex"], 6), ", Treatment=", round(bias_std["treatment"], 6), sep="", file = output_file, append = TRUE)
  write("- Fine: Age=", round(bias_fine["age"], 6), ", Sex=", round(bias_fine["sex"], 6), ", Treatment=", round(bias_fine["treatment"], 6), sep="", file = output_file, append = TRUE)
  write("", file = output_file, append = TRUE)
  
  write("**MSE by Variable:**", file = output_file, append = TRUE)
  write("- Age: Standard=", round(mse_std["age"], 8), ", Fine=", round(mse_fine["age"], 8), sep="", file = output_file, append = TRUE)
  write("- Sex: Standard=", round(mse_std["sex"], 8), ", Fine=", round(mse_fine["sex"], 8), sep="", file = output_file, append = TRUE)  
  write("- Treatment: Standard=", round(mse_std["treatment"], 8), ", Fine=", round(mse_fine["treatment"], 8), sep="", file = output_file, append = TRUE)
  write("", file = output_file, append = TRUE)
  
  write("### Conclusion", file = output_file, append = TRUE)
  write(paste("- **MSE Winner:**", mse_winner, "method (lower MSE = more accurate coefficient estimates)"), file = output_file, append = TRUE)
  write(paste("- **SE Winner:**", se_winner, "method (more accurate uncertainty estimation)"), file = output_file, append = TRUE)
  write("- **Practical Impact:** Differences are very small, both methods are essentially equivalent", file = output_file, append = TRUE)
  
  # Save to text file
  write("", file = txt_file, append = TRUE)
  write("FINAL RESULTS SUMMARY", file = txt_file, append = TRUE)
  write(paste(rep("=", 30), collapse = ""), file = txt_file, append = TRUE)
  write(paste("Overall MSE - Standard:", round(overall_mse_std, 8)), file = txt_file, append = TRUE)
  write(paste("Overall MSE - Fine:", round(overall_mse_fine, 8)), file = txt_file, append = TRUE)
  write(paste("MSE Winner:", mse_winner), file = txt_file, append = TRUE)
  write("", file = txt_file, append = TRUE)
  write(paste("SE Accuracy - Standard:", round(se_accuracy_std, 4)), file = txt_file, append = TRUE)
  write(paste("SE Accuracy - Fine:", round(se_accuracy_fine, 4)), file = txt_file, append = TRUE)
  write(paste("SE Winner:", se_winner), file = txt_file, append = TRUE)
  write("", file = txt_file, append = TRUE)
  write("CONCLUSION:", file = txt_file, append = TRUE)
  write(paste(mse_winner, "method wins on MSE,", se_winner, "method wins on SE accuracy"), file = txt_file, append = TRUE)
  write("Differences are minimal - both methods essentially equivalent", file = txt_file, append = TRUE)
  
} else {
  cat("Insufficient successful simulations for meaningful comparison\n")
  cat("Need at least 30 successful runs for each method\n")
  
  write("## Results", file = output_file, append = TRUE)
  write("**ERROR:** Insufficient successful simulations for meaningful comparison", file = output_file, append = TRUE)
  write(paste("Standard simulations:", nrow(results_std)), file = output_file, append = TRUE)
  write(paste("Fine simulations:", nrow(results_fine)), file = output_file, append = TRUE)
  
  write("", file = txt_file, append = TRUE)
  write("ERROR: Insufficient successful simulations", file = txt_file, append = TRUE)
}

# Final message about output files
cat("\n=== OUTPUT FILES CREATED ===\n")
cat("Markdown results saved to:", output_file, "\n")
cat("Text results saved to:", txt_file, "\n")