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

cat("=== Competing Risk Data Summary ===\n")
print(summary(competing_data))
cat("\nEvent distribution:\n")
table(competing_data$event)
cat("\nEvent rates:\n")
print(prop.table(table(competing_data$event)))

cat("\n=== Standard finegray Analysis (default splitting) ===\n")
fg_standard <- finegray(Surv(time, event) ~ ., 
                       data = competing_data, 
                       etype = "event1")

cat("Standard finegray data rows:", nrow(fg_standard), "\n")
cat("Unique time points in standard:", length(unique(fg_standard$fgstart)), "\n")

cox_standard <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                     data = fg_standard, 
                     weights = fg_standard$fgwt)

cat("\nStandard finegray Cox results:\n")
print(summary(cox_standard))

cat("\n=== Fine-grained finegray Analysis (detailed splitting) ===\n")
event_times <- unique(competing_data$time[competing_data$event > 0])
event_times <- event_times[order(event_times)]

detailed_cuts <- seq(0, max(competing_data$time), by = 5)
all_cuts <- sort(unique(c(detailed_cuts, event_times)))

fg_detailed <- finegray(Surv(time, event) ~ ., 
                       data = competing_data, 
                       etype = "event1")

if (length(all_cuts) > 2) {
  cat("Using manual fine splitting with", length(all_cuts), "cut points\n")
  
  fg_detailed_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                                data = fg_detailed,
                                cut = all_cuts[all_cuts < max(fg_detailed$fgstop)],
                                episode = "interval")
  
  fg_detailed_split <- fg_detailed_split[order(fg_detailed_split$id, fg_detailed_split$fgstart), ]
  
  cat("Detailed finegray data rows:", nrow(fg_detailed_split), "\n")
  cat("Unique time points in detailed:", length(unique(fg_detailed_split$fgstart)), "\n")
  
  cox_detailed <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_detailed_split, 
                       weights = fg_detailed_split$fgwt)
} else {
  cat("Using standard detailed finegray\n")
  cat("Detailed finegray data rows:", nrow(fg_detailed), "\n")
  
  cox_detailed <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                       data = fg_detailed, 
                       weights = fg_detailed$fgwt)
}

cat("\nDetailed finegray Cox results:\n")
print(summary(cox_detailed))

cat("\n=== COMPARISON OF RESULTS ===\n")

cat("\nCoefficients Comparison:\n")
coef_comparison <- data.frame(
  Variable = names(cox_standard$coefficients),
  Standard_Coef = cox_standard$coefficients,
  Detailed_Coef = cox_detailed$coefficients,
  Difference = cox_detailed$coefficients - cox_standard$coefficients
)
print(coef_comparison)

cat("\nStandard Errors Comparison:\n")
se_standard <- sqrt(diag(cox_standard$var))
se_detailed <- sqrt(diag(cox_detailed$var))
names(se_standard) <- names(cox_standard$coefficients)
names(se_detailed) <- names(cox_detailed$coefficients)

se_comparison <- data.frame(
  Variable = names(cox_standard$coefficients),
  Standard_SE = se_standard,
  Detailed_SE = se_detailed,
  SE_Difference = se_detailed - se_standard
)
print(se_comparison)

cat("\nModel Fit Comparison:\n")
cat("Standard model log-likelihood:", cox_standard$loglik[2], "\n")
cat("Detailed model log-likelihood:", cox_detailed$loglik[2], "\n")
cat("Difference:", cox_detailed$loglik[2] - cox_standard$loglik[2], "\n")

cat("\nAIC Comparison:\n")
cat("Standard model AIC:", AIC(cox_standard), "\n")
cat("Detailed model AIC:", AIC(cox_detailed), "\n")

cat("\nWeight summaries:\n")
cat("Standard weights - Min:", min(fg_standard$fgwt), "Max:", max(fg_standard$fgwt), "Mean:", mean(fg_standard$fgwt), "\n")
if (exists("fg_detailed_split")) {
  cat("Detailed weights - Min:", min(fg_detailed_split$fgwt), "Max:", max(fg_detailed_split$fgwt), "Mean:", mean(fg_detailed_split$fgwt), "\n")
} else {
  cat("Detailed weights - Min:", min(fg_detailed$fgwt), "Max:", max(fg_detailed$fgwt), "Mean:", mean(fg_detailed$fgwt), "\n")
}

cat("\n=== CONCLUSION ===\n")
max_coef_diff <- max(abs(coef_comparison$Difference))
max_se_diff <- max(abs(se_comparison$SE_Difference))

cat("Maximum coefficient difference:", max_coef_diff, "\n")
cat("Maximum SE difference:", max_se_diff, "\n")

if (max_coef_diff < 1e-6 && max_se_diff < 1e-6) {
  cat("CONCLUSION: Fine-grained time splitting does NOT significantly change finegray results.\n")
} else {
  cat("CONCLUSION: Fine-grained time splitting DOES change finegray results.\n")
  cat("This suggests that time discretization affects weighted Cox regression in competing risks.\n")
}