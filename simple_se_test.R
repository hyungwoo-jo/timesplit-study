library(survival)
library(dplyr)

cat("=== SIMPLE SE COMPARISON TEST ===\n")

set.seed(42)

# Generate small test data
N <- 100
age <- rnorm(N, mean = 65, sd = 10) 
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

cat("Event distribution:", table(test_data$event), "\n")

# Create Fine-Gray data
fg_original <- finegray(Surv(time, event) ~ ., data = test_data, etype = "event1")
cat("Fine-Gray data: rows =", nrow(fg_original), "\n")

# Create split data  
max_time <- max(fg_original$fgstop)
cuts <- seq(0, max_time, by = 5)
cuts <- cuts[cuts < max_time]

fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                      data = fg_original,
                      cut = cuts,
                      episode = "interval")
fg_split <- fg_split[order(fg_split$id, fg_split$fgstart), ]

cat("Split data: rows =", nrow(fg_split), "(expansion factor =", nrow(fg_split)/nrow(fg_original), ")\n")

# Test weight preservation
weight_check <- fg_split %>%
  group_by(id) %>%
  summarise(
    unique_weights = length(unique(fgwt)),
    consistent = length(unique(fgwt)) == 1,
    .groups = "drop"
  )

cat("Weight preservation:", round(mean(weight_check$consistent) * 100, 1), "% consistent\n")

# Compare SE types for both datasets
compare_ses <- function(fg_data, label) {
  cat(sprintf("\n=== %s ===\n", label))
  
  # Naive SE
  fit1 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                data = fg_data, weights = fg_data$fgwt, robust = FALSE)
  naive_se <- sqrt(diag(vcov(fit1)))
  
  # Robust SE
  fit2 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                data = fg_data, weights = fg_data$fgwt)
  robust_se <- sqrt(diag(vcov(fit2)))
  
  # Cluster SE
  fit3 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                data = fg_data, weights = fg_data$fgwt)
  cluster_se <- sqrt(diag(vcov(fit3)))
  
  # Results
  results <- data.frame(
    variable = c("age", "sex", "treatment"),
    naive = naive_se,
    robust = robust_se,
    cluster = cluster_se
  )
  
  results_formatted <- results
  results_formatted[,2:4] <- round(results_formatted[,2:4], 6)
  print(results_formatted)
  return(results)
}

# Compare original vs split
original_se <- compare_ses(fg_original, "ORIGINAL (no split)")
split_se <- compare_ses(fg_split, "SPLIT (5-unit intervals)")

# Calculate differences
cat("\n=== SE DIFFERENCES (Split - Original) ===\n")
diff_results <- data.frame(
  variable = original_se$variable,
  naive_diff = split_se$naive - original_se$naive,
  robust_diff = split_se$robust - original_se$robust,
  cluster_diff = split_se$cluster - original_se$cluster
)

diff_formatted <- diff_results
diff_formatted[,2:4] <- round(diff_formatted[,2:4], 6) 
print(diff_formatted)

# Check if differences are significant
cat("\n=== ANALYSIS ===\n")
max_naive_diff <- max(abs(diff_results$naive_diff))
max_robust_diff <- max(abs(diff_results$robust_diff))
max_cluster_diff <- max(abs(diff_results$cluster_diff))

cat("Maximum absolute differences:\n")
cat("- Naive SE:", round(max_naive_diff, 6), "\n")
cat("- Robust SE:", round(max_robust_diff, 6), "\n")
cat("- Cluster SE:", round(max_cluster_diff, 6), "\n")

if(max_naive_diff > 0.001 | max_robust_diff > 0.001 | max_cluster_diff > 0.001) {
  cat("\n*** SIGNIFICANT SE DIFFERENCES DETECTED ***\n")
  cat("Theory violated: SEs should be identical with perfect weight preservation\n")
} else {
  cat("\nSE differences are negligible (< 0.001)\n")
}

cat("\n=== SIMPLE SE TEST COMPLETE ===\n")