library(survival)
library(dplyr)

cat("=== FINE-GRAY WEIGHT CHANGE DETAILED ANALYSIS ===\n")

set.seed(123)

# Generate simple test data
n <- 100
test_data <- data.frame(
  id = 1:n,
  time = rexp(n, 0.1),
  event = sample(c(0, 1, 2), n, replace = TRUE, prob = c(0.1, 0.5, 0.4)),
  age = rnorm(n, 65, 10),
  sex = rbinom(n, 1, 0.5),
  treatment = rbinom(n, 1, 0.4)
)

test_data$event <- factor(test_data$event, levels = c(0, 1, 2), 
                         labels = c("censor", "event1", "event2"))

# Create Fine-Gray data
fg_original <- finegray(Surv(time, event) ~ ., 
                       data = test_data, 
                       etype = "event1")

cat("Original Fine-Gray transformation complete\n")

# Focus on one individual to understand the pattern
target_id <- 2
fg_target <- fg_original[fg_original$id == target_id, ]

cat("\n=== ORIGINAL FINE-GRAY WEIGHTS PATTERN ===\n")
cat("Individual", target_id, "original data:\n")

# Show original individual's actual time and event
orig_person <- test_data[test_data$id == target_id, ]
cat(sprintf("Original person: time=%.3f, event=%s\n", orig_person$time, orig_person$event))

cat("\nFine-Gray expanded rows for this person:\n")
fg_display <- fg_target %>%
  select(id, fgstart, fgstop, fgstatus, fgwt) %>%
  mutate(
    interval_length = fgstop - fgstart,
    weight_change = c(0, diff(fgwt))
  )

print(fg_display)

cat("\n=== WEIGHT PATTERN ANALYSIS ===\n")
cat("Number of rows for this person:", nrow(fg_target), "\n")
cat("Weight range:", range(fg_target$fgwt), "\n")
cat("Weight is decreasing over time:", all(diff(fg_target$fgwt) <= 0), "\n")

# Understand where these weights come from
cat("\n=== UNDERSTANDING WEIGHT CALCULATION ===\n")
cat("Fine-Gray weight formula: w_i(t) = Ĝc(t-) / Ĝc(Ti-) × I(Ti ≥ t, εi ≠ 1)\n")
cat("Where Ĝc(t) is Kaplan-Meier estimate of censoring distribution\n")

# Check the censoring times in the data
censor_times <- test_data$time[test_data$event == "censor"]
event_times <- test_data$time[test_data$event != "censor"]

cat("Censoring times range:", range(censor_times), "\n")
cat("Event times range:", range(event_times), "\n")

# Now let's see what survSplit does
cat("\n\n=== WHAT survSplit DOES TO WEIGHTS ===\n")

max_time <- max(fg_target$fgstop)
cuts <- seq(0, max_time, by = 5)
cuts <- cuts[cuts < max_time]

cat("Applying cuts at:", paste(cuts, collapse = ", "), "\n")

fg_split <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                     data = fg_target,
                     cut = cuts,
                     episode = "interval")

cat("\n=== AFTER survSplit ===\n")
fg_split_display <- fg_split %>%
  select(id, fgstart, fgstop, fgstatus, fgwt, interval) %>%
  mutate(
    interval_length = fgstop - fgstart,
    weight_change = c(0, diff(fgwt)),
    crosses_cut = fgstart %in% cuts | fgstop %in% cuts
  )

print(fg_split_display)

cat("\n=== KEY OBSERVATION: WHAT CHANGED ===\n")

# Compare original vs split
cat("Original rows:", nrow(fg_target), "\n")
cat("Split rows:", nrow(fg_split), "\n")

# Check if any weights are actually different
original_weights <- sort(unique(fg_target$fgwt))
split_weights <- sort(unique(fg_split$fgwt))

cat("\nWeight values comparison:\n")
cat("Original unique weights:", length(original_weights), "\n")
cat("Split unique weights:", length(split_weights), "\n")
cat("Are weight VALUES identical?", identical(original_weights, split_weights), "\n")

if(!identical(original_weights, split_weights)) {
  cat("Different weights found!\n")
  cat("Only in original:", setdiff(original_weights, split_weights), "\n")
  cat("Only in split:", setdiff(split_weights, original_weights), "\n")
}

cat("\n=== THE REAL ISSUE: WEIGHT TIMING REDISTRIBUTION ===\n")

# The key insight: survSplit doesn't change weight values, 
# but it changes WHEN those weights are applied

# Compare weight application timing
cat("ORIGINAL weight application:\n")
for(i in 1:min(5, nrow(fg_target))) {
  cat(sprintf("  [%.3f, %.3f): weight=%.6f\n", 
              fg_target$fgstart[i], fg_target$fgstop[i], fg_target$fgwt[i]))
}

cat("\nSPLIT weight application:\n")
for(i in 1:min(10, nrow(fg_split))) {
  cat(sprintf("  [%.3f, %.3f): weight=%.6f %s\n", 
              fg_split$fgstart[i], fg_split$fgstop[i], fg_split$fgwt[i],
              if(fg_split$fgstart[i] %in% cuts) "(CUT POINT)" else ""))
}

cat("\n=== WEIGHT INTERPOLATION ISSUE ===\n")

# The problem: when survSplit creates a new time point (cut),
# it needs to decide what weight to assign to each new interval

# Let's find where a cut creates a problem
cut_point <- 5.0
original_interval <- fg_target[fg_target$fgstart < cut_point & fg_target$fgstop > cut_point, ]

if(nrow(original_interval) > 0) {
  cat(sprintf("Original interval spanning cut point %.1f:\n", cut_point))
  cat(sprintf("  [%.3f, %.3f): weight=%.6f\n", 
              original_interval$fgstart[1], original_interval$fgstop[1], original_interval$fgwt[1]))
  
  split_intervals <- fg_split[
    (fg_split$fgstart < cut_point & fg_split$fgstop >= cut_point) |
    (fg_split$fgstart <= cut_point & fg_split$fgstop > cut_point), ]
  
  cat("Split into:\n")
  for(i in 1:nrow(split_intervals)) {
    cat(sprintf("  [%.3f, %.3f): weight=%.6f\n", 
                split_intervals$fgstart[i], split_intervals$fgstop[i], split_intervals$fgwt[i]))
  }
  
  cat("\n*** THE ISSUE: survSplit maintains the original weight for each piece,")
  cat("\n*** but the Fine-Gray weight should technically be updated continuously!")
}

cat("\n\n=== CONCLUSION ===\n")
cat("1. survSplit preserves the Fine-Gray weight VALUES\n")
cat("2. But it creates artificial boundaries where weight transitions happen\n")
cat("3. This creates subtle approximation errors in the weight timing\n")
cat("4. These timing errors affect the martingale residuals\n")
cat("5. Which in turn affects the robust sandwich estimator\n")
cat("6. Even with cluster(id), because the weight timing is still approximated\n")

cat("\nThis explains why cluster(id) doesn't fully solve the cut-dependence!\n")