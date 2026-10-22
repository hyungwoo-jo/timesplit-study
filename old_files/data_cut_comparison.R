library(survival)
library(dplyr)
library(ggplot2)

cat("=== DATA CUT COMPARISON: BEFORE vs AFTER ===\n")

set.seed(123)

# =============================================================================
# GENERATE SAMPLE DATA
# =============================================================================

n <- 100
sample_data <- data.frame(
  id = 1:n,
  time = rexp(n, 0.1),
  event = sample(c(0, 1, 2), n, replace = TRUE, prob = c(0.2, 0.5, 0.3)),
  age = rnorm(n, 65, 10),
  sex = rbinom(n, 1, 0.5),
  treatment = rbinom(n, 1, 0.4)
)

sample_data$event <- factor(sample_data$event, levels = c(0, 1, 2), 
                           labels = c("censor", "event1", "event2"))

cat("Original data dimensions:", dim(sample_data), "\n")
cat("Event distribution:\n")
print(table(sample_data$event))

# =============================================================================
# STEP 1: ORIGINAL FINE-GRAY DATA
# =============================================================================

cat("\n=== ORIGINAL FINE-GRAY TRANSFORMATION ===\n")

fg_original <- finegray(Surv(time, event) ~ ., 
                       data = sample_data, 
                       etype = "event1")

cat("Original Fine-Gray dimensions:", dim(fg_original), "\n")
cat("Weight range:", range(fg_original$fgwt), "\n")
cat("Unique weights:", length(unique(fg_original$fgwt)), "\n")

# =============================================================================
# STEP 2: CUT FINE-GRAY DATA (MULTIPLE CUT LEVELS)
# =============================================================================

cat("\n=== APPLYING DIFFERENT CUT LEVELS ===\n")

cut_levels <- c(10, 5, 2, 1)
fg_cut_data <- list()

for(cut_val in cut_levels) {
  cat(sprintf("\n--- Cut level: %s ---\n", cut_val))
  
  max_time <- max(fg_original$fgstop)
  cuts <- seq(0, max_time, by = cut_val)
  cuts <- cuts[cuts < max_time]
  
  if(length(cuts) > 1) {
    fg_cut <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                       data = fg_original,
                       cut = cuts,
                       episode = "interval")
    fg_cut <- fg_cut[order(fg_cut$id, fg_cut$fgstart), ]
  } else {
    fg_cut <- fg_original
  }
  
  fg_cut_data[[paste0("cut_", cut_val)]] <- fg_cut
  
  cat("Cut Fine-Gray dimensions:", dim(fg_cut), "\n")
  cat("Weight range:", range(fg_cut$fgwt), "\n")
  cat("Unique weights:", length(unique(fg_cut$fgwt)), "\n")
  cat("Row expansion factor:", round(nrow(fg_cut) / nrow(fg_original), 2), "x\n")
}

# =============================================================================
# STEP 3: DETAILED COMPARISON FOR SPECIFIC INDIVIDUALS
# =============================================================================

cat("\n\n=== DETAILED INDIVIDUAL COMPARISON ===\n")

# Select 3 individuals with different patterns
target_ids <- c(1, 5, 10)

for(target_id in target_ids) {
  cat(sprintf("\n=== INDIVIDUAL %d ANALYSIS ===\n", target_id))
  
  # Original person info
  orig_person <- sample_data[sample_data$id == target_id, ]
  cat(sprintf("Original: time=%.2f, event=%s, age=%.1f, sex=%d, treatment=%d\n", 
              orig_person$time, orig_person$event, orig_person$age, 
              orig_person$sex, orig_person$treatment))
  
  # Original Fine-Gray rows for this person
  fg_orig_person <- fg_original[fg_original$id == target_id, ]
  cat(sprintf("Fine-Gray rows: %d\n", nrow(fg_orig_person)))
  
  if(nrow(fg_orig_person) > 0) {
    cat("Original Fine-Gray structure:\n")
    print(fg_orig_person[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt")])
    
    # Compare with cut versions
    for(cut_val in cut_levels) {
      fg_cut_person <- fg_cut_data[[paste0("cut_", cut_val)]][
        fg_cut_data[[paste0("cut_", cut_val)]]$id == target_id, ]
      
      cat(sprintf("\nAfter cut=%s (rows: %d):\n", cut_val, nrow(fg_cut_person)))
      if(nrow(fg_cut_person) <= 15) {  # Only show if not too many rows
        print(fg_cut_person[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "interval")])
      } else {
        cat("Too many rows, showing first 10 and last 5:\n")
        print(rbind(
          head(fg_cut_person[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "interval")], 10),
          tail(fg_cut_person[, c("id", "fgstart", "fgstop", "fgstatus", "fgwt", "interval")], 5)
        ))
      }
      
      # Weight analysis
      orig_weights <- unique(fg_orig_person$fgwt)
      cut_weights <- unique(fg_cut_person$fgwt)
      
      cat(sprintf("Weight comparison - Original: %d unique, Cut: %d unique\n", 
                  length(orig_weights), length(cut_weights)))
      
      if(identical(sort(orig_weights), sort(cut_weights))) {
        cat("✓ Weight VALUES are identical\n")
      } else {
        cat("✗ Weight VALUES differ!\n")
        cat("Only in original:", setdiff(orig_weights, cut_weights), "\n")
        cat("Only in cut:", setdiff(cut_weights, orig_weights), "\n")
      }
      
      # Time coverage analysis
      orig_total_time <- sum(fg_orig_person$fgstop - fg_orig_person$fgstart)
      cut_total_time <- sum(fg_cut_person$fgstop - fg_cut_person$fgstart)
      
      cat(sprintf("Time coverage - Original: %.2f, Cut: %.2f, Difference: %.6f\n", 
                  orig_total_time, cut_total_time, abs(orig_total_time - cut_total_time)))
    }
  }
  
  cat(paste(rep("-", 80), collapse = ""), "\n")
}

# =============================================================================
# STEP 4: WEIGHT DISTRIBUTION ANALYSIS
# =============================================================================

cat("\n\n=== WEIGHT DISTRIBUTION ANALYSIS ===\n")

# Create weight distribution comparison
weight_comparison <- data.frame()

# Original weights
orig_weights_df <- data.frame(
  cut_level = "original",
  weight = fg_original$fgwt,
  row_count = nrow(fg_original)
)
weight_comparison <- rbind(weight_comparison, orig_weights_df)

# Cut weights
for(cut_val in cut_levels) {
  cut_weights_df <- data.frame(
    cut_level = paste0("cut_", cut_val),
    weight = fg_cut_data[[paste0("cut_", cut_val)]]$fgwt,
    row_count = nrow(fg_cut_data[[paste0("cut_", cut_val)]])
  )
  weight_comparison <- rbind(weight_comparison, cut_weights_df)
}

# Summary statistics
weight_summary <- weight_comparison %>%
  group_by(cut_level) %>%
  summarise(
    n_rows = first(row_count),
    unique_weights = length(unique(weight)),
    min_weight = min(weight),
    max_weight = max(weight),
    mean_weight = mean(weight),
    median_weight = median(weight),
    .groups = "drop"
  )

cat("Weight distribution summary:\n")
print(weight_summary)

# =============================================================================
# STEP 5: VISUALIZATION
# =============================================================================

cat("\n=== CREATING VISUALIZATIONS ===\n")

# 1. Row count expansion
row_expansion_plot <- ggplot(weight_summary, aes(x = cut_level, y = n_rows)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  geom_text(aes(label = n_rows), vjust = -0.5) +
  labs(title = "Row Count by Cut Level",
       subtitle = "How survSplit() expands the data",
       x = "Cut Level", 
       y = "Number of Rows") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("data_cut_row_expansion.png", row_expansion_plot, 
       width = 10, height = 6, dpi = 300)

# 2. Weight distribution
weight_dist_plot <- ggplot(weight_comparison, aes(x = weight, fill = cut_level)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~cut_level, scales = "free_y") +
  labs(title = "Weight Distribution by Cut Level",
       subtitle = "How survSplit() affects weight distributions",
       x = "Fine-Gray Weight", 
       y = "Density") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("data_cut_weight_distribution.png", weight_dist_plot, 
       width = 12, height = 8, dpi = 300)

# 3. Weight vs time relationship for one individual
if(nrow(fg_original[fg_original$id == target_ids[1], ]) > 0) {
  
  # Prepare data for the most interesting individual
  target_id <- target_ids[1]
  
  plot_data <- data.frame()
  
  # Original data
  fg_target_orig <- fg_original[fg_original$id == target_id, ] %>%
    mutate(
      cut_level = "original",
      mid_time = (fgstart + fgstop) / 2,
      interval_length = fgstop - fgstart
    )
  plot_data <- rbind(plot_data, fg_target_orig[, c("cut_level", "fgstart", "fgstop", "fgwt", "mid_time", "interval_length")])
  
  # Cut data
  for(cut_val in c(5, 2)) {  # Just show 2 cut levels for clarity
    fg_target_cut <- fg_cut_data[[paste0("cut_", cut_val)]][
      fg_cut_data[[paste0("cut_", cut_val)]]$id == target_id, ] %>%
      mutate(
        cut_level = paste0("cut_", cut_val),
        mid_time = (fgstart + fgstop) / 2,
        interval_length = fgstop - fgstart
      )
    plot_data <- rbind(plot_data, fg_target_cut[, c("cut_level", "fgstart", "fgstop", "fgwt", "mid_time", "interval_length")])
  }
  
  weight_time_plot <- ggplot(plot_data, aes(x = mid_time, y = fgwt, color = cut_level)) +
    geom_point(aes(size = interval_length), alpha = 0.7) +
    geom_line(alpha = 0.5) +
    facet_wrap(~cut_level, ncol = 1) +
    labs(title = sprintf("Weight vs Time for Individual %d", target_id),
         subtitle = "Point size = interval length",
         x = "Time (midpoint of interval)", 
         y = "Fine-Gray Weight",
         color = "Cut Level",
         size = "Interval Length") +
    theme_minimal()
  
  ggsave("data_cut_weight_time_relationship.png", weight_time_plot, 
         width = 10, height = 8, dpi = 300)
}

# =============================================================================
# STEP 6: SUMMARY REPORT
# =============================================================================

cat("\n\n=== SUMMARY REPORT ===\n")

cat("1. DATA EXPANSION:\n")
cat(sprintf("   - Original Fine-Gray rows: %d\n", nrow(fg_original)))
for(cut_val in cut_levels) {
  expansion_factor <- nrow(fg_cut_data[[paste0("cut_", cut_val)]]) / nrow(fg_original)
  cat(sprintf("   - Cut=%s rows: %d (%.1fx expansion)\n", 
              cut_val, nrow(fg_cut_data[[paste0("cut_", cut_val)]]), expansion_factor))
}

cat("\n2. WEIGHT PRESERVATION:\n")
orig_unique_weights <- length(unique(fg_original$fgwt))
for(cut_val in cut_levels) {
  cut_unique_weights <- length(unique(fg_cut_data[[paste0("cut_", cut_val)]]$fgwt))
  cat(sprintf("   - Cut=%s: %d unique weights (original: %d) - %s\n", 
              cut_val, cut_unique_weights, orig_unique_weights,
              ifelse(cut_unique_weights == orig_unique_weights, "✓ PRESERVED", "✗ CHANGED")))
}

cat("\n3. KEY FINDINGS:\n")
cat("   - survSplit() creates more rows by splitting time intervals\n")
cat("   - Weight VALUES are preserved (same unique weights)\n")
cat("   - Weight TIMING/DISTRIBUTION changes (different intervals get same weights)\n")
cat("   - This explains why cluster(id) doesn't fully solve cut-dependence!\n")

cat("\n4. FILES CREATED:\n")
cat("   - data_cut_row_expansion.png\n")
cat("   - data_cut_weight_distribution.png\n")
cat("   - data_cut_weight_time_relationship.png\n")

cat("\n=== DATA CUT COMPARISON COMPLETE ===\n")