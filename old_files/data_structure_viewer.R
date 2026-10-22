library(survival)
library(dplyr)

cat("=== DATA STRUCTURE VIEWER: CUT BEFORE vs AFTER ===\n")

set.seed(123)

# =============================================================================
# GENERATE SAMPLE DATA
# =============================================================================

n <- 20  # Smaller for clear viewing
sample_data <- data.frame(
  id = 1:n,
  time = rexp(n, 0.15),  # Shorter times for better examples
  event = sample(c(0, 1, 2), n, replace = TRUE, prob = c(0.3, 0.4, 0.3)),
  age = round(rnorm(n, 65, 8), 1),
  sex = rbinom(n, 1, 0.5),
  treatment = rbinom(n, 1, 0.4)
)

sample_data$event <- factor(sample_data$event, levels = c(0, 1, 2), 
                           labels = c("censor", "event1", "event2"))

cat("=== ORIGINAL SAMPLE DATA (first 20 individuals) ===\n")
print(sample_data)

# =============================================================================
# FINE-GRAY TRANSFORMATION
# =============================================================================

cat("\n\n=== FINE-GRAY TRANSFORMATION (BEFORE CUT) ===\n")

fg_original <- finegray(Surv(time, event) ~ ., 
                       data = sample_data, 
                       etype = "event1")

cat("Fine-Gray dimensions:", dim(fg_original), "\n")
cat("Variables:", names(fg_original), "\n\n")

cat("=== FIRST 50 ROWS OF ORIGINAL FINE-GRAY DATA ===\n")
fg_display <- fg_original %>%
  select(id, fgstart, fgstop, fgstatus, age, sex, treatment, fgwt) %>%
  mutate(
    fgstart = round(fgstart, 3),
    fgstop = round(fgstop, 3),
    fgwt = round(fgwt, 4),
    interval_len = round(fgstop - fgstart, 3)
  )

print(head(fg_display, 50))

if(nrow(fg_display) > 50) {
  cat("\n... (showing first 50 of", nrow(fg_display), "total rows)\n")
}

# =============================================================================
# APPLY CUT = 2
# =============================================================================

cat("\n\n=== AFTER survSplit (CUT = 2) ===\n")

max_time <- max(fg_original$fgstop)
cuts <- seq(0, max_time, by = 2)
cuts <- cuts[cuts < max_time]

cat("Cut points:", paste(round(cuts, 2), collapse = ", "), "\n")
cat("Max time:", round(max_time, 2), "\n\n")

fg_cut <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., 
                   data = fg_original,
                   cut = cuts,
                   episode = "interval")

fg_cut <- fg_cut[order(fg_cut$id, fg_cut$fgstart), ]

cat("Cut Fine-Gray dimensions:", dim(fg_cut), "\n")
cat("Variables:", names(fg_cut), "\n\n")

cat("=== FIRST 100 ROWS OF CUT FINE-GRAY DATA ===\n")
fg_cut_display <- fg_cut %>%
  select(id, fgstart, fgstop, fgstatus, age, sex, treatment, fgwt, interval) %>%
  mutate(
    fgstart = round(fgstart, 3),
    fgstop = round(fgstop, 3),
    fgwt = round(fgwt, 4),
    interval_len = round(fgstop - fgstart, 3)
  )

print(head(fg_cut_display, 100))

if(nrow(fg_cut_display) > 100) {
  cat("\n... (showing first 100 of", nrow(fg_cut_display), "total rows)\n")
}

# =============================================================================
# DETAILED COMPARISON FOR SPECIFIC INDIVIDUALS
# =============================================================================

cat("\n\n=== DETAILED COMPARISON FOR FIRST 5 INDIVIDUALS ===\n")

for(i in 1:15) {
  cat(sprintf("\n--- INDIVIDUAL %d ---\n", i))
  
  # Original person
  orig_person <- sample_data[sample_data$id == i, ]
  cat(sprintf("Original data: time=%.3f, event=%s\n", orig_person$time, orig_person$event))
  
  # Original Fine-Gray
  fg_orig_i <- fg_original[fg_original$id == i, ]
  cat(sprintf("Fine-Gray BEFORE cut (%d rows):\n", nrow(fg_orig_i)))
  
  if(nrow(fg_orig_i) > 0) {
    fg_orig_display <- fg_orig_i %>%
      select(id, fgstart, fgstop, fgstatus, fgwt) %>%
      mutate(
        fgstart = round(fgstart, 3),
        fgstop = round(fgstop, 3),
        fgwt = round(fgwt, 4)
      )
    print(fg_orig_display)
    
    # Cut Fine-Gray
    fg_cut_i <- fg_cut[fg_cut$id == i, ]
    cat(sprintf("\nFine-Gray AFTER cut (%d rows):\n", nrow(fg_cut_i)))
    
    fg_cut_display_i <- fg_cut_i %>%
      select(id, fgstart, fgstop, fgstatus, fgwt, interval) %>%
      mutate(
        fgstart = round(fgstart, 3),
        fgstop = round(fgstop, 3),
        fgwt = round(fgwt, 4)
      )
    print(fg_cut_display_i)
    
    # Weight comparison
    orig_weights <- unique(fg_orig_i$fgwt)
    cut_weights <- unique(fg_cut_i$fgwt)
    
    cat("Weight comparison:\n")
    cat("  Original weights:", paste(round(orig_weights, 4), collapse = ", "), "\n")
    cat("  Cut weights:     ", paste(round(cut_weights, 4), collapse = ", "), "\n")
    
    if(length(orig_weights) == length(cut_weights) && all(round(orig_weights, 6) %in% round(cut_weights, 6))) {
      cat("  ✓ Weights PRESERVED\n")
    } else {
      cat("  ✗ Weights CHANGED\n")
    }
    
    # Row expansion
    cat(sprintf("  Row expansion: %d → %d (%.1fx)\n", nrow(fg_orig_i), nrow(fg_cut_i), nrow(fg_cut_i)/nrow(fg_orig_i)))
    
  } else {
    cat("  No Fine-Gray rows (probably censored early)\n")
  }
  
  cat(paste(rep("-", 60), collapse = ""), "\n")
}

# =============================================================================
# SUMMARY STATISTICS
# =============================================================================

cat("\n\n=== SUMMARY STATISTICS ===\n")

cat("ORIGINAL Fine-Gray data:\n")
cat(sprintf("  - Total rows: %d\n", nrow(fg_original)))
cat(sprintf("  - Unique individuals: %d\n", length(unique(fg_original$id))))
cat(sprintf("  - Unique weights: %d\n", length(unique(fg_original$fgwt))))
cat(sprintf("  - Weight range: %.4f - %.4f\n", min(fg_original$fgwt), max(fg_original$fgwt)))
cat(sprintf("  - Time range: %.3f - %.3f\n", min(fg_original$fgstart), max(fg_original$fgstop)))

cat("\nCUT Fine-Gray data (cut=2):\n")
cat(sprintf("  - Total rows: %d\n", nrow(fg_cut)))
cat(sprintf("  - Unique individuals: %d\n", length(unique(fg_cut$id))))
cat(sprintf("  - Unique weights: %d\n", length(unique(fg_cut$fgwt))))
cat(sprintf("  - Weight range: %.4f - %.4f\n", min(fg_cut$fgwt), max(fg_cut$fgwt)))
cat(sprintf("  - Time range: %.3f - %.3f\n", min(fg_cut$fgstart), max(fg_cut$fgstop)))
cat(sprintf("  - Row expansion factor: %.1fx\n", nrow(fg_cut) / nrow(fg_original)))

cat("\nWeight preservation check:\n")
orig_unique_weights <- sort(unique(round(fg_original$fgwt, 6)))
cut_unique_weights <- sort(unique(round(fg_cut$fgwt, 6)))

if(identical(orig_unique_weights, cut_unique_weights)) {
  cat("  ✓ ALL WEIGHTS PERFECTLY PRESERVED\n")
} else {
  cat("  ✗ SOME WEIGHTS CHANGED\n")
  cat("  Weights only in original:", setdiff(orig_unique_weights, cut_unique_weights), "\n")
  cat("  Weights only in cut:", setdiff(cut_unique_weights, orig_unique_weights), "\n")
}

cat("\n=== DATA STRUCTURE VIEWING COMPLETE ===\n")