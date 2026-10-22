library(survival)
library(dplyr)

# =============================================================================
# ENHANCED DEBUGGING FUNCTIONS FOR SE INVESTIGATION
# =============================================================================

# 1. Fisher Information Matrix 분석
debug_fisher_info <- function(fit, fg_data, label = "") {
  cat(sprintf("\n==== FISHER INFORMATION DEBUG: %s ====\n", label))
  
  # 기본 Fisher Information
  fisher_info <- fit$var
  cat("Fisher Information Matrix (variance-covariance matrix):\n")
  print(round(fisher_info, 6))
  
  # 대각선 원소 (분산들)
  variances <- diag(fisher_info)
  ses <- sqrt(variances)
  cat("\nVariances (diagonal elements):\n")
  print(round(variances, 6))
  cat("\nStandard Errors (sqrt of variances):\n") 
  print(round(ses, 6))
  
  # 상관관계
  cor_matrix <- cov2cor(fisher_info)
  cat("\nCorrelation matrix:\n")
  print(round(cor_matrix, 4))
  
  return(list(
    fisher_info = fisher_info,
    variances = variances,
    ses = ses,
    correlations = cor_matrix
  ))
}

# 2. Robust/Sandwich 추정량 분해
debug_sandwich <- function(fit, fg_data, label = "") {
  cat(sprintf("\n==== SANDWICH ESTIMATOR DEBUG: %s ====\n", label))
  
  # Robust variance를 수동으로 계산해보기
  tryCatch({
    # 모델 매트릭스와 잔차
    X <- model.matrix(fit)
    resids <- residuals(fit, type = "martingale")
    weights <- fg_data$fgwt
    
    cat("Data dimensions:\n")
    cat(sprintf("- Model matrix: %d x %d\n", nrow(X), ncol(X)))
    cat(sprintf("- Residuals: length %d\n", length(resids)))
    cat(sprintf("- Weights: length %d (range: %.4f - %.4f)\n", 
                length(weights), min(weights), max(weights)))
    
    # Score 함수 (U)
    # U_i = X_i * residual_i * weight_i
    U <- X * resids * weights
    cat("\nScore matrix (U) dimensions:", dim(U), "\n")
    cat("Score matrix first few rows:\n")
    print(round(head(U, 3), 4))
    
    # Information matrix (I)
    I_matrix <- crossprod(X * weights * as.numeric(fit$linear.predictors), X)
    cat("\nInformation matrix (I):\n")
    print(round(I_matrix, 6))
    
    # Bread matrix (I^-1)
    bread <- solve(I_matrix)
    cat("\nBread matrix (I^-1):\n") 
    print(round(bread, 6))
    
    # Meat matrix (U'U)  
    meat <- crossprod(U)
    cat("\nMeat matrix (U'U):\n")
    print(round(meat, 6))
    
    # Sandwich: I^-1 * U'U * I^-1
    sandwich_var <- bread %*% meat %*% bread
    cat("\nSandwich variance matrix:\n")
    print(round(sandwich_var, 6))
    
    sandwich_se <- sqrt(diag(sandwich_var))
    cat("\nSandwich SE:\n")
    print(round(sandwich_se, 6))
    
    # 비교
    actual_se <- sqrt(diag(vcov(fit)))
    cat("\nComparison with coxph SE:\n")
    print(data.frame(
      variable = names(sandwich_se),
      manual_se = round(sandwich_se, 6),
      coxph_se = round(actual_se, 6),
      difference = round(sandwich_se - actual_se, 6)
    ))
    
    return(list(
      bread = bread,
      meat = meat,
      sandwich_var = sandwich_var,
      sandwich_se = sandwich_se,
      coxph_se = actual_se
    ))
    
  }, error = function(e) {
    cat("Error in sandwich calculation:", e$message, "\n")
    return(NULL)
  })
}

# 3. Cluster SE 분해
debug_cluster <- function(fit, fg_data, label = "") {
  cat(sprintf("\n==== CLUSTER SE DEBUG: %s ====\n", label))
  
  # Cluster 정보
  cluster_var <- "id"  # cluster variable
  clusters <- fg_data[[cluster_var]]
  n_clusters <- length(unique(clusters))
  
  cat(sprintf("Number of clusters: %d\n", n_clusters))
  cat(sprintf("Total observations: %d\n", nrow(fg_data)))
  cat(sprintf("Average obs per cluster: %.2f\n", nrow(fg_data) / n_clusters))
  
  # Cluster별 관측치 수
  cluster_sizes <- table(clusters)
  cat(sprintf("Cluster size range: %d - %d\n", min(cluster_sizes), max(cluster_sizes)))
  
  # Cluster variance 매뉴얼 계산
  tryCatch({
    X <- model.matrix(fit)
    resids <- residuals(fit, type = "martingale")
    weights <- fg_data$fgwt
    
    # Cluster별로 score function 합계
    cluster_scores <- aggregate(
      X * resids * weights,
      by = list(cluster = clusters),
      FUN = sum
    )
    
    cat("\nCluster scores (first few):\n")
    print(round(head(cluster_scores[, -1], 3), 4))
    
    # Cluster variance calculation
    # V_cluster = (Bread) * sum(U_cluster' * U_cluster) * (Bread)
    
    score_matrix <- as.matrix(cluster_scores[, -1])
    meat_cluster <- crossprod(score_matrix)
    
    # Information matrix
    I_matrix <- crossprod(X * weights * as.numeric(fit$linear.predictors), X)
    bread <- solve(I_matrix)
    
    cluster_var_matrix <- bread %*% meat_cluster %*% bread
    cluster_se <- sqrt(diag(cluster_var_matrix))
    
    cat("\nCluster meat matrix:\n")
    print(round(meat_cluster, 6))
    
    cat("\nCluster variance matrix:\n")
    print(round(cluster_var_matrix, 6))
    
    cat("\nCluster SE (manual):\n")
    print(round(cluster_se, 6))
    
    # 비교
    actual_se <- sqrt(diag(vcov(fit)))
    cat("\nComparison with coxph cluster SE:\n")
    print(data.frame(
      variable = names(cluster_se),
      manual_cluster_se = round(cluster_se, 6),
      coxph_cluster_se = round(actual_se, 6),
      difference = round(cluster_se - actual_se, 6)
    ))
    
    return(list(
      n_clusters = n_clusters,
      cluster_sizes = cluster_sizes,
      meat_cluster = meat_cluster,
      cluster_var_matrix = cluster_var_matrix,
      cluster_se = cluster_se,
      coxph_se = actual_se
    ))
    
  }, error = function(e) {
    cat("Error in cluster calculation:", e$message, "\n")
    return(NULL)
  })
}

# 4. 포괄적 SE 비교 함수
comprehensive_se_debug <- function(fg_data, label = "") {
  cat(sprintf("\n\n========== COMPREHENSIVE SE DEBUG: %s ==========\n", label))
  
  results <- list()
  
  # 1. Naive SE
  cat("\n--- 1. NAIVE SE (robust=FALSE) ---\n")
  fit_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                     data = fg_data, weights = fg_data$fgwt, robust = FALSE)
  results$naive <- debug_fisher_info(fit_naive, fg_data, "Naive")
  
  # 2. Robust SE
  cat("\n--- 2. ROBUST SE (default) ---\n")  
  fit_robust <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment,
                      data = fg_data, weights = fg_data$fgwt)
  results$robust_fisher <- debug_fisher_info(fit_robust, fg_data, "Robust Fisher")
  results$robust_sandwich <- debug_sandwich(fit_robust, fg_data, "Robust Sandwich")
  
  # 3. Cluster SE
  cat("\n--- 3. CLUSTER SE ---\n")
  fit_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + treatment + cluster(id),
                       data = fg_data, weights = fg_data$fgwt)
  results$cluster_fisher <- debug_fisher_info(fit_cluster, fg_data, "Cluster Fisher")
  results$cluster_detail <- debug_cluster(fit_cluster, fg_data, "Cluster Detail")
  
  # 4. 최종 비교 테이블
  cat("\n--- FINAL SE COMPARISON ---\n")
  se_comparison <- data.frame(
    variable = c("age", "sex", "treatment"),
    naive_se = results$naive$ses,
    robust_se = results$robust_fisher$ses,
    cluster_se = results$cluster_fisher$ses
  )
  
  cat("\nSE Comparison Table:\n")
  se_comparison_numeric <- se_comparison
  se_comparison_numeric[, -1] <- round(se_comparison_numeric[, -1], 6)
  print(se_comparison_numeric)
  
  # 차이 분석
  cat("\nDifferences from naive SE:\n")
  diff_table <- data.frame(
    variable = se_comparison$variable,
    robust_diff = se_comparison$robust_se - se_comparison$naive_se,
    cluster_diff = se_comparison$cluster_se - se_comparison$naive_se,
    robust_pct = (se_comparison$robust_se - se_comparison$naive_se) / se_comparison$naive_se * 100,
    cluster_pct = (se_comparison$cluster_se - se_comparison$naive_se) / se_comparison$naive_se * 100
  )
  print(diff_table)
  
  return(results)
}

cat("Enhanced debugging functions loaded successfully!\n")
cat("Available functions:\n")
cat("- debug_fisher_info(): Fisher Information Matrix analysis\n")  
cat("- debug_sandwich(): Robust/Sandwich estimator decomposition\n")
cat("- debug_cluster(): Cluster SE detailed analysis\n")
cat("- comprehensive_se_debug(): Complete SE comparison\n")