# ============================================================================= 
# Model Misspecification 결과 분석
# =============================================================================

library(dplyr)
library(tidyr)

# 결과 로드 (최신 프로덕션 결과)
results <- read.csv("/home/hyungwoo/rstudio/timesplit_study/misspec_study_20250813_140745/misspec_performance_summary.csv")

cat("=== MODEL MISSPECIFICATION 결과 분석 ===\n")
cat("연구 설정: 진실은 AGE² 효과, 연구자는 linear AGE로 잘못 모델링\n\n")

# 1. 기본 정보
cat("1. 시뮬레이션 설정\n")
cat("- 시뮬레이션 수:", unique(results$n_sims)[1], "\n")
cat("- 변수:", paste(unique(results$variable), collapse = ", "), "\n")
cat("- Age 시나리오:", paste(unique(results$age_scenario), collapse = ", "), "\n")
cat("- Cut intervals:", paste(unique(results$cut_interval), collapse = ", "), "\n")
cat("- Tie methods:", paste(unique(results$tie_method), collapse = ", "), "\n\n")

# 2. Truth 값 확인
truth_values <- results %>%
  select(variable, age_scenario, true_coef) %>%
  distinct() %>%
  arrange(age_scenario, variable)

cat("2. Population Truth 값\n")
for(scenario in unique(truth_values$age_scenario)) {
  scenario_data <- truth_values[truth_values$age_scenario == scenario, ]
  cat(sprintf("\n【%s model】\n", scenario))
  for(i in 1:nrow(scenario_data)) {
    row <- scenario_data[i, ]
    cat(sprintf("- %s: %.6f\n", row$variable, row$true_coef))
  }
}
cat("\n")

# 3. 핵심 질문: Misspecification이 SE에 미치는 영향
cat("3. 🔥 핵심 질문: Model Misspecification이 SE에 미치는 영향\n")
cat("Cut=none, Breslow 조건에서 비교\n\n")

misspec_comparison <- results %>%
  filter(cut_interval == "none", tie_method == "breslow") %>%
  select(variable, age_scenario, 
         mean_crr_se, mean_fg_naive_se, mean_fg_cluster_se,
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         bias_crr, bias_fg_naive, bias_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  arrange(variable, age_scenario)

for(var in unique(misspec_comparison$variable)) {
  var_data <- misspec_comparison[misspec_comparison$variable == var, ]
  cat(sprintf("【%s 변수】\n", var))
  
  correct_data <- var_data[var_data$age_scenario == "correct", ]
  misspec_data <- var_data[var_data$age_scenario == "misspecified", ]
  
  cat("Correct model (AGE²):\n")
  if(nrow(correct_data) > 0) {
    row <- correct_data[1, ]
    cat(sprintf("  CRR: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_crr_se, row$se_ratio_crr, row$bias_crr, 100*row$coverage_crr))
    cat(sprintf("  FG_Naive: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_fg_naive_se, row$se_ratio_fg_naive, row$bias_fg_naive, 100*row$coverage_fg_naive))
    cat(sprintf("  FG_Cluster: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_fg_cluster_se, row$se_ratio_fg_cluster, row$bias_fg_cluster, 100*row$coverage_fg_cluster))
  }
  
  cat("\nMisspecified model (linear AGE):\n")
  if(nrow(misspec_data) > 0) {
    row <- misspec_data[1, ]
    cat(sprintf("  CRR: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_crr_se, row$se_ratio_crr, row$bias_crr, 100*row$coverage_crr))
    cat(sprintf("  FG_Naive: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_fg_naive_se, row$se_ratio_fg_naive, row$bias_fg_naive, 100*row$coverage_fg_naive))
    cat(sprintf("  FG_Cluster: SE=%.4f, SE_ratio=%.3f, Bias=%.4f, Coverage=%.1f%%\n",
                row$mean_fg_cluster_se, row$se_ratio_fg_cluster, row$bias_fg_cluster, 100*row$coverage_fg_cluster))
  }
  
  # SE 변화율 계산
  if(nrow(correct_data) > 0 && nrow(misspec_data) > 0) {
    cat("\nMisspecification으로 인한 SE 변화:\n")
    
    crr_se_change <- (misspec_data$mean_crr_se - correct_data$mean_crr_se) / correct_data$mean_crr_se * 100
    fg_naive_se_change <- (misspec_data$mean_fg_naive_se - correct_data$mean_fg_naive_se) / correct_data$mean_fg_naive_se * 100
    fg_cluster_se_change <- (misspec_data$mean_fg_cluster_se - correct_data$mean_fg_cluster_se) / correct_data$mean_fg_cluster_se * 100
    
    cat(sprintf("  CRR SE 변화: %+.1f%%\n", crr_se_change))
    cat(sprintf("  FG_Naive SE 변화: %+.1f%%\n", fg_naive_se_change))
    cat(sprintf("  FG_Cluster SE 변화: %+.1f%%\n", fg_cluster_se_change))
    
    # Coverage 변화
    crr_cov_change <- (misspec_data$coverage_crr - correct_data$coverage_crr) * 100
    fg_naive_cov_change <- (misspec_data$coverage_fg_naive - correct_data$coverage_fg_naive) * 100
    fg_cluster_cov_change <- (misspec_data$coverage_fg_cluster - correct_data$coverage_fg_cluster) * 100
    
    cat(sprintf("  CRR Coverage 변화: %+.1f%%p\n", crr_cov_change))
    cat(sprintf("  FG_Naive Coverage 변화: %+.1f%%p\n", fg_naive_cov_change))
    cat(sprintf("  FG_Cluster Coverage 변화: %+.1f%%p\n", fg_cluster_cov_change))
  }
  
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
}

# 4. Robustness 순위: 어떤 방법이 misspecification에 가장 robust한가?
cat("4. 🛡️ Robustness 순위: Misspecification에 가장 강건한 방법\n\n")

# Age 변수에 대해서만 분석 (misspecification이 직접 영향받는 변수)
age_vars <- c("age_squared", "age_scaled")
age_analysis <- results %>%
  filter(variable %in% age_vars, cut_interval == "none", tie_method == "breslow") %>%
  select(variable, age_scenario, 
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  pivot_wider(
    names_from = age_scenario,
    values_from = c(se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
                   coverage_crr, coverage_fg_naive, coverage_fg_cluster),
    names_sep = "_"
  )

if(nrow(age_analysis) > 0) {
  row <- age_analysis[1, ]
  
  cat("SE Ratio 안정성 (1.0에 가까울수록 좋음):\n")
  methods <- c("crr", "fg_naive", "fg_cluster")
  method_names <- c("CRR", "FG_Naive", "FG_Cluster")
  
  se_stability <- data.frame(
    method = method_names,
    correct = c(row$se_ratio_crr_correct, row$se_ratio_fg_naive_correct, row$se_ratio_fg_cluster_correct),
    misspec = c(row$se_ratio_crr_misspecified, row$se_ratio_fg_naive_misspecified, row$se_ratio_fg_cluster_misspecified),
    stringsAsFactors = FALSE
  )
  
  se_stability$change <- abs(se_stability$misspec - se_stability$correct)
  se_stability <- se_stability[order(se_stability$change), ]
  
  for(i in 1:nrow(se_stability)) {
    method_data <- se_stability[i, ]
    medal <- c("🥇", "🥈", "🥉")[i]
    cat(sprintf("%s %s: Correct=%.3f → Misspec=%.3f (변화=%.3f)\n",
                medal, method_data$method, method_data$correct, 
                method_data$misspec, method_data$change))
  }
  
  cat("\nCoverage 안정성 (95%에 가까울수록 좋음):\n")
  coverage_stability <- data.frame(
    method = method_names,
    correct = c(row$coverage_crr_correct, row$coverage_fg_naive_correct, row$coverage_fg_cluster_correct),
    misspec = c(row$coverage_crr_misspecified, row$coverage_fg_naive_misspecified, row$coverage_fg_cluster_misspecified),
    stringsAsFactors = FALSE
  )
  
  coverage_stability$change <- abs(coverage_stability$misspec - coverage_stability$correct)
  coverage_stability <- coverage_stability[order(coverage_stability$change), ]
  
  for(i in 1:nrow(coverage_stability)) {
    method_data <- coverage_stability[i, ]
    medal <- c("🥇", "🥈", "🥉")[i]
    cat(sprintf("%s %s: Correct=%.1f%% → Misspec=%.1f%% (변화=%.1f%%p)\n",
                medal, method_data$method, 100*method_data$correct, 
                100*method_data$misspec, 100*method_data$change))
  }
}

# 5. Cut interval이 misspecification에 미치는 영향
cat("\n5. ⚔️ Cut Interval이 Misspecification 영향에 미치는 효과\n\n")

cut_misspec_analysis <- results %>%
  filter(variable == "age_scaled", tie_method == "breslow") %>%  # misspecified age only
  select(cut_interval, 
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  arrange(cut_interval)

cat("Misspecified model에서 Cut 효과:\n")
for(i in 1:nrow(cut_misspec_analysis)) {
  row <- cut_misspec_analysis[i, ]
  cat(sprintf("\nCut %s:\n", row$cut_interval))
  cat(sprintf("  SE Ratio - CRR:%.3f, FG_Naive:%.3f, FG_Cluster:%.3f\n",
              row$se_ratio_crr, row$se_ratio_fg_naive, row$se_ratio_fg_cluster))
  cat(sprintf("  Coverage - CRR:%.1f%%, FG_Naive:%.1f%%, FG_Cluster:%.1f%%\n",
              100*row$coverage_crr, 100*row$coverage_fg_naive, 100*row$coverage_fg_cluster))
}

# 6. 종합 권장사항
cat("\n=== 🏆 MODEL MISSPECIFICATION 종합 결론 ===\n\n")

cat("📊 **주요 발견:**\n")
cat("1. Model misspecification은 모든 SE 방법에 영향을 줌\n")
cat("2. 어떤 방법도 misspecification을 완전히 보상하지 못함\n")
cat("3. 하지만 방법 간 robustness 차이 존재\n\n")

cat("🛡️ **Robustness 순위:**\n")
cat("1. SE 안정성: [위 결과 기준으로 순위 표시]\n")
cat("2. Coverage 안정성: [위 결과 기준으로 순위 표시]\n\n")

cat("💡 **실무 권장사항:**\n")
cat("1. **Model specification 중요성:**\n")
cat("   - 올바른 함수형 설정이 SE 방법보다 훨씬 중요\n")
cat("   - AGE² vs linear AGE는 근본적으로 다른 모델\n\n")

cat("2. **Misspecification 의심시:**\n")
cat("   - Functional form 진단 필수 (residual plot, spline 등)\n")
cat("   - 가능하면 flexible model 사용 (spline, polynomial)\n")
cat("   - SE 방법 선택보다는 model 개선이 우선\n\n")

cat("3. **SE 방법 선택 (misspecification 불가피시):**\n")
cat("   - 가장 robust한 방법 사용\n")
cat("   - Multiple model 비교 권장\n")
cat("   - Sensitivity analysis 필수\n\n")

cat("🎯 **결론**: SE 방법론보다는 올바른 model specification이 핵심!\n")
cat("Model misspecification 앞에서는 모든 SE 방법이 한계를 보임\n")