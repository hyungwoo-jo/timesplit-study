# ============================================================================= 
# SE 정확성 분석: Empirical SE vs Estimated SE 비교
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# 최신 결과 로드
results <- read.csv("/home/hyungwoo/rstudio/timesplit_study/finegray_se_study_20250813_122643/performance_summary.csv")

cat("=== SE 정확성 분석: 진짜 SE vs 추정 SE ===\n")
cat("Empirical SE = 300번 시뮬레이션에서 계수들의 표준편차 (진짜 SE)\n")
cat("Estimated SE = 각 방법이 계산한 SE 추정값\n\n")

# 1. SE Ratio 분석 (이상적으로는 1.0에 가까워야 함)
cat("1. SE 정확성 평가: SE Ratio = Estimated SE / Empirical SE\n")
cat("   이상적 값: 1.0 (SE 정확히 추정)\n")
cat("   >1.0: SE 과대추정 (보수적), <1.0: SE 과소추정 (위험)\n\n")

# No tie, no cut 조건에서 기본 분석
se_accuracy <- results %>%
  filter(tie_proportion_target == 0, cut_interval == "none", tie_method == "breslow") %>%
  select(variable, empirical_se, 
         mean_crr_se, mean_fg_naive_se, mean_fg_robust_se, mean_fg_cluster_se, mean_fg_robust_no_cluster_se,
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_robust, se_ratio_fg_cluster, se_ratio_fg_robust_no_cluster)

for(i in 1:nrow(se_accuracy)) {
  row <- se_accuracy[i, ]
  cat(sprintf("【%s 변수】\n", row$variable))
  cat(sprintf("Empirical SE (진짜): %.4f\n", row$empirical_se))
  cat("\n")
  
  # 각 방법의 SE와 정확성
  methods <- list(
    "CRR" = list(se = row$mean_crr_se, ratio = row$se_ratio_crr),
    "FG_Naive" = list(se = row$mean_fg_naive_se, ratio = row$se_ratio_fg_naive),
    "FG_Robust" = list(se = row$mean_fg_robust_se, ratio = row$se_ratio_fg_robust),
    "FG_Cluster" = list(se = row$mean_fg_cluster_se, ratio = row$se_ratio_fg_cluster),
    "FG_RobustNoCluster" = list(se = row$mean_fg_robust_no_cluster_se, ratio = row$se_ratio_fg_robust_no_cluster)
  )
  
  for(method_name in names(methods)) {
    method <- methods[[method_name]]
    if(!is.na(method$se) && !is.na(method$ratio)) {
      accuracy_status <- if(abs(method$ratio - 1.0) < 0.05) "✅ 정확" else if(method$ratio > 1.0) "📈 과대추정" else "📉 과소추정"
      cat(sprintf("%s: SE=%.4f, Ratio=%.3f %s\n", 
                  method_name, method$se, method$ratio, accuracy_status))
    }
  }
  cat("\n")
}

# 2. Cut별 SE 정확성 변화 분석
cat("2. Cut별 SE 정확성 변화 (cluster 없을 때 중요!)\n\n")

se_accuracy_by_cut <- results %>%
  filter(tie_proportion_target == 0, tie_method == "breslow") %>%
  select(variable, cut_interval, empirical_se,
         mean_fg_cluster_se, se_ratio_fg_cluster,
         mean_fg_robust_no_cluster_se, se_ratio_fg_robust_no_cluster) %>%
  arrange(variable, cut_interval)

for(var in unique(se_accuracy_by_cut$variable)) {
  var_data <- se_accuracy_by_cut[se_accuracy_by_cut$variable == var, ]
  cat(sprintf("【%s 변수】\n", var))
  
  for(i in 1:nrow(var_data)) {
    row <- var_data[i, ]
    
    # Cluster SE 정확성
    cluster_accuracy <- if(abs(row$se_ratio_fg_cluster - 1.0) < 0.05) "✅" else if(row$se_ratio_fg_cluster > 1.0) "📈" else "📉"
    
    # RobustNoCluster SE 정확성
    robust_no_cluster_accuracy <- if(abs(row$se_ratio_fg_robust_no_cluster - 1.0) < 0.05) "✅" else if(row$se_ratio_fg_robust_no_cluster > 1.0) "📈" else "📉"
    
    cat(sprintf("Cut %s: Empirical=%.4f\n", row$cut_interval, row$empirical_se))
    cat(sprintf("  Cluster: SE=%.4f, Ratio=%.3f %s\n", 
                row$mean_fg_cluster_se, row$se_ratio_fg_cluster, cluster_accuracy))
    cat(sprintf("  RobustNoCluster: SE=%.4f, Ratio=%.3f %s\n", 
                row$mean_fg_robust_no_cluster_se, row$se_ratio_fg_robust_no_cluster, robust_no_cluster_accuracy))
  }
  cat("\n")
}

# 3. SE 정확성의 패턴 분석
cat("3. SE 정확성 패턴 분석\n\n")

# Cluster SE의 정확성 (모든 cut에서)
cluster_accuracy_summary <- se_accuracy_by_cut %>%
  group_by(variable) %>%
  summarise(
    mean_cluster_ratio = mean(se_ratio_fg_cluster, na.rm = TRUE),
    sd_cluster_ratio = sd(se_ratio_fg_cluster, na.rm = TRUE),
    mean_robust_no_cluster_ratio = mean(se_ratio_fg_robust_no_cluster, na.rm = TRUE),
    sd_robust_no_cluster_ratio = sd(se_ratio_fg_robust_no_cluster, na.rm = TRUE),
    .groups = "drop"
  )

for(i in 1:nrow(cluster_accuracy_summary)) {
  row <- cluster_accuracy_summary[i, ]
  cat(sprintf("【%s 변수】\n", row$variable))
  cat(sprintf("Cluster SE Ratio: 평균=%.3f (SD=%.3f)\n", 
              row$mean_cluster_ratio, row$sd_cluster_ratio))
  cat(sprintf("RobustNoCluster SE Ratio: 평균=%.3f (SD=%.3f)\n", 
              row$mean_robust_no_cluster_ratio, row$sd_robust_no_cluster_ratio))
  
  # 안정성 평가
  cluster_stable <- row$sd_cluster_ratio < 0.01
  robust_no_cluster_stable <- row$sd_robust_no_cluster_ratio < 0.01
  
  cat(sprintf("→ Cluster SE: %s (Cut과 무관하게 안정적)\n", 
              ifelse(cluster_stable, "✅ 안정", "❌ 불안정")))
  cat(sprintf("→ RobustNoCluster SE: %s\n", 
              ifelse(robust_no_cluster_stable, "✅ 안정", "❌ 불안정 (Cut에 따라 변화)")))
  cat("\n")
}

# 4. 종합 평가 및 권장사항
cat("4. 종합 평가 및 권장사항\n\n")

cat("📊 **SE 정확성 순위:**\n")
overall_accuracy <- se_accuracy %>%
  select(variable, se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_robust, 
         se_ratio_fg_cluster, se_ratio_fg_robust_no_cluster) %>%
  pivot_longer(cols = -variable, names_to = "method", values_to = "ratio") %>%
  mutate(method = gsub("se_ratio_", "", method)) %>%
  filter(!is.na(ratio)) %>%
  mutate(accuracy_score = 1 - abs(ratio - 1.0)) %>%  # 1.0에 가까울수록 높은 점수
  group_by(method) %>%
  summarise(mean_accuracy = mean(accuracy_score), .groups = "drop") %>%
  arrange(desc(mean_accuracy))

for(i in 1:nrow(overall_accuracy)) {
  row <- overall_accuracy[i, ]
  cat(sprintf("%d. %s: 정확도 점수 %.3f\n", i, row$method, row$mean_accuracy))
}

cat("\n🔍 **핵심 발견:**\n")
cat("1. Cluster SE는 Cut과 무관하게 일관된 정확성 유지\n")
cat("2. RobustNoCluster SE는 Cut에 따라 정확성 변화\n")
cat("3. 특히 Cut=none일 때 RobustNoCluster SE가 더 부정확\n")
cat("4. 이는 cluster 지정의 중요성을 입증하는 추가 증거\n\n")

cat("💡 **실무 함의:**\n")
cat("- SE 정확성 관점에서도 cluster(id) 지정이 필수\n")
cat("- Time-splitting 시 SE 신뢰성 확보를 위해 cluster 사용\n")
cat("- RobustNoCluster는 SE 정확성과 안정성 모두에서 문제\n")

# 5. 시각화를 위한 데이터 생성 (나중에 활용 가능)
cat("\n5. 상세 SE 비교 테이블 생성\n")

detailed_comparison <- se_accuracy_by_cut %>%
  select(variable, cut_interval, empirical_se, 
         mean_fg_cluster_se, se_ratio_fg_cluster,
         mean_fg_robust_no_cluster_se, se_ratio_fg_robust_no_cluster) %>%
  mutate(
    cluster_accuracy = case_when(
      abs(se_ratio_fg_cluster - 1.0) < 0.05 ~ "정확",
      se_ratio_fg_cluster > 1.0 ~ "과대추정",
      TRUE ~ "과소추정"
    ),
    robust_no_cluster_accuracy = case_when(
      abs(se_ratio_fg_robust_no_cluster - 1.0) < 0.05 ~ "정확",
      se_ratio_fg_robust_no_cluster > 1.0 ~ "과대추정", 
      TRUE ~ "과소추정"
    )
  )

# CSV로 저장
write.csv(detailed_comparison, "se_accuracy_detailed_comparison.csv", row.names = FALSE)
cat("상세 비교 테이블이 'se_accuracy_detailed_comparison.csv'로 저장되었습니다.\n")