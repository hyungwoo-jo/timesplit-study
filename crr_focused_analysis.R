# ============================================================================= 
# CRR 중심 분석: Gold Standard와의 비교
# =============================================================================

library(dplyr)
library(tidyr)

# 최신 결과 로드
results <- read.csv("/home/hyungwoo/rstudio/timesplit_study/finegray_se_study_20250813_122643/performance_summary.csv")

cat("=== CRR 중심 분석: Gold Standard와의 비교 ===\n")
cat("CRR = cmprsk package, competing risks의 이론적 gold standard\n")
cat("Fine-Gray = survival package로 CRR을 근사하는 방법\n\n")

# 1. CRR vs Fine-Gray 방법들 비교 (Cut=none, No tie 조건)
cat("1. 🏆 CRR vs Fine-Gray 방법들 성능 비교\n")
cat("조건: Cut=none, No tie (CRR이 사용 가능한 조건)\n\n")

crr_comparison <- results %>%
  filter(tie_proportion_target == 0, cut_interval == "none", tie_method == "breslow") %>%
  select(variable, true_coef, empirical_se,
         # 계수 비교
         mean_crr_coef, mean_fg_naive_coef, mean_fg_robust_coef, mean_fg_cluster_coef, mean_fg_robust_no_cluster_coef,
         # SE 비교  
         mean_crr_se, mean_fg_naive_se, mean_fg_robust_se, mean_fg_cluster_se, mean_fg_robust_no_cluster_se,
         # 성능 비교
         rmse_crr, rmse_fg_naive, rmse_fg_robust, rmse_fg_cluster, rmse_fg_robust_no_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_robust, coverage_fg_cluster, coverage_fg_robust_no_cluster,
         # SE 정확성
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_robust, se_ratio_fg_cluster, se_ratio_fg_robust_no_cluster)

for(i in 1:nrow(crr_comparison)) {
  row <- crr_comparison[i, ]
  cat(sprintf("【%s 변수】 True coef: %.6f\n", row$variable, row$true_coef))
  cat(sprintf("Empirical SE (진짜): %.4f\n\n", row$empirical_se))
  
  # 계수 정확성 비교 (CRR 기준)
  cat("📊 계수 정확성 (CRR 대비 차이):\n")
  crr_coef <- row$mean_crr_coef
  methods_coef <- list(
    "CRR" = crr_coef,
    "FG_Naive" = row$mean_fg_naive_coef,
    "FG_Robust" = row$mean_fg_robust_coef, 
    "FG_Cluster" = row$mean_fg_cluster_coef,
    "FG_RobustNoCluster" = row$mean_fg_robust_no_cluster_coef
  )
  
  for(method in names(methods_coef)) {
    coef_val <- methods_coef[[method]]
    if(!is.na(coef_val)) {
      diff_from_crr <- coef_val - crr_coef
      diff_percent <- (diff_from_crr / abs(crr_coef)) * 100
      marker <- if(method == "CRR") " 🏆" else if(abs(diff_percent) < 0.1) " ✅" else if(abs(diff_percent) < 1) " ⚠️" else " ❌"
      cat(sprintf("%s: %.6f (CRR 대비 %+.3f, %+.1f%%)%s\n", 
                  method, coef_val, diff_from_crr, diff_percent, marker))
    }
  }
  
  cat("\n📏 SE 정확성 (Empirical SE 대비):\n")
  methods_se <- list(
    "CRR" = list(se = row$mean_crr_se, ratio = row$se_ratio_crr),
    "FG_Naive" = list(se = row$mean_fg_naive_se, ratio = row$se_ratio_fg_naive),
    "FG_Robust" = list(se = row$mean_fg_robust_se, ratio = row$se_ratio_fg_robust),
    "FG_Cluster" = list(se = row$mean_fg_cluster_se, ratio = row$se_ratio_fg_cluster),
    "FG_RobustNoCluster" = list(se = row$mean_fg_robust_no_cluster_se, ratio = row$se_ratio_fg_robust_no_cluster)
  )
  
  for(method in names(methods_se)) {
    method_data <- methods_se[[method]]
    if(!is.na(method_data$se) && !is.na(method_data$ratio)) {
      accuracy <- if(abs(method_data$ratio - 1.0) < 0.05) "✅ 정확" else if(method_data$ratio > 1.0) "📈 과대" else "📉 과소"
      marker <- if(method == "CRR") " 🏆" else ""
      cat(sprintf("%s: SE=%.4f, Ratio=%.3f %s%s\n", 
                  method, method_data$se, method_data$ratio, accuracy, marker))
    }
  }
  
  cat("\n🎯 성능 지표:\n")
  methods_perf <- list(
    "CRR" = list(rmse = row$rmse_crr, coverage = row$coverage_crr),
    "FG_Naive" = list(rmse = row$rmse_fg_naive, coverage = row$coverage_fg_naive),
    "FG_Robust" = list(rmse = row$rmse_fg_robust, coverage = row$coverage_fg_robust),
    "FG_Cluster" = list(rmse = row$rmse_fg_cluster, coverage = row$coverage_fg_cluster),
    "FG_RobustNoCluster" = list(rmse = row$rmse_fg_robust_no_cluster, coverage = row$coverage_fg_robust_no_cluster)
  )
  
  for(method in names(methods_perf)) {
    method_data <- methods_perf[[method]]
    if(!is.na(method_data$rmse) && !is.na(method_data$coverage)) {
      coverage_status <- if(abs(method_data$coverage - 0.95) < 0.01) "✅ 이상적" else if(method_data$coverage < 0.94) "📉 부족" else "📈 과대"
      marker <- if(method == "CRR") " 🏆" else ""
      cat(sprintf("%s: RMSE=%.4f, Coverage=%.1f%% %s%s\n", 
                  method, method_data$rmse, 100*method_data$coverage, coverage_status, marker))
    }
  }
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
}

# 2. CRR의 한계: Time-splitting 불가능
cat("2. 🚫 CRR의 한계: Time-splitting 시 사용 불가\n\n")

time_split_analysis <- results %>%
  filter(tie_proportion_target == 0, tie_method == "breslow") %>%
  group_by(variable, cut_interval) %>%
  summarise(
    crr_available = !all(is.na(mean_crr_coef)),
    n_fg_methods = sum(!is.na(c(mean_fg_naive_coef, mean_fg_robust_coef, mean_fg_cluster_coef))),
    .groups = "drop"
  )

cat("Cut별 방법 사용 가능성:\n")
for(cut in unique(time_split_analysis$cut_interval)) {
  cut_data <- time_split_analysis[time_split_analysis$cut_interval == cut, ]
  crr_usable <- all(cut_data$crr_available)
  cat(sprintf("Cut %s: CRR %s, Fine-Gray 방법들 사용 가능\n", 
              cut, ifelse(crr_usable, "✅ 사용 가능", "❌ 사용 불가")))
}

cat("\n💡 **CRR 한계점:**\n")
cat("- Time-splitting (survSplit) 데이터에서 사용 불가\n")
cat("- 시간 변화 공변량 분석 시 Fine-Gray 방법 필수\n")
cat("- Landmark analysis, time-varying effects 분석 불가\n\n")

# 3. CRR vs Fine-Gray: 언제 무엇을 사용할까?
cat("3. 📋 실무 가이드: CRR vs Fine-Gray 선택 기준\n\n")

cat("🏆 **CRR (cmprsk) 사용 권장 시기:**\n")
cat("✅ Time-splitting 불필요한 경우\n")
cat("✅ 표준적인 competing risks 분석\n")
cat("✅ 최대한의 이론적 정확성이 필요한 경우\n")
cat("✅ 계산 속도가 중요한 경우\n\n")

cat("🛠️ **Fine-Gray (survival) 사용 권장 시기:**\n")
cat("✅ Time-splitting 필요한 경우 (survSplit)\n")
cat("✅ 시간 변화 공변량 분석\n")
cat("✅ Landmark analysis\n")
cat("✅ Time-varying effects 모델링\n")
cat("✅ 복잡한 생존분석 프레임워크 통합 시\n\n")

# 4. 성능 요약: CRR vs Fine-Gray 방법들
cat("4. 📈 종합 성능 순위 (모든 변수 평균)\n\n")

overall_performance <- crr_comparison %>%
  summarise(
    across(c(rmse_crr, rmse_fg_naive, rmse_fg_robust, rmse_fg_cluster, rmse_fg_robust_no_cluster), 
           ~mean(.x, na.rm = TRUE), .names = "mean_{.col}"),
    across(c(coverage_crr, coverage_fg_naive, coverage_fg_robust, coverage_fg_cluster, coverage_fg_robust_no_cluster), 
           ~mean(.x, na.rm = TRUE), .names = "mean_{.col}"),
    across(c(se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_robust, se_ratio_fg_cluster, se_ratio_fg_robust_no_cluster), 
           ~mean(abs(.x - 1.0), na.rm = TRUE), .names = "se_accuracy_{.col}")
  )

# RMSE 순위
rmse_values <- c(
  CRR = overall_performance$mean_rmse_crr,
  FG_Naive = overall_performance$mean_rmse_fg_naive,
  FG_Robust = overall_performance$mean_rmse_fg_robust,
  FG_Cluster = overall_performance$mean_rmse_fg_cluster,
  FG_RobustNoCluster = overall_performance$mean_rmse_fg_robust_no_cluster
)
rmse_values <- rmse_values[!is.na(rmse_values)]
rmse_rank <- sort(rmse_values)

cat("🏃 RMSE 순위 (낮을수록 좋음):\n")
for(i in 1:length(rmse_rank)) {
  method <- names(rmse_rank)[i]
  medal <- c("🥇", "🥈", "🥉", "4️⃣", "5️⃣")[i]
  cat(sprintf("%s %s: %.4f\n", medal, method, rmse_rank[i]))
}

# Coverage 순위 (95%에 가까울수록 좋음)
coverage_values <- c(
  CRR = overall_performance$mean_coverage_crr,
  FG_Naive = overall_performance$mean_coverage_fg_naive,
  FG_Robust = overall_performance$mean_coverage_fg_robust,
  FG_Cluster = overall_performance$mean_coverage_fg_cluster,
  FG_RobustNoCluster = overall_performance$mean_coverage_fg_robust_no_cluster
)
coverage_values <- coverage_values[!is.na(coverage_values)]
coverage_diff <- abs(coverage_values - 0.95)
coverage_rank <- sort(coverage_diff)

cat("\n🎯 Coverage 정확성 순위 (95%에 가까울수록 좋음):\n")
for(i in 1:length(coverage_rank)) {
  method <- names(coverage_rank)[i]
  actual_coverage <- coverage_values[method]
  medal <- c("🥇", "🥈", "🥉", "4️⃣", "5️⃣")[i]
  cat(sprintf("%s %s: %.1f%% (차이: %.1f%%)\n", medal, method, 100*actual_coverage, 100*coverage_rank[i]))
}

# SE 정확성 순위
se_accuracy_values <- c(
  CRR = overall_performance$se_accuracy_se_ratio_crr,
  FG_Naive = overall_performance$se_accuracy_se_ratio_fg_naive,
  FG_Robust = overall_performance$se_accuracy_se_ratio_fg_robust,
  FG_Cluster = overall_performance$se_accuracy_se_ratio_fg_cluster,
  FG_RobustNoCluster = overall_performance$se_accuracy_se_ratio_fg_robust_no_cluster
)
se_accuracy_values <- se_accuracy_values[!is.na(se_accuracy_values)]
se_accuracy_rank <- sort(se_accuracy_values)

cat("\n📏 SE 정확성 순위 (1.0에 가까울수록 좋음):\n")
for(i in 1:length(se_accuracy_rank)) {
  method <- names(se_accuracy_rank)[i]
  medal <- c("🥇", "🥈", "🥉", "4️⃣", "5️⃣")[i]
  cat(sprintf("%s %s: 평균 편차 %.3f\n", medal, method, se_accuracy_rank[i]))
}

cat("\n=== 🏆 CRR 중심 종합 결론 ===\n")
cat("1. CRR은 여전히 competing risks의 gold standard\n")
cat("2. Time-splitting 불필요시 CRR 사용 권장\n")
cat("3. Fine-Gray cluster 방법이 CRR과 가장 유사한 성능\n")
cat("4. Time-splitting 필요시 Fine-Gray + cluster(id) 필수\n")
cat("5. RobustNoCluster는 모든 측면에서 성능 저하\n")