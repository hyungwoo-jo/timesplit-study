# ============================================================================= 
# 종합적인 Model Misspecification 분석 (최종 결과)
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# 최신 결과 로드
results <- read.csv("/home/hyungwoo/rstudio/timesplit_study/misspec_study_20250813_140745/misspec_performance_summary.csv")

cat("=== 종합적인 MODEL MISSPECIFICATION 분석 (최종) ===\n")
cat("🎯 연구 질문: 진실은 AGE²인데 연구자가 linear AGE로 모델링하면 어떤 패키지가 어떻게 동작하는가?\n\n")

# 1. 시뮬레이션 규모 확인
cat("1. 시뮬레이션 규모\n")
cat("- 시뮬레이션 수:", unique(results$n_sims)[1], "회\n")
cat("- 모집단 크기: 20,000명\n")
cat("- 표본 크기: 300명\n")
cat("- 총 결과 행:", nrow(results), "\n\n")

# 2. Population Truth 값 비교
cat("2. 🎯 Population Truth: 올바른 모델 vs 잘못된 모델\n")

truth_comparison <- results %>%
  select(variable, age_scenario, true_coef) %>%
  distinct() %>%
  pivot_wider(names_from = age_scenario, values_from = true_coef) %>%
  filter(!is.na(correct) | !is.na(misspecified))

for(i in 1:nrow(truth_comparison)) {
  row <- truth_comparison[i, ]
  if(row$variable == "age_squared") {
    cat(sprintf("【AGE 효과 - 올바른 모델】%s: %.6f (AGE² 효과)\n", row$variable, row$correct))
  } else if(row$variable == "age_scaled") {
    cat(sprintf("【AGE 효과 - 잘못된 모델】%s: %.6f (linear AGE 효과)\n", row$variable, row$misspecified))
  } else {
    cat(sprintf("【%s】올바른: %.6f, 잘못된: %.6f", row$variable, 
                ifelse(is.na(row$correct), 0, row$correct), 
                ifelse(is.na(row$misspecified), 0, row$misspecified)))
    if(!is.na(row$correct) && !is.na(row$misspecified)) {
      diff <- row$misspecified - row$correct
      cat(sprintf(" (차이: %+.6f)\n", diff))
    } else {
      cat("\n")
    }
  }
}

cat("\n💥 **핵심:** AGE²=0.229 → linear AGE=-0.019 (완전히 다른 부호!)\n\n")

# 3. 핵심 분석: Misspecification Robustness
cat("3. 🛡️ MISSPECIFICATION ROBUSTNESS 분석\n")
cat("조건: Cut=none, Breslow (기본 조건)\n\n")

# AGE 변수 영향 분석 (가장 중요)
age_analysis <- results %>%
  filter(variable == "age_scaled", cut_interval == "none", tie_method == "breslow") %>%
  select(mean_crr_se, mean_fg_naive_se, mean_fg_cluster_se,
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster,
         bias_crr, bias_fg_naive, bias_fg_cluster)

if(nrow(age_analysis) > 0) {
  row <- age_analysis[1, ]
  
  cat("【AGE 변수 - Misspecification의 직접 피해자】\n")
  cat("(진실: AGE² 효과, 모델링: linear AGE)\n\n")
  
  # SE 성능
  cat("📏 SE 성능:\n")
  se_data <- data.frame(
    Method = c("CRR", "FG_Naive", "FG_Cluster"),
    SE = c(row$mean_crr_se, row$mean_fg_naive_se, row$mean_fg_cluster_se),
    SE_Ratio = c(row$se_ratio_crr, row$se_ratio_fg_naive, row$se_ratio_fg_cluster),
    Coverage = c(row$coverage_crr, row$coverage_fg_naive, row$coverage_fg_cluster),
    Bias = c(row$bias_crr, row$bias_fg_naive, row$bias_fg_cluster),
    stringsAsFactors = FALSE
  )
  
  # SE 정확성 순위
  se_data$SE_Accuracy <- abs(se_data$SE_Ratio - 1.0)
  se_data <- se_data[order(se_data$SE_Accuracy), ]
  
  for(i in 1:nrow(se_data)) {
    method_data <- se_data[i, ]
    medal <- c("🥇", "🥈", "🥉")[i]
    
    # SE 상태 판정
    se_status <- if(abs(method_data$SE_Ratio - 1.0) < 0.1) "✅ 양호" else if(method_data$SE_Ratio < 0.9) "📉 과소추정" else "📈 과대추정"
    
    # Coverage 상태 판정
    cov_status <- if(abs(method_data$Coverage - 0.95) < 0.02) "✅ 이상적" else if(method_data$Coverage < 0.90) "🚨 부족" else "📈 과대"
    
    cat(sprintf("%s %s:\n", medal, method_data$Method))
    cat(sprintf("   SE=%.4f, SE_Ratio=%.3f %s\n", method_data$SE, method_data$SE_Ratio, se_status))
    cat(sprintf("   Coverage=%.1f%% %s, Bias=%+.4f\n", 100*method_data$Coverage, cov_status, method_data$Bias))
  }
}

# 4. 다른 변수들에 미치는 간접 영향
cat("\n4. 🌊 다른 변수들에 미치는 간접 영향\n\n")

other_vars_analysis <- results %>%
  filter(variable %in% c("sex", "treatment"), cut_interval == "none", tie_method == "breslow") %>%
  select(variable, age_scenario, 
         se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  pivot_wider(
    names_from = age_scenario,
    values_from = c(se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
                   coverage_crr, coverage_fg_naive, coverage_fg_cluster),
    names_sep = "_"
  )

for(i in 1:nrow(other_vars_analysis)) {
  row <- other_vars_analysis[i, ]
  cat(sprintf("【%s 변수】\n", row$variable))
  
  # SE Ratio 변화
  methods <- c("crr", "fg_naive", "fg_cluster")
  method_names <- c("CRR", "FG_Naive", "FG_Cluster")
  
  cat("SE Ratio 변화 (올바른 → 잘못된 모델):\n")
  for(j in 1:length(methods)) {
    method <- methods[j]
    method_name <- method_names[j]
    
    correct_col <- paste0("se_ratio_", method, "_correct")
    misspec_col <- paste0("se_ratio_", method, "_misspecified")
    
    if(correct_col %in% names(row) && misspec_col %in% names(row)) {
      correct_val <- row[[correct_col]]
      misspec_val <- row[[misspec_col]]
      
      if(!is.na(correct_val) && !is.na(misspec_val)) {
        change <- misspec_val - correct_val
        change_pct <- (change / correct_val) * 100
        
        stability <- if(abs(change) < 0.05) "✅ 안정" else if(abs(change) < 0.1) "⚠️ 미세변화" else "🚨 큰변화"
        
        cat(sprintf("  %s: %.3f → %.3f (%+.3f, %+.1f%%) %s\n", 
                    method_name, correct_val, misspec_val, change, change_pct, stability))
      }
    }
  }
  
  # Coverage 변화
  cat("Coverage 변화:\n")
  for(j in 1:length(methods)) {
    method <- methods[j]
    method_name <- method_names[j]
    
    correct_col <- paste0("coverage_", method, "_correct")
    misspec_col <- paste0("coverage_", method, "_misspecified")
    
    if(correct_col %in% names(row) && misspec_col %in% names(row)) {
      correct_val <- row[[correct_col]]
      misspec_val <- row[[misspec_col]]
      
      if(!is.na(correct_val) && !is.na(misspec_val)) {
        change <- (misspec_val - correct_val) * 100
        
        stability <- if(abs(change) < 1) "✅ 안정" else if(abs(change) < 3) "⚠️ 미세변화" else "🚨 큰변화"
        
        cat(sprintf("  %s: %.1f%% → %.1f%% (%+.1f%%p) %s\n", 
                    method_name, 100*correct_val, 100*misspec_val, change, stability))
      }
    }
  }
  cat("\n")
}

# 5. 최종 Robustness 순위
cat("5. 🏆 최종 ROBUSTNESS 순위\n\n")

# AGE 변수 기준으로 순위 결정
if(nrow(age_analysis) > 0) {
  row <- age_analysis[1, ]
  
  robustness_score <- data.frame(
    Method = c("CRR", "FG_Naive", "FG_Cluster"),
    SE_Ratio = c(row$se_ratio_crr, row$se_ratio_fg_naive, row$se_ratio_fg_cluster),
    Coverage = c(row$coverage_crr, row$coverage_fg_naive, row$coverage_fg_cluster),
    stringsAsFactors = FALSE
  )
  
  # 점수 계산 (1.0에 가까운 SE_Ratio, 0.95에 가까운 Coverage가 좋음)
  robustness_score$SE_Score <- 1 - abs(robustness_score$SE_Ratio - 1.0)
  robustness_score$Coverage_Score <- 1 - abs(robustness_score$Coverage - 0.95)
  robustness_score$Total_Score <- robustness_score$SE_Score + robustness_score$Coverage_Score
  
  robustness_score <- robustness_score[order(-robustness_score$Total_Score), ]
  
  cat("Misspecification에 대한 Robustness 순위:\n")
  for(i in 1:nrow(robustness_score)) {
    method_data <- robustness_score[i, ]
    medal <- c("🥇", "🥈", "🥉")[i]
    
    cat(sprintf("%s %s: SE_Ratio=%.3f, Coverage=%.1f%%, 종합점수=%.3f\n",
                medal, method_data$Method, method_data$SE_Ratio, 
                100*method_data$Coverage, method_data$Total_Score))
  }
}

# 6. Cut interval 효과 분석
cat("\n6. ⚔️ Cut Interval이 Misspecification에 미치는 영향\n\n")

cut_effect <- results %>%
  filter(variable == "age_scaled", age_scenario == "misspecified", tie_method == "breslow") %>%
  select(cut_interval, se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  arrange(cut_interval)

cat("Misspecified model에서 Cut 효과 (AGE 변수):\n")
for(i in 1:nrow(cut_effect)) {
  row <- cut_effect[i, ]
  cat(sprintf("\nCut %s:\n", row$cut_interval))
  
  # SE Ratio 비교
  se_values <- c(CRR = row$se_ratio_crr, FG_Naive = row$se_ratio_fg_naive, FG_Cluster = row$se_ratio_fg_cluster)
  se_values <- se_values[!is.na(se_values)]
  
  cat("  SE Ratio: ")
  for(j in 1:length(se_values)) {
    cat(sprintf("%s=%.3f ", names(se_values)[j], se_values[j]))
  }
  cat("\n")
  
  # Coverage 비교
  cov_values <- c(CRR = row$coverage_crr, FG_Naive = row$coverage_fg_naive, FG_Cluster = row$coverage_fg_cluster)
  cov_values <- cov_values[!is.na(cov_values)]
  
  cat("  Coverage: ")
  for(j in 1:length(cov_values)) {
    cat(sprintf("%s=%.1f%% ", names(cov_values)[j], 100*cov_values[j]))
  }
  cat("\n")
}

# 결론: Cut은 misspecification 영향을 바꾸지 않음
cat("\n💡 **Cut 효과 결론**: Time-splitting은 misspecification robustness에 영향 없음\n")

# 7. 최종 실무 가이드라인
cat("\n=== 🎯 최종 실무 가이드라인 ===\n\n")

cat("📊 **Model Misspecification 주요 발견:**\n")
cat("1. 진실이 AGE²인데 linear AGE로 모델링하면 계수 부호까지 바뀜\n")
cat("2. FG_Naive가 misspecification에 가장 취약 (SE 과소추정, Coverage 부족)\n")
cat("3. CRR과 FG_Cluster가 상대적으로 robust\n")
cat("4. 다른 변수들도 간접적으로 영향받음\n\n")

cat("🛡️ **Robustness 기준 패키지 선택:**\n")
cat("1. 🥇 **CRR & FG_Cluster**: Misspecification에 가장 강건\n")
cat("   - SE 추정 상대적으로 안정적\n")
cat("   - Coverage 비교적 유지\n")
cat("   - 선택 기준: Time-splitting 필요성\n\n")

cat("2. 🥉 **FG_Naive**: Misspecification에 가장 취약\n")
cat("   - SE 과소추정으로 Type I error 위험\n")
cat("   - Coverage 85-89% (부족)\n")
cat("   - 권장하지 않음\n\n")

cat("⚠️ **중요한 한계:**\n")
cat("- 어떤 SE 방법도 model misspecification을 완전히 해결할 수 없음\n")
cat("- SE 방법 선택보다는 올바른 model specification이 훨씬 중요\n")
cat("- Functional form 진단이 최우선\n\n")

cat("💡 **실무 권장사항:**\n")
cat("1. **Model 진단 우선**: Residual plots, splines로 함수형 검증\n")
cat("2. **Robust 방법 사용**: CRR 또는 FG_Cluster 선택\n")
cat("3. **Sensitivity analysis**: 여러 함수형으로 결과 비교\n")
cat("4. **Conservative interpretation**: SE가 과소추정될 수 있음을 염두\n\n")

cat("🎯 **핵심 메시지:**\n")
cat("\"AGE² vs linear AGE처럼 근본적으로 다른 모델에서는\n")
cat(" SE 방법보다는 올바른 model specification이 훨씬 중요하다!\"\n\n")

cat("Model misspecification study 완료!\n")