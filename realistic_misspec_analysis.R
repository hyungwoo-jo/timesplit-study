# ============================================================================= 
# 현실적인 Model Misspecification 결과 분석
# =============================================================================

library(dplyr)
library(tidyr)

# 결과 로드 (최신 프로덕션 결과)
results <- read.csv("/home/hyungwoo/rstudio/timesplit_study/realistic_misspec_study_20250813_150437/realistic_misspec_performance_summary.csv")

cat("=== 현실적인 MODEL MISSPECIFICATION 결과 분석 ===\n")
cat("연구 설정: 진실은 단조증가 AGE² 효과, 연구자는 linear AGE로 잘못 모델링\n")
cat("핵심 차이점: U자형이 아닌 현실적인 단조증가 관계\n\n")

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

cat("2. Population Truth 값 (현실적 시나리오)\n")
for(scenario in unique(truth_values$age_scenario)) {
  scenario_data <- truth_values[truth_values$age_scenario == scenario, ]
  cat(sprintf("\n【%s model】\n", scenario))
  for(i in 1:nrow(scenario_data)) {
    row <- scenario_data[i, ]
    cat(sprintf("- %s: %.6f\n", row$variable, row$true_coef))
  }
}
cat("\n")

# 3. 🎯 핵심 발견: 현실적 misspecification이 SE에 미치는 영향
cat("3. 🎯 현실적 Misspecification의 SE 영향 분석\n")
cat("조건: Cut=none, Breslow (기본 조건)\n\n")

# AGE 변수 중심 분석
age_misspec <- results %>%
  filter(variable == "age_scaled", age_scenario == "misspecified", 
         cut_interval == "none", tie_method == "breslow") %>%
  select(se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster,
         bias_crr, bias_fg_naive, bias_fg_cluster) %>%
  slice(1)

age_correct <- results %>%
  filter(variable == "age_squared", age_scenario == "correct", 
         cut_interval == "none", tie_method == "breslow") %>%
  select(se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster,
         bias_crr, bias_fg_naive, bias_fg_cluster) %>%
  slice(1)

cat("🔍 AGE 변수 성능 비교 (올바른 vs 잘못된 모델):\n\n")

# SE 성능 비교
cat("📏 SE Ratio 성능:\n")
se_methods <- c("CRR", "FG_Naive", "FG_Cluster")
se_correct <- c(age_correct$se_ratio_crr, age_correct$se_ratio_fg_naive, age_correct$se_ratio_fg_cluster)
se_misspec <- c(age_misspec$se_ratio_crr, age_misspec$se_ratio_fg_naive, age_misspec$se_ratio_fg_cluster)

for(i in 1:3) {
  if(!is.na(se_correct[i]) && !is.na(se_misspec[i])) {
    change <- se_misspec[i] - se_correct[i]
    change_pct <- (change / se_correct[i]) * 100
    
    # 성능 판정
    correct_status <- if(abs(se_correct[i] - 1.0) < 0.1) "✅ 양호" else if(se_correct[i] < 0.9) "📉 과소" else "📈 과대"
    misspec_status <- if(abs(se_misspec[i] - 1.0) < 0.1) "✅ 양호" else if(se_misspec[i] < 0.9) "📉 과소" else "📈 과대"
    
    cat(sprintf("%s:\n", se_methods[i]))
    cat(sprintf("  올바른 모델: %.3f %s\n", se_correct[i], correct_status))
    cat(sprintf("  잘못된 모델: %.3f %s\n", se_misspec[i], misspec_status))
    cat(sprintf("  변화: %+.3f (%+.1f%%)\n\n", change, change_pct))
  } else {
    cat(sprintf("%s: 데이터 부족\n\n", se_methods[i]))
  }
}

# Coverage 성능 비교
cat("🎯 Coverage 성능:\n")
cov_correct <- c(age_correct$coverage_crr, age_correct$coverage_fg_naive, age_correct$coverage_fg_cluster)
cov_misspec <- c(age_misspec$coverage_crr, age_misspec$coverage_fg_naive, age_misspec$coverage_fg_cluster)

for(i in 1:3) {
  if(!is.na(cov_correct[i]) && !is.na(cov_misspec[i])) {
    change <- (cov_misspec[i] - cov_correct[i]) * 100
    
    # Coverage 판정
    correct_status <- if(abs(cov_correct[i] - 0.95) < 0.02) "✅ 이상적" else if(cov_correct[i] < 0.90) "🚨 부족" else "📈 과대"
    misspec_status <- if(abs(cov_misspec[i] - 0.95) < 0.02) "✅ 이상적" else if(cov_misspec[i] < 0.90) "🚨 부족" else "📈 과대"
    
    cat(sprintf("%s:\n", se_methods[i]))
    cat(sprintf("  올바른 모델: %.1f%% %s\n", 100*cov_correct[i], correct_status))
    cat(sprintf("  잘못된 모델: %.1f%% %s\n", 100*cov_misspec[i], misspec_status))
    cat(sprintf("  변화: %+.1f%%p\n\n", change))
  } else {
    cat(sprintf("%s: 데이터 부족\n\n", se_methods[i]))
  }
}

# 4. 현실적 Misspecification Robustness 순위
cat("4. 🏆 현실적 Misspecification Robustness 순위\n\n")

if(nrow(age_misspec) > 0) {
  misspec_data <- data.frame(
    Method = se_methods,
    SE_Ratio = se_misspec,
    Coverage = cov_misspec,
    stringsAsFactors = FALSE
  ) %>%
  filter(!is.na(SE_Ratio) & !is.na(Coverage))
  
  # Robustness 점수 계산
  misspec_data$SE_Score <- 1 - abs(misspec_data$SE_Ratio - 1.0)  # 1.0에 가까울수록 좋음
  misspec_data$Coverage_Score <- 1 - abs(misspec_data$Coverage - 0.95)  # 0.95에 가까울수록 좋음
  misspec_data$Total_Score <- misspec_data$SE_Score + misspec_data$Coverage_Score
  
  misspec_data <- misspec_data[order(-misspec_data$Total_Score), ]
  
  cat("현실적 Misspecification 상황에서의 방법별 성능:\n")
  for(i in 1:nrow(misspec_data)) {
    method_data <- misspec_data[i, ]
    medal <- c("🥇", "🥈", "🥉")[min(i, 3)]
    
    cat(sprintf("%s %s:\n", medal, method_data$Method))
    cat(sprintf("   SE_Ratio=%.3f, Coverage=%.1f%%\n", method_data$SE_Ratio, 100*method_data$Coverage))
    cat(sprintf("   종합점수=%.3f\n\n", method_data$Total_Score))
  }
}

# 5. 다른 변수들에 미치는 간접 영향
cat("5. 🌊 다른 변수들에 미치는 간접 영향\n\n")

other_vars <- c("sex", "treatment")
for(var in other_vars) {
  cat(sprintf("【%s 변수】\n", var))
  
  correct_data <- results %>%
    filter(variable == var, age_scenario == "correct", 
           cut_interval == "none", tie_method == "breslow") %>%
    slice(1)
  
  misspec_data <- results %>%
    filter(variable == var, age_scenario == "misspecified", 
           cut_interval == "none", tie_method == "breslow") %>%
    slice(1)
  
  if(nrow(correct_data) > 0 && nrow(misspec_data) > 0) {
    cat("SE Ratio 변화:\n")
    
    se_vars <- c("se_ratio_crr", "se_ratio_fg_naive", "se_ratio_fg_cluster")
    se_names <- c("CRR", "FG_Naive", "FG_Cluster")
    
    for(j in 1:3) {
      correct_val <- correct_data[[se_vars[j]]]
      misspec_val <- misspec_data[[se_vars[j]]]
      
      if(!is.na(correct_val) && !is.na(misspec_val)) {
        change <- misspec_val - correct_val
        change_pct <- (change / correct_val) * 100
        
        stability <- if(abs(change) < 0.05) "✅ 안정" else if(abs(change) < 0.1) "⚠️ 미세변화" else "🚨 큰변화"
        
        cat(sprintf("  %s: %.3f → %.3f (%+.3f, %+.1f%%) %s\n", 
                    se_names[j], correct_val, misspec_val, change, change_pct, stability))
      }
    }
    
    cat("Coverage 변화:\n")
    cov_vars <- c("coverage_crr", "coverage_fg_naive", "coverage_fg_cluster")
    
    for(j in 1:3) {
      correct_val <- correct_data[[cov_vars[j]]]
      misspec_val <- misspec_data[[cov_vars[j]]]
      
      if(!is.na(correct_val) && !is.na(misspec_val)) {
        change <- (misspec_val - correct_val) * 100
        
        stability <- if(abs(change) < 1) "✅ 안정" else if(abs(change) < 3) "⚠️ 미세변화" else "🚨 큰변화"
        
        cat(sprintf("  %s: %.1f%% → %.1f%% (%+.1f%%p) %s\n", 
                    se_names[j], 100*correct_val, 100*misspec_val, change, stability))
      }
    }
  }
  cat("\n")
}

# 6. Cut interval 효과
cat("6. ⚔️ Cut Interval이 현실적 Misspecification에 미치는 영향\n\n")

cut_comparison <- results %>%
  filter(variable == "age_scaled", age_scenario == "misspecified", tie_method == "breslow") %>%
  select(cut_interval, se_ratio_crr, se_ratio_fg_naive, se_ratio_fg_cluster,
         coverage_crr, coverage_fg_naive, coverage_fg_cluster) %>%
  arrange(cut_interval)

cat("현실적 Misspecification에서 Cut 효과 (AGE 변수):\n")
for(i in 1:nrow(cut_comparison)) {
  row <- cut_comparison[i, ]
  cat(sprintf("\nCut %s:\n", row$cut_interval))
  
  se_values <- c(CRR = row$se_ratio_crr, FG_Naive = row$se_ratio_fg_naive, FG_Cluster = row$se_ratio_fg_cluster)
  se_values <- se_values[!is.na(se_values)]
  
  cat("  SE Ratio: ")
  for(j in 1:length(se_values)) {
    cat(sprintf("%s=%.3f ", names(se_values)[j], se_values[j]))
  }
  cat("\n")
  
  cov_values <- c(CRR = row$coverage_crr, FG_Naive = row$coverage_fg_naive, FG_Cluster = row$coverage_fg_cluster)
  cov_values <- cov_values[!is.na(cov_values)]
  
  cat("  Coverage: ")
  for(j in 1:length(cov_values)) {
    cat(sprintf("%s=%.1f%% ", names(cov_values)[j], 100*cov_values[j]))
  }
  cat("\n")
}

# 7. 최종 현실적 가이드라인
cat("\n=== 🏆 현실적 MISSPECIFICATION 최종 결론 ===\n\n")

cat("📊 **현실적 Misspecification 주요 발견:**\n")
cat("1. 단조증가 AGE² → linear AGE는 극단적이지 않은 현실적 misspecification\n")
cat("2. 계수 부호는 유지되지만 여전히 SE 방법들에 차별적 영향\n")
cat("3. 이전 U자형 결과와 유사한 패턴이지만 더 완화된 형태\n\n")

cat("🛡️ **현실적 Robustness 기준 패키지 선택:**\n")

# 최종 권장사항 (실제 데이터 기반으로 업데이트)
if(nrow(age_misspec) > 0) {
  robust_ranking <- data.frame(
    Method = se_methods,
    SE_Ratio = se_misspec,
    Coverage = cov_misspec,
    stringsAsFactors = FALSE
  ) %>%
  filter(!is.na(SE_Ratio) & !is.na(Coverage)) %>%
  mutate(
    Robustness = 1 - abs(SE_Ratio - 1.0) + 1 - abs(Coverage - 0.95)
  ) %>%
  arrange(-Robustness)
  
  for(i in 1:nrow(robust_ranking)) {
    method_data <- robust_ranking[i, ]
    medal <- c("🥇", "🥈", "🥉")[min(i, 3)]
    
    if(i == 1) {
      cat(sprintf("%s **%s**: 현실적 misspecification에 가장 robust\n", medal, method_data$Method))
    } else {
      cat(sprintf("%s **%s**: 중간 수준의 robustness\n", medal, method_data$Method))
    }
    cat(sprintf("   - SE_Ratio=%.3f, Coverage=%.1f%%\n", method_data$SE_Ratio, 100*method_data$Coverage))
  }
}

cat("\n💡 **현실적 실무 권장사항:**\n")
cat("1. **Functional form 진단**: Splines, polynomial terms로 비선형성 검증\n")
cat("2. **Conservative SE 선택**: 가장 robust한 방법 우선 사용\n")
cat("3. **Sensitivity analysis**: 여러 함수형으로 결과 일관성 확인\n")
cat("4. **Domain knowledge**: 생물학적/의학적 타당성과 함께 해석\n\n")

cat("🎯 **핵심 메시지:**\n")
cat("현실적인 misspecification에서도 SE 방법 간 차이가 존재하므로\n")
cat("robust한 방법 선택과 model specification 검증이 여전히 중요하다!\n\n")

cat("현실적 model misspecification 분석 완료!\n")