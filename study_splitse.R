# 1. 라이브러리 및 데이터 준비
library(survival)
data(mgus2)

# 2. 원본 데이터로 Cox 모델 실행 (이전과 동일)
fit_original <- coxph(Surv(futime, death) ~ age + sex, data = mgus2)


# 3. 데이터를 '10개월' 단위로 매우 잘게 분할
# 데이터의 최대 시간까지 10의 배수로 분할점을 생성합니다.
max_time <- max(mgus2$futime)
split_points_detailed <- seq(10, max_time, by = 10)

# survSplit 함수로 데이터 분할
mgus2_split_detailed <- survSplit(Surv(futime, death) ~ .,
                                  data = mgus2,
                                  cut = split_points_detailed,
                                  episode = "tgroup")
mgus2_split_detailed
# 데이터 행(row)이 얼마나 늘어났는지 확인
cat("--- 데이터 크기 변화 ---\n")
cat("원본 데이터 행 개수:", nrow(mgus2), "\n")
cat("10개월 단위 분할 후 행 개수:", nrow(mgus2_split_detailed), "\n\n")


# 4. '매우 잘게 분할된' 데이터로 동일한 Cox 모델 실행
fit_split_detailed <- coxph(Surv(tstart, futime, death) ~ age + sex, 
                            data = mgus2_split_detailed)


# 5. 결과 비교
# 원본 모델과 매우 잘게 분할된 모델을 비교합니다.
cat("=====================================================\n")
cat("   원본 vs. 10개월 단위 분할 모델 결과 비교\n")
cat("=====================================================\n\n")

# 상세 비교를 위한 데이터프레임 생성
coef_original <- coef(fit_original)
se_original <- sqrt(diag(vcov(fit_original)))

coef_split_detailed <- coef(fit_split_detailed)
se_split_detailed <- sqrt(diag(vcov(fit_split_detailed)))

results_df_detailed <- data.frame(
  variable = names(coef_original),
  coef_original = coef_original,
  coef_split_detailed = coef_split_detailed,
  se_original = se_original,
  se_split_detailed = se_split_detailed
)

cat("--- 계수 & 표준 오차 상세 비교 (소수점 15자리) ---\n")
print(results_df_detailed, digits = 15)

cat("\n--- 수치적 동일성 검사 (all.equal) ---\n")
cat("회귀계수(Coefficients) 동일 여부: ", all.equal(coef_original, coef_split_detailed), "\n")
cat("표준 오차(Standard Errors) 동일 여부: ", all.equal(se_original, se_split_detailed), "\n")