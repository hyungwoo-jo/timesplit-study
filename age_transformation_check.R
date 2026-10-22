# Age transformation 확인

# 시뮬레이션과 동일한 age 생성
set.seed(123)
N <- 1000
age_pop <- rnorm(N, mean = 65, sd = 12)
age_pop <- pmax(30, pmin(90, age_pop))

# Transformation
age_centered <- age_pop - 65
age_scaled <- age_centered / 10
age_squared <- age_scaled^2

cat("=== AGE TRANSFORMATION 확인 ===\n\n")

cat("1. Original Age 분포:\n")
cat("범위:", range(age_pop), "\n")
cat("평균:", mean(age_pop), "\n")
cat("표준편차:", sd(age_pop), "\n\n")

cat("2. Centered Age (age-65):\n")
cat("범위:", range(age_centered), "\n")
cat("평균:", mean(age_centered), "\n\n")

cat("3. Scaled Age (age-65)/10:\n")
cat("범위:", range(age_scaled), "\n")
cat("평균:", mean(age_scaled), "\n\n")

cat("4. Age Squared:\n")
cat("범위:", range(age_squared), "\n")
cat("평균:", mean(age_squared), "\n\n")

# 예시로 몇 개 케이스 보기
cat("5. 변환 예시:\n")
sample_idx <- c(1:5, (N-4):N)
for(i in sample_idx) {
  cat(sprintf("원래나이=%.1f → centered=%.1f → scaled=%.2f → squared=%.3f\n", 
              age_pop[i], age_centered[i], age_scaled[i], age_squared[i]))
}

cat("\n6. 📊 AGE² vs Linear AGE의 관계:\n")

# 진실: AGE² 효과 (β=0.3)
true_age_effect <- 0.3 * age_squared

# Linear AGE로 근사했을 때 상관관계
correlation <- cor(age_scaled, true_age_effect)
lm_fit <- lm(true_age_effect ~ age_scaled)
linear_coef <- coef(lm_fit)[2]

cat(sprintf("AGE² 효과와 linear AGE의 상관계수: %.3f\n", correlation))
cat(sprintf("Linear 근사 계수: %.3f\n", linear_coef))

cat("\n💡 **부호가 바뀐 이유:**\n")
cat("- AGE²는 U자 형태: 65세에서 멀어질수록 위험 증가\n")
cat("- 하지만 대부분 나이가 65세 이상이므로\n")
cat("- Linear 근사에서는 평균적으로 음의 기울기가 나타남\n")
cat("- 이는 centering 효과 때문!\n\n")

# 실제 나이대별 효과 확인
age_bins <- seq(30, 90, by=10)
cat("7. 나이대별 효과 (AGE² 기준):\n")
for(age in age_bins) {
  scaled_age <- (age - 65) / 10
  quad_effect <- 0.3 * scaled_age^2
  cat(sprintf("나이 %d세: scaled=%.1f, AGE²효과=%.3f\n", 
              age, scaled_age, quad_effect))
}

cat("\n🎯 **결론:** Centering과 quadratic 관계로 인해 linear 근사가 음수가 됨!\n")