library(survival)
library(dplyr)

set.seed(123)

# 동일한 데이터 생성
N <- 30
age <- round(rnorm(N, mean = 65, sd = 10))
sex <- rbinom(N, 1, 0.5)
treatment <- rbinom(N, 1, 0.4)

lambda1 <- 0.01 * exp(0.02 * (age-65) + 0.3 * sex - 0.5 * treatment)  
lambda2 <- 0.02 * exp(0.01 * (age-65) - 0.2 * sex + 0.6 * treatment)  

time1 <- rexp(N, rate = lambda1)
time2 <- rexp(N, rate = lambda2)
censor_time <- runif(N, min = 50, max = 150)

observed_time <- pmin(time1, time2, censor_time)
event_type <- ifelse(observed_time == time1, 1,
                     ifelse(observed_time == time2, 2, 0))

sample_data <- data.frame(
  id = 1:N,
  time = observed_time,
  event = factor(event_type, levels = c(0, 1, 2), 
                 labels = c("중도절단", "사건1", "사건2")),
  age_centered = age - 65,
  sex = sex,
  treatment = treatment
)

fg_data <- finegray(Surv(time, event) ~ ., data = sample_data, etype = "사건1")

cat("=== R 패키지 SE 계산 (정확한 방법) ===\n")

# 1. Naive SE 
cox_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                   data = fg_data, weights = fgwt, robust = FALSE)
se_naive <- sqrt(diag(cox_naive$var))
cat("1. Naive SE:", round(se_naive, 4), "\n")

# 2. Cluster SE (정확한 문법)
cox_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                     data = fg_data, weights = fgwt, cluster = fg_data$id)
se_cluster <- sqrt(diag(cox_cluster$var))
cat("2. Cluster SE:", round(se_cluster, 4), "\n")

# 3. Robust SE - cluster 없이는 안되는 것 같으니 다른 방법 시도
cat("\n=== Robust SE 시도 (여러 방법) ===\n")

# 방법 1: robust = TRUE만 사용
cat("방법 1: robust = TRUE\n")
try({
  cox_robust1 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                       data = fg_data, weights = fgwt, robust = TRUE)
  se_robust1 <- sqrt(diag(cox_robust1$var))
  cat("  성공:", round(se_robust1, 4), "\n")
}, silent = TRUE)

# 방법 2: id를 명시적으로 제공
cat("방법 2: id 파라미터 사용\n")
try({
  cox_robust2 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                       data = fg_data, weights = fgwt, robust = TRUE, id = fg_data$id)
  se_robust2 <- sqrt(diag(cox_robust2$var))
  cat("  성공:", round(se_robust2, 4), "\n")
}, silent = TRUE)

# 방법 3: 모든 개체에 고유 ID (robust SE를 강제로)
fg_data_unique_id <- fg_data
fg_data_unique_id$unique_id <- 1:nrow(fg_data_unique_id)

cat("방법 3: 고유 ID 생성\n")
try({
  cox_robust3 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                       data = fg_data_unique_id, weights = fgwt, robust = TRUE, 
                       cluster = fg_data_unique_id$unique_id)
  se_robust3 <- sqrt(diag(cox_robust3$var))
  cat("  성공:", round(se_robust3, 4), "\n")
}, silent = TRUE)

# 방법 4: sandwich 패키지 사용
cat("방법 4: sandwich 패키지\n")
if(require(sandwich, quietly = TRUE)) {
  try({
    cox_for_sandwich <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                              data = fg_data, weights = fgwt, robust = FALSE)
    # sandwich 추정량 계산
    robust_vcov <- vcovHC(cox_for_sandwich)
    se_robust4 <- sqrt(diag(robust_vcov))
    cat("  성공:", round(se_robust4, 4), "\n")
  }, silent = TRUE)
} else {
  cat("  sandwich 패키지가 없습니다\n")
}

# 실제 차이 확인
cat("\n=== 패키지 SE들 간 비교 ===\n")
cat("Naive vs Cluster SE:\n")
cat("  차이:", round(abs(se_naive - se_cluster), 4), "\n")
cat("  상대차이 (%):", round(100 * abs(se_naive - se_cluster) / se_naive, 2), "%\n")

# 각 방법들의 variance matrix도 확인
cat("\n=== Variance Matrix 비교 ===\n")
cat("Naive var matrix:\n")
print(round(cox_naive$var, 6))
cat("\nCluster var matrix:\n")
print(round(cox_cluster$var, 6))

if(exists("robust_vcov")) {
  cat("\nSandwich var matrix:\n")
  print(round(robust_vcov, 6))
}

# 최종 정리
cat("\n=== 최종 패키지 SE 결과 ===\n")
result_df <- data.frame(
  Method = c("Naive", "Cluster"),
  SE1 = round(c(se_naive[1], se_cluster[1]), 4),
  SE2 = round(c(se_naive[2], se_cluster[2]), 4),
  SE3 = round(c(se_naive[3], se_cluster[3]), 4)
)

if(exists("se_robust4")) {
  result_df <- rbind(result_df, data.frame(Method = "Sandwich", SE1 = round(se_robust4[1], 4), 
                                          SE2 = round(se_robust4[2], 4), SE3 = round(se_robust4[3], 4)))
}

print(result_df)