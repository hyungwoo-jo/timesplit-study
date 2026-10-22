library(survival)
library(dplyr)
library(Matrix)

set.seed(123)

# 동일한 데이터 생성 (manual_se_calculation.qmd와 동일)
N <- 30
age <- round(rnorm(N, mean = 65, sd = 10))
sex <- rbinom(N, 1, 0.5)
treatment <- rbinom(N, 1, 0.4)

# 경쟁위험 이벤트 시간 생성 (수정된 파라미터)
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

# Fine-Gray 변환
fg_data <- finegray(Surv(time, event) ~ ., data = sample_data, etype = "사건1")

cat("=== 데이터 확인 ===\n")
cat("Fine-Gray 가중치 범위:", range(fg_data$fgwt), "\n")
cat("고유 가중치 개수:", length(unique(fg_data$fgwt)), "\n")

# Cox 모델 적합
cox_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                   data = fg_data, robust = FALSE, weights = fgwt)

beta_hat <- cox_naive$coefficients
weights <- fg_data$fgwt
se_package_naive <- sqrt(diag(cox_naive$var))

cat("패키지 naive SE:", round(se_package_naive, 4), "\n")

# 수동 계산 함수들 (간단버전)
calculate_fisher_information_simple <- function(model_data, beta, weights = NULL) {
  if(is.null(weights)) weights <- rep(1, nrow(model_data))
  
  X <- model.matrix(~ age_centered + sex + treatment, data = model_data)
  X <- X[, -1]  # 절편 제거
  
  n <- nrow(X)
  p <- ncol(X)
  I_matrix <- matrix(0, p, p)
  
  # 각 사건 시점에서 Fisher Information 계산
  event_times <- sort(unique(model_data$fgstop[model_data$fgstatus == 1]))
  
  cat("\n=== Fisher Information 디버깅 ===\n")
  cat("사건 시점 개수:", length(event_times), "\n")
  cat("첫 5개 사건 시점:", round(head(event_times, 5), 2), "\n")
  
  for(i in seq_along(event_times)) {
    t <- event_times[i]
    
    # t 시점에서 위험집합
    risk_set <- which(model_data$fgstart < t & model_data$fgstop >= t)
    events_at_t <- which(model_data$fgstop == t & model_data$fgstatus == 1)
    
    if(length(risk_set) == 0 || length(events_at_t) == 0) next
    
    # 위험집합의 공변량과 가중치
    X_risk <- X[risk_set, , drop = FALSE]
    w_risk <- weights[risk_set]
    
    # 선형 예측자
    eta_risk <- as.vector(X_risk %*% beta)
    exp_eta <- exp(eta_risk)
    weighted_exp_eta <- w_risk * exp_eta
    
    S0 <- sum(weighted_exp_eta)
    
    if(S0 <= 0) {
      cat("경고: S0 <= 0 at time", t, "\n")
      next
    }
    
    # S1과 S2 계산
    S1 <- colSums(X_risk * (weighted_exp_eta / S0))
    
    S2 <- matrix(0, p, p)
    for(j in 1:length(risk_set)) {
      xj <- X_risk[j, ]
      prob_j <- weighted_exp_eta[j] / S0
      S2 <- S2 + prob_j * (xj %*% t(xj))
    }
    
    # 각 사건에 대해 기여분 추가
    n_events_at_t <- length(events_at_t)
    for(event_idx in events_at_t) {
      w_event <- weights[event_idx]
      contribution <- w_event * (S2 - S1 %*% t(S1))
      I_matrix <- I_matrix + contribution
    }
    
    # 첫 몇 개 시점 상세 정보
    if(i <= 3) {
      cat(sprintf("시점 %d (t=%.2f): 위험집합=%d, 사건=%d, S0=%.4f\n", 
                  i, t, length(risk_set), n_events_at_t, S0))
      cat("  S1:", round(S1, 4), "\n")
      cat("  기여분 trace:", round(sum(diag(contribution)), 6), "\n")
    }
  }
  
  cat("최종 I_matrix trace:", round(sum(diag(I_matrix)), 4), "\n")
  return(I_matrix)
}

# 수동 Fisher Information 계산
cat("\n=== 수동 Fisher Information 계산 ===\n")
I_manual <- calculate_fisher_information_simple(fg_data, beta_hat, weights)
var_manual <- solve(I_manual)
se_manual <- sqrt(diag(var_manual))

cat("수동 계산 naive SE:", round(se_manual, 4), "\n")

# 패키지와 비교
diff_se <- abs(se_package_naive - se_manual)
cat("\n=== 차이 분석 ===\n")
cat("SE 차이 (절댓값):", round(diff_se, 6), "\n")
cat("상대적 차이 (%):", round(100 * diff_se / se_package_naive, 2), "%\n")

# Cox model 내부 정보 확인
cat("\n=== Cox 모델 내부 정보 ===\n")
cat("Cox 모델 요소들:\n")
cat("  names:", paste(names(cox_naive), collapse = ", "), "\n")

if("imat" %in% names(cox_naive)) {
  cat("  Information matrix (imat) 존재\n")
  cat("  imat trace:", round(sum(diag(cox_naive$imat)), 4), "\n")
} 

if("var" %in% names(cox_naive)) {
  cat("  var matrix trace:", round(sum(diag(cox_naive$var)), 6), "\n")
}

# Variance matrix 직접 비교
cat("\nVariance Matrix 비교:\n")
cat("패키지 var matrix:\n")
print(round(cox_naive$var, 6))
cat("\n수동 계산 var matrix:\n")  
print(round(var_manual, 6))

cat("\nVar Matrix 차이:\n")
print(round(cox_naive$var - var_manual, 8))

# 개별 요소별 상대 오차
cat("\nVar Matrix 상대 오차 (%):\n")
rel_error <- 100 * abs(cox_naive$var - var_manual) / abs(cox_naive$var)
print(round(rel_error, 3))