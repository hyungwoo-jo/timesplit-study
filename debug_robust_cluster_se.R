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

cat("=== 패키지에서 Robust SE 시도 ===\n")

# R 패키지의 robust SE 계산 시도 (다양한 방법)
try({
  cox_robust_pkg <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                          data = fg_data, weights = fgwt, robust = TRUE)
  se_robust_pkg <- sqrt(diag(cox_robust_pkg$var))
  cat("패키지 robust SE 성공:", round(se_robust_pkg, 4), "\n")
}, silent = FALSE)

# cluster 방법 시도
try({
  cox_cluster_pkg <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                           data = fg_data, weights = fgwt, cluster = fg_data$id)
  se_cluster_pkg <- sqrt(diag(cox_cluster_pkg$var))
  cat("패키지 cluster SE 성공:", round(se_cluster_pkg, 4), "\n")
}, silent = FALSE)

# 일반 cox 모델 (비교용)
cox_naive <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age_centered + sex + treatment, 
                   data = fg_data, weights = fgwt, robust = FALSE)
beta_hat <- cox_naive$coefficients
weights <- fg_data$fgwt

cat("\n패키지 naive SE:", round(sqrt(diag(cox_naive$var)), 4), "\n")

# 수동 Score Functions 계산
calculate_score_functions <- function(model_data, beta, weights = NULL) {
  if(is.null(weights)) weights <- rep(1, nrow(model_data))
  
  X <- model.matrix(~ age_centered + sex + treatment, data = model_data)
  X <- X[, -1]  # 절편 제거
  
  n <- nrow(X)
  p <- ncol(X)
  scores <- matrix(0, n, p)
  
  event_times <- sort(unique(model_data$fgstop[model_data$fgstatus == 1]))
  
  cat("\n=== Score Function 디버깅 ===\n")
  cat("총 관측값 수:", n, "\n")
  cat("사건 시점 수:", length(event_times), "\n")
  
  for(i in seq_along(event_times)) {
    t <- event_times[i]
    
    risk_set <- which(model_data$fgstart < t & model_data$fgstop >= t)
    events_at_t <- which(model_data$fgstop == t & model_data$fgstatus == 1)
    
    if(length(risk_set) == 0 || length(events_at_t) == 0) next
    
    X_risk <- X[risk_set, , drop = FALSE]
    w_risk <- weights[risk_set]
    
    eta_risk <- as.vector(X_risk %*% beta)
    exp_eta <- exp(eta_risk)
    weighted_exp_eta <- w_risk * exp_eta
    
    S0 <- sum(weighted_exp_eta)
    if(S0 <= 0) next
    
    S1 <- colSums(X_risk * (weighted_exp_eta / S0))
    
    # 각 사건 발생자에 대해 score 기여분 계산
    for(event_idx in events_at_t) {
      x_event <- X[event_idx, ]
      w_event <- weights[event_idx]
      
      score_contrib <- w_event * (x_event - S1)
      scores[event_idx, ] <- scores[event_idx, ] + score_contrib
    }
    
    # 첫 몇 시점 디버깅
    if(i <= 2) {
      cat(sprintf("시점 %d: 사건자 %s에 대한 score 기여분\n", i, paste(events_at_t, collapse=",")))
      for(event_idx in events_at_t) {
        score_contrib <- w_event * (X[event_idx, ] - S1)
        cat(sprintf("  개체 %d: score = %.4f, %.4f, %.4f\n", 
                    event_idx, score_contrib[1], score_contrib[2], score_contrib[3]))
      }
    }
  }
  
  # Score functions 요약
  cat("Score functions 요약:\n")
  cat("  비영구조 score 개수:", sum(rowSums(abs(scores)) > 1e-10), "\n")
  cat("  Score 제곱합:", round(colSums(scores^2), 4), "\n")
  
  return(scores)
}

# Score functions 계산
scores <- calculate_score_functions(fg_data, beta_hat, weights)

# Fisher Information (이미 정확함을 확인함)
calculate_fisher_info <- function(model_data, beta, weights = NULL) {
  if(is.null(weights)) weights <- rep(1, nrow(model_data))
  
  X <- model.matrix(~ age_centered + sex + treatment, data = model_data)
  X <- X[, -1]
  
  p <- ncol(X)
  I_matrix <- matrix(0, p, p)
  
  event_times <- sort(unique(model_data$fgstop[model_data$fgstatus == 1]))
  
  for(t in event_times) {
    risk_set <- which(model_data$fgstart < t & model_data$fgstop >= t)
    events_at_t <- which(model_data$fgstop == t & model_data$fgstatus == 1)
    
    if(length(risk_set) == 0 || length(events_at_t) == 0) next
    
    X_risk <- X[risk_set, , drop = FALSE]
    w_risk <- weights[risk_set]
    
    eta_risk <- as.vector(X_risk %*% beta)
    exp_eta <- exp(eta_risk)
    weighted_exp_eta <- w_risk * exp_eta
    
    S0 <- sum(weighted_exp_eta)
    if(S0 <= 0) next
    
    S1 <- colSums(X_risk * (weighted_exp_eta / S0))
    
    S2 <- matrix(0, p, p)
    for(j in 1:length(risk_set)) {
      xj <- X_risk[j, ]
      prob_j <- weighted_exp_eta[j] / S0
      S2 <- S2 + prob_j * (xj %*% t(xj))
    }
    
    for(event_idx in events_at_t) {
      w_event <- weights[event_idx]
      I_matrix <- I_matrix + w_event * (S2 - S1 %*% t(S1))
    }
  }
  
  return(I_matrix)
}

I_matrix <- calculate_fisher_info(fg_data, beta_hat, weights)
bread <- solve(I_matrix)

# Robust SE (Sandwich)
meat_robust <- t(scores) %*% scores
var_robust <- bread %*% meat_robust %*% bread
se_robust_manual <- sqrt(diag(var_robust))

cat("\n=== Robust SE 비교 ===\n")
cat("수동 계산 robust SE:", round(se_robust_manual, 4), "\n")

# Cluster SE (개체별 집계)
cat("\n=== Cluster SE 계산 ===\n")

# 개체별로 score 집계
fg_data$row_id <- 1:nrow(fg_data)
cluster_scores <- fg_data %>%
  mutate(
    score1 = scores[, 1],
    score2 = scores[, 2], 
    score3 = scores[, 3]
  ) %>%
  group_by(id) %>%
  summarise(
    cluster_score1 = sum(score1),
    cluster_score2 = sum(score2),
    cluster_score3 = sum(score3),
    .groups = "drop"
  )

clustered_score_matrix <- as.matrix(cluster_scores[, c("cluster_score1", "cluster_score2", "cluster_score3")])

cat("클러스터 개수 (고유 개체):", nrow(clustered_score_matrix), "\n")
cat("개체별 집계된 score 제곱합:", round(colSums(clustered_score_matrix^2), 4), "\n")

# Cluster meat matrix
meat_cluster <- t(clustered_score_matrix) %*% clustered_score_matrix
var_cluster <- bread %*% meat_cluster %*% bread
se_cluster_manual <- sqrt(diag(var_cluster))

cat("수동 계산 cluster SE:", round(se_cluster_manual, 4), "\n")

# 비교 요약
cat("\n=== 최종 비교 ===\n")
comparison <- data.frame(
  Method = c("Naive", "Robust (manual)", "Cluster (manual)"),
  SE_var1 = round(c(sqrt(diag(cox_naive$var))[1], se_robust_manual[1], se_cluster_manual[1]), 4),
  SE_var2 = round(c(sqrt(diag(cox_naive$var))[2], se_robust_manual[2], se_cluster_manual[2]), 4),
  SE_var3 = round(c(sqrt(diag(cox_naive$var))[3], se_robust_manual[3], se_cluster_manual[3]), 4)
)
print(comparison)

# Meat matrix 비교
cat("\n=== Meat Matrix 분석 ===\n")
cat("Robust meat trace:", round(sum(diag(meat_robust)), 4), "\n")
cat("Cluster meat trace:", round(sum(diag(meat_cluster)), 4), "\n")
cat("Meat matrix 차이 (Frobenius norm):", round(norm(meat_robust - meat_cluster, "F"), 4), "\n")