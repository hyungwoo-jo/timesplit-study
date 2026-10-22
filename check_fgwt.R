library(survival)
library(dplyr)

set.seed(123)

# 동일한 데이터 생성
N <- 30
age <- round(rnorm(N, mean = 65, sd = 10))
sex <- rbinom(N, 1, 0.5)
treatment <- rbinom(N, 1, 0.4)

# 경쟁위험 이벤트 시간 생성
lambda1 <- 0.02 * exp(0.03 * (age-65) + 0.6 * sex - 0.8 * treatment)  # 사건1 
lambda2 <- 0.015 * exp(0.01 * (age-65) - 0.4 * sex + 0.4 * treatment) # 사건2

time1 <- rexp(N, rate = lambda1)
time2 <- rexp(N, rate = lambda2)
censor_time <- runif(N, min = 40, max = 100)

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

cat("=== 원본 데이터 이벤트 분포 ===\n")
print(table(sample_data$event))

# Fine-Gray 변환
fg_data <- finegray(Surv(time, event) ~ ., data = sample_data, etype = "사건1")

cat("\n=== Fine-Gray 가중치 분석 ===\n")
cat("가중치 범위:", range(fg_data$fgwt), "\n")
cat("고유 가중치 개수:", length(unique(fg_data$fgwt)), "\n")
cat("가중치 요약:\n")
print(summary(fg_data$fgwt))

cat("\n=== 가중치 분포 ===\n")
weight_counts <- table(fg_data$fgwt)
print(head(weight_counts, 10))

# 가중치가 1이 아닌 개체들 확인
non_one_weights <- fg_data[fg_data$fgwt != 1, ]
cat("\n가중치가 1이 아닌 개체 수:", nrow(non_one_weights), "\n")

if(nrow(non_one_weights) > 0) {
  cat("가중치가 1이 아닌 개체들:\n")
  print(head(non_one_weights))
} else {
  cat("모든 가중치가 1입니다!\n")
}

# Fine-Gray 데이터 구조 확인
cat("\n=== Fine-Gray 데이터 구조 ===\n")
cat("컬럼명:", paste(colnames(fg_data), collapse = ", "), "\n")
cat("데이터 크기:", nrow(fg_data), "x", ncol(fg_data), "\n")

# 사건 유형별 가중치 분포 (원본 데이터와 조인)
fg_with_orig_event <- fg_data %>%
  left_join(sample_data %>% select(id, orig_event = event), by = "id")

event_weight_summary <- fg_with_orig_event %>%
  group_by(orig_event) %>%
  summarise(
    개체수 = n(),
    평균가중치 = mean(fgwt),
    최소가중치 = min(fgwt),
    최대가중치 = max(fgwt),
    고유가중치수 = length(unique(fgwt)),
    .groups = "drop"
  )
cat("사건 유형별 가중치 분포:\n")
print(event_weight_summary)

# 왜 가중치가 1인지 분석 - 경쟁위험이 너무 적을 수도 있음
cat("\n=== 잠재적 원인 분석 ===\n")
cat("사건1 (관심사건) 비율:", mean(sample_data$event == "사건1"), "\n")
cat("사건2 (경쟁사건) 비율:", mean(sample_data$event == "사건2"), "\n") 
cat("중도절단 비율:", mean(sample_data$event == "중도절단"), "\n")

# 만약 경쟁사건이 너무 적다면 다른 파라미터로 시도
cat("\n=== 경쟁사건을 더 많이 만드는 시뮬레이션 ===\n")

# 경쟁사건을 더 많이 발생시키는 파라미터
lambda1_new <- 0.01 * exp(0.02 * (age-65) + 0.3 * sex - 0.5 * treatment)  
lambda2_new <- 0.02 * exp(0.01 * (age-65) - 0.2 * sex + 0.6 * treatment)  # 경쟁사건 증가

time1_new <- rexp(N, rate = lambda1_new)
time2_new <- rexp(N, rate = lambda2_new)
censor_time_new <- runif(N, min = 50, max = 150)

observed_time_new <- pmin(time1_new, time2_new, censor_time_new)
event_type_new <- ifelse(observed_time_new == time1_new, 1,
                        ifelse(observed_time_new == time2_new, 2, 0))

sample_data_new <- data.frame(
  id = 1:N,
  time = observed_time_new,
  event = factor(event_type_new, levels = c(0, 1, 2), 
                 labels = c("중도절단", "사건1", "사건2")),
  age_centered = age - 65,
  sex = sex,
  treatment = treatment
)

cat("새로운 시뮬레이션 이벤트 분포:\n")
print(table(sample_data_new$event))

fg_data_new <- finegray(Surv(time, event) ~ ., data = sample_data_new, etype = "사건1")

cat("\n새로운 시뮬레이션 가중치 분석:\n")
cat("가중치 범위:", range(fg_data_new$fgwt), "\n")
cat("고유 가중치 개수:", length(unique(fg_data_new$fgwt)), "\n")
cat("가중치 요약:\n")
print(summary(fg_data_new$fgwt))