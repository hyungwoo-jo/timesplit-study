library(survival)

# 간단한 테스트 데이터
test <- lung[1:20, ]
test$id <- 1:20

# cluster 문법 테스트
try({
  model1 <- coxph(Surv(time, status) ~ age + sex, data = test, cluster = test$id)
  print("cluster = 작동")
})

try({
  model2 <- coxph(Surv(time, status) ~ age + sex, data = test, id = test$id)
  print("id = 작동")
})

try({
  model3 <- coxph(Surv(time, status) ~ age + sex + cluster(id), data = test)
  print("cluster(id) 작동")
})

# survival 패키지 버전 확인
cat("Survival 패키지 버전:", packageVersion("survival"), "\n")