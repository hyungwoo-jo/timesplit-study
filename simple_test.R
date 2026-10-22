library(survival)
library(jstable)
library(magrittr)
data <- mgus2
head(data)
data$etime <- with(data, ifelse(pstat==0, futime, ptime))
data$event <- with(data, ifelse(pstat==0, 2*death, 1))
data$event <- factor(data$event, 0:2, labels=c("censor", "pcm", "death"))
pdata <- finegray(Surv(etime, event) ~ ., data=data)
head(pdata)
class(pdata)
"fgstatus" %in% names(pdata)
pdata %>% names()
pdata[pdata$fgstatus == 1, ]

fgfit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age+sex,
               weight=fgwt, data=pdata, model = T)
fgfit_cluster <- coxph(Surv(fgstart, fgstop, fgstatus) ~ age+sex+cluster(id),
               weight=fgwt, data=pdata, model = T)
summary(fgfit)
summary(fgfit_cluster)



#############


# 1. 라이브러리 및 데이터 준비 (기존 코드와 동일)
library(survival)
library(cmprsk) # cmprsk 패키지 로드
data <- mgus2
data$etime <- with(data, ifelse(pstat == 0, futime, ptime))
data$event <- with(data, ifelse(pstat == 0, 2 * death, 1))

data$event_num <- as.numeric(factor(data$event, 0:2)) - 1


cov_matrix <- as.matrix(data[, c("age", "sex")])

cov_matrix2 <- model.matrix(~ age + sex, data = data)[, -1] 


crr_fit <- crr(ftime = data$etime,
               fstatus = data$event_num,
               cov1 = cov_matrix2,
               failcode = 1,
               cencode = 0)

summary(crr_fit)
