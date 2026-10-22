library(survival)

set.seed(1)
n <- 200
id <- 1:n
time <- rexp(n, 0.1)
status <- sample(0:2, n, replace=TRUE, prob=c(0.2, 0.6, 0.2)) # 0=censor, 1=interest, 2=competing
x1 <- rnorm(n)

df <- data.frame(id=id, time=time, status=status, x1=x1)
df$status <-as.factor(as.character(df$status))
fg <- finegray(Surv(time, status) ~ x1 + id, data=df, etype=1)
# 원본 모델
m1 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ x1 + cluster(id),
            weight=fgwt, data=fg)
m2 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ x1 + cluster(id),
            weight=fgwt, data=fg)

# 시간 세분화: 각 row를 중간에 임의로 쪼갬
split_fg <- do.call(rbind, lapply(split(fg, fg$id), function(d) {
  mid <- (d$fgstart + d$fgstop) / 2
  if(nrow(d) == 1 && d$fgstop - d$fgstart > 0.1) {
    r1 <- d; r1$fgstop <- mid
    r2 <- d; r2$fgstart <- mid
    rbind(r1, r2)
  } else d
}))

m1_split <- coxph(Surv(fgstart, fgstop, fgstatus) ~ x1 + cluster(id),
                  weight=fgwt, data=split_fg)
m2_split <- coxph(Surv(fgstart, fgstop, fgstatus) ~ x1,
                  weight=fgwt, data=split_fg)

# 비교
rbind(
  original_cluster = sqrt(diag(vcov(m1))),
  original_row     = sqrt(diag(vcov(m2))),
  split_cluster    = sqrt(diag(vcov(m1_split))),
  split_row        = sqrt(diag(vcov(m2_split)))
)
