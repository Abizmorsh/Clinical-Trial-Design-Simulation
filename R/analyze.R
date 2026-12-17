# Independent analysis of the included synthetic example (not real patient data).
# From repository root: Rscript R/analyze.R
library(survival)
d <- read.csv("data/synthetic_trial.csv")
expected <- read.csv("results/example_analysis.csv")
design <- read.csv("results/design.csv")
stopifnot(nrow(d)==design$total_n, sum(d$arm)==nrow(d)/2,
          sum(d$event)==expected$events, all(d$event %in% 0:1))
# Schoenfeld event target for allocation 1:1.
D <- ceiling((qnorm(1-design$alpha/2)+qnorm(design$target_power))^2 /
             (0.25*log(design$design_hr)^2))
stopifnot(D==design$required_events)
km <- survfit(Surv(time_month,event)~arm,data=d)
lr <- survdiff(Surv(time_month,event)~arm,data=d)
p <- pchisq(lr$chisq,1,lower.tail=FALSE)
fit <- coxph(Surv(time_month,event)~arm,data=d,ties="breslow")
print(km); print(lr); print(summary(fit)); print(cox.zph(fit))
stopifnot(abs(exp(coef(fit))-expected$hr)<1e-5,
          abs(p-expected$logrank_p)<1e-6,
          max(abs(exp(confint(fit))-c(expected$ci_lower,expected$ci_upper)))<1e-5)
cat("Cross-platform example estimates matched Python.\n")
