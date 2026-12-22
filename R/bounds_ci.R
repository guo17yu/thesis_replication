# Pointwise Wald intervals for the two endpoints, treating records as independent.
# With the same design and intercept, the logit scores balance every column
# (including the fitted linear mean). OLS residuals sum to zero among respondents.
# Hence the regression endpoints equal the direct means up to solver tolerance.
endpoint_ci <- function(tab, records, by_age=FALSE) {
  out <- matrix(NA_real_, nrow(tab), 4L,
                dimnames=list(NULL,c("lower_ci_low","lower_ci_high","upper_ci_low","upper_ci_high")))
  for (j in seq_len(nrow(tab))) {
    z <- records
    cap <- CFG$b
    if (by_age) {
      z <- records[records$report_age_group == tab$age_group[j], ]
    } else {
      if (startsWith(tab$method[j],"Conditional JMS")) next
      if (is.finite(tab$cap[j])) cap <- tab$cap[j]
    }
    lo <- ifelse(z$R_lac == 0, z$lac, CFG$a)
    hi <- ifelse(z$R_lac == 0, z$lac, ifelse(z$R_ddim == 1, cap, CFG$b))
    stopifnot(length(lo)>1L, abs(mean(lo)-tab$lower[j])<1e-6,
              abs(mean(hi)-tab$upper[j])<1e-6)
    delta <- qnorm(c(.025,.975))/sqrt(nrow(z))
    out[j,] <- c(tab$lower[j]+delta*sd(lo),tab$upper[j]+delta*sd(hi))
  }
  cbind(tab,as.data.frame(out))
}
