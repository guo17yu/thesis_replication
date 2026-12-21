# ==================== Cell 11 ====================
# Repairs start here using the existing dataset_DX without rereading or recleaning raw data.
CFG <- list(output_dir="revised_results", a=.1, b=5.8,
  cap_grid=c(2,2.5,3), auxiliary_independence_assumed=TRUE,
  missing_distribution_support_assumed=TRUE,
  bootstrap_B=1000L,cells=100L,refine_factor=2L,seed=1909L,
  Z=c("age","sex","dx1_category","MEWS"))
dir.create(CFG$output_dir,recursive=TRUE,showWarnings=FALSE)
put <- function(x,name) write.csv(x,file.path(CFG$output_dir,name),row.names=FALSE,fileEncoding="UTF-8")
# Create a common comparison cohort without overwriting dataset_DX; the target concerns the Z-complete population.
keep <- complete.cases(dataset_DX[,CFG$Z,drop=FALSE])
analysis <- droplevels(dataset_DX[keep,])
# Retain original data row numbers for subsequent model diagnostics.
analysis$row_id <- which(keep)
print(data.frame(cohort=c("original","Z_complete"),N=c(nrow(dataset_DX),nrow(analysis)),
  missing_lac=c(sum(dataset_DX$R_lac),sum(analysis$R_lac))))
put(data.frame(original_row=which(!keep)),"excluded_covariate_rows.csv")
if (!any(analysis$R_lac==0) || !any(analysis$R_lac==1)) stop("Both lactate response groups are needed.")
obsL <- droplevels(analysis[analysis$R_lac==0,])
analysis$age_group <- cut(analysis$age,c(-Inf,40,65,Inf),labels=c("<=40","41-65",">65"))
print(summary(analysis$lac))
# a,b bound missing-group means; conditional and JMS methods impose these bounds within their missing strata.
support_ready <- length(CFG$a)==1L && length(CFG$b)==1L &&
  is.finite(CFG$a) && is.finite(CFG$b) && CFG$a<CFG$b
bounds_ready <- support_ready

# Check consistency of missingness indicators without changing or deleting LAC values.
stopifnot(!anyNA(analysis$R_lac), !anyNA(analysis$R_ddim),
  all(analysis$R_lac %in% c(0,1)), all(analysis$R_ddim %in% c(0,1)),
  all((analysis$R_lac==1)==is.na(analysis$lac)),
  all(is.finite(analysis$lac[analysis$R_lac==0])))

# Observed values outside the assumed missing-group range are logged, not used to skip bounds.
outside <- rep(FALSE,nrow(analysis))
if (bounds_ready) {
  outside <- !is.na(analysis$lac) & (analysis$lac<CFG$a | analysis$lac>CFG$b)
  cat("Observed LAC outside assumed missing-group range:",sum(outside),"\n")
} else {
  message("Bounds deferred: specify finite missing-group limits CFG$a < CFG$b in Cell 11.")
}

# Regression significance describes adjusted associations in the specified sample, not graph validity or causal direction.
fit_binary <- function(formula, data) {
  mf <- model.frame(formula,data=data,na.action=na.fail)
  if (length(unique(model.response(mf)))<2) stop("Binary response has only one class.")
  fit <- glm(formula,data=data,family=binomial(),na.action=na.fail,control=glm.control(maxit=100))
  if (!fit$converged || fit$boundary || any(!is.finite(coef(fit)))) stop("Logistic fit failed, is rank deficient, or reached a boundary.")
  fit
}

causal_data <- analysis[!is.na(analysis$outcome),]
cat("Outcome analysis N:",nrow(causal_data),"; excluded missing outcomes:",sum(is.na(analysis$outcome)),"\n")

# The point estimate and every bootstrap replicate use exactly the same model and standardization function.
risk_contrast <- function(d) {
  fit <- fit_binary(outcome ~ ddim + age + MEWS,d[d$R_ddim==0,])
  d0 <- d; d1 <- d; d0$ddim <- .5; d1$ddim <- 4
  r0 <- predict(fit,newdata=d0,type="response")
  r1 <- predict(fit,newdata=d1,type="response")
  if (any(!is.finite(c(r0,r1)))) stop("Nonfinite standardization predictions.")
  mean(r1-r0)
}
point <- tryCatch(risk_contrast(causal_data),error=function(e) {message(conditionMessage(e)); NA_real_})
if (is.finite(point)) {
  set.seed(CFG$seed)
  reps <- rep(NA_real_,CFG$bootstrap_B); failures <- character(CFG$bootstrap_B)
  for (i in seq_len(CFG$bootstrap_B)) {
    fit <- tryCatch(risk_contrast(causal_data[sample.int(nrow(causal_data),replace=TRUE),]),error=function(e)e)
    if (inherits(fit,"error")) failures[i] <- conditionMessage(fit) else reps[i] <- fit
  }
  ci <- c(NA_real_,NA_real_)
  if (CFG$bootstrap_B>=200 && all(is.finite(reps))) ci <- quantile(reps,c(.025,.975),names=FALSE)
  if (any(!is.finite(reps))) warning("Bootstrap failures occurred; no percentile interval is reported. Inspect diagnostics.")
  result <- data.frame(estimand="Model-standardized risk difference: DDIM 4 vs 0.5",
    estimate=point,lower=ci[1],upper=ci[2],successful=sum(is.finite(reps)),requested=CFG$bootstrap_B)
  print(result); put(result,"standardized_risk_contrast.csv")
  put(data.frame(replicate=seq_along(reps),estimate=reps,error=failures),"outcome_bootstrap.csv")
}


# ==================== Cell 12 ====================
bounds_results <- NULL
if (bounds_ready) {
  N <- nrow(analysis); pm <- mean(analysis$R_lac)
  # The observed contribution retains all measured values, including genuine extremes.
  Aobs <- sum(analysis$lac[analysis$R_lac==0])/N
  p00 <- mean(analysis$R_lac==0 & analysis$R_ddim==0)
  p01 <- mean(analysis$R_lac==0 & analysis$R_ddim==1)
  p10 <- mean(analysis$R_lac==1 & analysis$R_ddim==0)
  p11 <- mean(analysis$R_lac==1 & analysis$R_ddim==1)
  lac_min <- CFG$a; lac_max <- CFG$b
  mean_observed_lac <- mean(analysis$lac,na.rm=TRUE)
  p_missing_lac <- pm
  uncond_L <- Aobs+lac_min*pm; uncond_U <- Aobs+lac_max*pm
  uncond_width <- uncond_U-uncond_L
  ML <- uncond_L; MU <- uncond_U
  # JMS assumes that each of the two LAC-missing stratum means lies in [a,b].
  JL <- Aobs+CFG$a*(p10+p11); JU <- Aobs+CFG$b*(p10+p11)
  stopifnot(abs(ML-JL)<1e-10,abs(MU-JU)<1e-10)
  bounds_results <- data.frame(method=c("Manski","Standard JMS"),cap=NA_real_,lower=c(ML,JL),upper=c(MU,JU))
  # Each cap is an additional upper-mean scenario for m11; m11 <= m10 may also be imposed.
  caps <- CFG$cap_grid[is.finite(CFG$cap_grid) & CFG$cap_grid>=CFG$a & CFG$cap_grid<CFG$b]
  if (length(caps)) bounds_results <- rbind(bounds_results,data.frame(
    method="Restricted JMS: assumed mean cap",cap=caps,lower=ML,upper=Aobs+CFG$b*p10+caps*p11))
  bounds_results$width <- bounds_results$upper-bounds_results$lower
  print(bounds_results)
  print(data.frame(pattern=c("00","01","10","11"),probability=c(p00,p01,p10,p11)))
} else cat("Cell12 skipped: specify finite missing-group limits a < b in Cell11.\n")
