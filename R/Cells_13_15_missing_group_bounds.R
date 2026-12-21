# ==================== Cell 13 ====================
# Support sessions that ran the previous Cell 11; IDs refer to original dataset_DX rows.
if (!("row_id" %in% names(analysis))) analysis$row_id <- which(keep)
if (bounds_ready) {
  model_mu <- lm(reformulate(CFG$Z,"lac"),data=obsL,na.action=na.fail)
  model_pi <- fit_binary(reformulate(CFG$Z,"R_lac"),analysis)
  mu <- predict(model_mu,newdata=analysis)
  pi <- predict(model_pi,newdata=analysis,type="response")
  if (any(!is.finite(c(mu,pi)))) stop("Nonfinite conditional predictions.")
  diagnostic <- data.frame(row_id=analysis$row_id,mu_hat=mu,pi_hat=pi,outside_missing_mean_range=mu<CFG$a | mu>CFG$b)
  put(diagnostic,"conditional_regression_predictions.csv")
  stopifnot(abs(mean(pi)-pm)<1e-7)
  # mu estimates observed-group means and need not lie within the missing-group mean range.
  {
    # Retain the original prediction and endpoint names without clipping fitted means.
    mu_hat <- mu; pi_hat <- pi
    L_i <- mu_hat*(1-pi_hat)+CFG$a*pi_hat
    U_i <- mu_hat*(1-pi_hat)+CFG$b*pi_hat
    cond_L <- mean(L_i); cond_U <- mean(U_i)
    cond_width <- cond_U-cond_L
    CL <- cond_L; CU <- cond_U
    stopifnot(abs((CU-CL)-(MU-ML))<1e-6)
    bounds_results <- rbind(bounds_results,data.frame(method="Regression conditional",cap=NA_real_,lower=CL,upper=CU,width=CU-CL))
    print(tail(bounds_results,1))
  }
} else cat("Cell13 skipped: missing-group limits not specified.\n")


# ==================== Cell 14 ====================
if (bounds_ready) {
  age_bounds <- analysis %>% group_by(age_group) %>% summarise(
    n=n(),p_missing=mean(R_lac),observed_contribution=sum(lac,na.rm=TRUE)/n(),.groups="drop") %>%
    mutate(group_weight=n/sum(n),lower=observed_contribution+CFG$a*p_missing,
           upper=observed_contribution+CFG$b*p_missing,width=upper-lower)
  weighted_L <- sum(age_bounds$group_weight*age_bounds$lower)
  weighted_U <- sum(age_bounds$group_weight*age_bounds$upper)
  weighted_width <- weighted_U-weighted_L
  WL <- weighted_L; WU <- weighted_U
  stopifnot(abs(WL-ML)<1e-10,abs(WU-MU)<1e-10)
  print(age_bounds); print(data.frame(weighted_lower=WL,weighted_upper=WU,global_lower=ML,global_upper=MU))
  put(age_bounds,"age_group_bounds.csv")
} else cat("Cell14 skipped: missing-group limits not specified.\n")


# ==================== Cell 15 ====================
# Method four additionally assumes missing-group distributions given Z are supported on [a,b]; mean bounds alone are insufficient.
if (bounds_ready && isTRUE(CFG$auxiliary_independence_assumed) &&
    isTRUE(CFG$missing_distribution_support_assumed)) {
# Compute LP endpoints via convex hulls for one binary auxiliary moment, without an optimization package.
lower_envelope <- function(x,y,q,tol=1e-10) {
  if (any(!is.finite(c(x,y,q)))) stop("Non-finite hull input.")
  ord <- order(x,y)
  xx <- x[ord]; yy <- y[ord]
  keep <- !duplicated(xx)
  xx <- xx[keep]; yy <- yy[keep]
  if (q<min(xx)-tol || q>max(xx)+tol) return(NA_real_)
  qn <- min(max(q,min(xx)),max(xx))
  idx <- integer(length(xx)); top <- 0L
  for (i in seq_along(xx)) {
    while (top>=2L) {
      j <- idx[top-1L]; k <- idx[top]
      cross <- (xx[k]-xx[j])*(yy[i]-yy[k])-(yy[k]-yy[j])*(xx[i]-xx[k])
      if (cross>0) break
      top <- top-1L
    }
    top <- top+1L; idx[top] <- i
  }
  ix <- idx[seq_len(top)]; hx <- xx[ix]; hy <- yy[ix]
  if (top==1L) return(hy[1L])
  if (qn<=hx[1L]) return(hy[1L])
  if (qn>=hx[top]) return(hy[top])
  j <- findInterval(qn,hx)
  w <- (qn-hx[j])/(hx[j+1L]-hx[j])
  (1-w)*hy[j]+w*hy[j+1L]
}
interval_lp <- function(lower_value,upper_value,lower_prob,upper_prob,q) {
  if (any(lower_prob>upper_prob) || any(lower_value>upper_value))
    stop("Invalid cell bounds.")
  probs <- c(lower_prob,upper_prob)
  c(lower=lower_envelope(probs,rep(lower_value,2),q),
    upper=-lower_envelope(probs,-rep(upper_value,2),q))
}

# Independently enumerate two-point mixtures for runtime checks of the hull solver.
brute_range <- function(x,y,q) {
  vals <- y[abs(x-q)<1e-12]
  if (length(x)>1L) for (i in seq_len(length(x)-1L)) for (j in (i+1L):length(x)) {
    if (abs(x[i]-x[j])<1e-14) next
    w <- (q-x[j])/(x[i]-x[j])
    if (w>=0 && w<=1) vals <- c(vals,w*y[i]+(1-w)*y[j])
  }
  if (!length(vals)) return(c(NA_real_,NA_real_))
  range(vals)
}
test_lp <- function() {
  v <- c(1,3,5); g <- c(.1,.2,.8)
  z <- interval_lp(v,v,g,g,.3)
  stopifnot(max(abs(z-c(15/7,10/3)))<1e-10)
  set.seed(1910)
  for (j in 1:50) {
    lo <- runif(5,0,.6); hi <- lo+runif(5,0,1-lo)
    ylo <- sort(runif(5)); yhi <- ylo+runif(5)
    q <- runif(1,min(lo),max(hi))
    z <- interval_lp(ylo,yhi,lo,hi,q)
    testlo <- brute_range(c(lo,hi),rep(ylo,2),q)[1]
    testhi <- brute_range(c(lo,hi),rep(yhi,2),q)[2]
    stopifnot(max(abs(z-c(testlo,testhi)))<1e-9)
  }
  invisible(TRUE)
}
test_lp()


  cj <- tryCatch({
    dz <- analysis
    Lcenter <- mean(obsL$lac); Lscale <- sd(obsL$lac)
    if (!is.finite(Lscale) || Lscale<=0) stop("No lactate variation.")
    dz$L_s <- (dz$lac-Lcenter)/Lscale
    for (nm in intersect(c("age","MEWS"),CFG$Z)) {
      ss <- sd(dz[[nm]])
      if (!is.finite(ss) || ss<=0) stop("No variation in ",nm)
      dz[[nm]] <- (dz[[nm]]-mean(dz[[nm]]))/ss
    }
    gfit <- fit_binary(reformulate(c("L_s","I(L_s^2)",CFG$Z),"R_ddim"),dz[dz$R_lac==0,])
    qfit <- fit_binary(reformulate(CFG$Z,"R_ddim"),dz[dz$R_lac==1,])
    missing <- dz[dz$R_lac==1,,drop=FALSE]
    qhat <- predict(qfit,newdata=missing,type="response")
    if (any(!is.finite(qhat))) stop("Nonfinite q predictions.")
    zero <- missing; zero$L_s <- 0
    offset <- predict(gfit,newdata=zero,type="link")
    if (any(!is.finite(offset))) stop("Nonfinite g predictions.")
    beta1 <- unname(coef(gfit)["L_s"]); beta2 <- unname(coef(gfit)["I(L_s^2)"])
    # Integer refinement ensures nested grids for comparing approximation endpoints.
    stopifnot(length(CFG$cells)==1L, is.finite(CFG$cells),
      CFG$cells>=1, CFG$cells==as.integer(CFG$cells),
      length(CFG$refine_factor)==1L, is.finite(CFG$refine_factor),
      CFG$refine_factor>=2, CFG$refine_factor==as.integer(CFG$refine_factor))
    solve_cells <- function(K) {
      edges <- seq(CFG$a,CFG$b,length.out=K+1L)
      left <- head(edges,-1); right <- tail(edges,-1)
      xl <- (left-Lcenter)/Lscale; xr <- (right-Lcenter)/Lscale
      fl <- beta1*xl+beta2*xl^2; fr <- beta1*xr+beta2*xr^2
      low <- pmin(fl,fr); high <- pmax(fl,fr)
      if (abs(beta2)>1e-14) {
        vertex <- -beta1/(2*beta2); inside <- vertex>=xl & vertex<=xr
        fv <- beta1*vertex+beta2*vertex^2
        low[inside] <- pmin(low[inside],fv); high[inside] <- pmax(high[inside],fv)
      }
      endpoints <- t(vapply(seq_len(nrow(missing)),function(i) {
        interval_lp(left,right,plogis(offset[i]+low),plogis(offset[i]+high),qhat[i])
      },numeric(2)))
      ok <- complete.cases(endpoints)
      details <- data.frame(row_id=missing$row_id,q_hat=qhat,
        g_min=plogis(offset+min(low)),g_max=plogis(offset+max(high)),
        mu1_lower=endpoints[,1],mu1_upper=endpoints[,2],compatible=ok)
      lower <- upper <- NA_real_
      if (all(ok)) {lower <- Aobs+sum(endpoints[,1])/N; upper <- Aobs+sum(endpoints[,2])/N}
      list(lower=lower,upper=upper,details=details)
    }
    coarse <- solve_cells(CFG$cells); fine <- solve_cells(CFG$cells*CFG$refine_factor)
    put(coarse$details,"cjms_coarse_profiles.csv"); put(fine$details,"cjms_refined_profiles.csv")
    put(fine$details[!fine$details$compatible,],"cjms_incompatible_profiles.csv")
    if (all(fine$details$compatible)) {
      stopifnot(fine$lower>=ML-1e-8,fine$upper<=MU+1e-8,fine$lower<=fine$upper+1e-8)
      if (all(coarse$details$compatible)) stopifnot(fine$lower>=coarse$lower-1e-8,fine$upper<=coarse$upper+1e-8)
    } else warning("Incompatible fitted constraints: marginal CJMS endpoints are NA; no patients were deleted.")
    saveRDS(list(g=gfit,q=qfit,coarse=coarse,fine=fine,Lcenter=Lcenter,Lscale=Lscale,config=CFG),
            file.path(CFG$output_dir,"cjms_models.rds"))
    data.frame(method=c("Conditional JMS coarse","Conditional JMS refined"),cap=NA_real_,
      lower=c(coarse$lower,fine$lower),upper=c(coarse$upper,fine$upper),
      width=c(coarse$upper-coarse$lower,fine$upper-fine$lower))
  },error=function(e) {message("Conditional JMS not reported: ",conditionMessage(e)); NULL})
  # Replace old CJMS rows on reruns and bind tables by column name.
  if (!is.null(cj)) {
    bounds_results <- dplyr::bind_rows(
      bounds_results[!bounds_results$method %in% cj$method,,drop=FALSE],cj)
    print(cj)
  }
} else {
  # Report each reason for deferral; switches adopt assumptions rather than validate them.
  reasons <- character(0)
  if (!bounds_ready) reasons <- c(reasons,"finite missing-group limits a < b have not been specified")
  if (!isTRUE(CFG$auxiliary_independence_assumed))
    reasons <- c(reasons,"auxiliary conditional independence has not been adopted")
  if (!isTRUE(CFG$missing_distribution_support_assumed))
    reasons <- c(reasons,"conditional missing-distribution support on [a,b] has not been adopted")
  cat("Cell15 deferred:\n",paste0(" - ",reasons,collapse="\n"),"\n")
}
if (!is.null(bounds_results)) {
  bounds_results$width_reduction_percent <- 100*(1-bounds_results$width/(MU-ML))
  bounds_results$N <- nrow(analysis)
  # Round only the display table; the CSV and internal object retain full precision.
  display_results <- bounds_results
  display_results[c("lower","upper","width")] <-
    lapply(display_results[c("lower","upper","width")],round,digits=6)
  display_results$width_reduction_percent <- round(display_results$width_reduction_percent,4)
  print(display_results)
  put(bounds_results,"all_bounds_same_cohort.csv")
}
capture.output(sessionInfo(),file=file.path(CFG$output_dir,"sessionInfo.txt"))
