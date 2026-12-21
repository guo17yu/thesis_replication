# Semi-synthetic experiment retaining real Z and generating LAC and response indicators in a separate object.
SIM_CFG <- list(seed=1909L,a=0.1,b=5.8,cells=100L,refine=2L,
  Z=c("age","sex","dx1_category","MEWS"),output_dir="cjms_semisimulation")
if (!exists("dataset_DX")) stop("Run original Cells 2 and 3 first.")
dir.create(SIM_CFG$output_dir,recursive=TRUE,showWarnings=FALSE)
sim_write <- function(x,name) write.csv(x,file.path(SIM_CFG$output_dir,name),row.names=FALSE)
sim_original_copy <- dataset_DX
sim_keep <- complete.cases(dataset_DX[,SIM_CFG$Z,drop=FALSE])
sim <- droplevels(as.data.frame(dataset_DX[sim_keep,SIM_CFG$Z,drop=FALSE]))
sim$row_id <- which(sim_keep)
sim_n <- nrow(sim)
sim_fit_binary <- function(formula,data) {
  f <- glm(formula,data=data,family=binomial(),na.action=na.fail,control=glm.control(maxit=100))
  if (!f$converged || f$boundary || any(!is.finite(coef(f)))) stop("Logistic fit failed; no replacement seed is tried.")
  f
}

# The original missingness regression calibrates simulated p(Z); it does not identify the real missingness mechanism.
sim_calibration <- sim
sim_calibration$R_lac <- dataset_DX$R_lac[sim_keep]
sim_pfit <- sim_fit_binary(reformulate(SIM_CFG$Z,"R_lac"),sim_calibration)
sim_p <- predict(sim_pfit,newdata=sim,type="response")
sim$age <- as.numeric(scale(sim$age))
sim$MEWS <- as.numeric(scale(sim$MEWS))
sim_offset <- 0.15*sim$age + 0.10*sim$MEWS + 0.10*sim$sex

# Set X=(L-a)/(b-a), g(x,z)=expit(-3+5x+t(z)), and q(z)=expit(-1+t(z)).
# Observed-group X follows Beta(2,2); missing-group X mixes Beta(2,8) and Beta(8,2).
sim_gbeta <- function(t,aa,bb) integrate(function(x) plogis(-3+5*x+t)*dbeta(x,aa,bb),
  0,1,rel.tol=1e-10)$value
sim_q <- plogis(-1+sim_offset)
sim_qlo <- vapply(sim_offset,sim_gbeta,numeric(1),aa=2,bb=8)
sim_qhi <- vapply(sim_offset,sim_gbeta,numeric(1),aa=8,bb=2)
sim_mix <- (sim_q-sim_qlo)/(sim_qhi-sim_qlo)
if (any(sim_mix<0 | sim_mix>1)) stop("The prespecified generating model is invalid for some covariates.")
sim_mu0 <- rep(SIM_CFG$a+(SIM_CFG$b-SIM_CFG$a)*0.5,sim_n)
sim_mu1 <- SIM_CFG$a+(SIM_CFG$b-SIM_CFG$a)*(0.2+0.6*sim_mix)
sim_truth <- mean((1-sim_p)*sim_mu0+sim_p*sim_mu1)

# Use one prespecified seed without regenerating until a favorable result appears.
set.seed(SIM_CFG$seed)
sim$R_lac <- rbinom(sim_n,1,sim_p)
sim_component <- rbinom(sim_n,1,sim_mix)
sim_x0 <- rbeta(sim_n,2,2)
sim_x1 <- rbeta(sim_n,ifelse(sim_component==1,8,2),ifelse(sim_component==1,2,8))
sim$L_full <- SIM_CFG$a+(SIM_CFG$b-SIM_CFG$a)*ifelse(sim$R_lac==1,sim_x1,sim_x0)
sim$x_full <- (sim$L_full-SIM_CFG$a)/(SIM_CFG$b-SIM_CFG$a)
sim$R_ddim <- rbinom(sim_n,1,plogis(-3+5*sim$x_full+sim_offset))
sim$lac <- ifelse(sim$R_lac==0,sim$L_full,NA_real_)
sim$x <- (sim$lac-SIM_CFG$a)/(SIM_CFG$b-SIM_CFG$a)
sim_missing <- sim$R_lac==1
sim_Aobs <- sum(sim$lac,na.rm=TRUE)/sim_n
sim_pobserved <- mean(sim_missing)

# The following single-moment interval LP solver is identical to real-data Cell 15.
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



# Interval envelopes allow quadratic logits and check their internal extrema.
sim_solve <- function(q,offset,beta1,beta2,K) {
  edges <- seq(0,1,length.out=K+1L)
  xl <- head(edges,-1); xr <- tail(edges,-1)
  fl <- beta1*xl+beta2*xl^2; fr <- beta1*xr+beta2*xr^2
  lo <- pmin(fl,fr); hi <- pmax(fl,fr)
  if (abs(beta2)>1e-14) {
    vertex <- -beta1/(2*beta2); inside <- vertex>=xl & vertex<=xr
    val <- beta1*vertex+beta2*vertex^2
    lo[inside] <- pmin(lo[inside],val); hi[inside] <- pmax(hi[inside],val)
  }
  left <- SIM_CFG$a+(SIM_CFG$b-SIM_CFG$a)*xl
  right <- SIM_CFG$a+(SIM_CFG$b-SIM_CFG$a)*xr
  ep <- t(vapply(seq_along(q),function(i) interval_lp(left,right,
    plogis(offset[i]+lo),plogis(offset[i]+hi),q[i]),numeric(2)))
  data.frame(lower=ep[,1],upper=ep[,2],compatible=complete.cases(ep),
    q=q,g_min=plogis(offset+min(lo)),g_max=plogis(offset+max(hi)))
}
sim_pop_coarse <- sim_solve(sim_q,-3+sim_offset,5,0,SIM_CFG$cells)
sim_pop_fine <- sim_solve(sim_q,-3+sim_offset,5,0,SIM_CFG$cells*SIM_CFG$refine)
stopifnot(all(sim_pop_fine$compatible),all(sim_pop_coarse$compatible),
  all(sim_pop_fine$lower<=sim_mu1+1e-8),all(sim_pop_fine$upper>=sim_mu1-1e-8))

# Fit g and q separately as in the real-data workflow; hidden true LAC is excluded from fitting.
sim_gfit <- sim_fit_binary(reformulate(c("x","I(x^2)",SIM_CFG$Z),"R_ddim"),sim[!sim_missing,])
sim_qfit <- sim_fit_binary(reformulate(SIM_CFG$Z,"R_ddim"),sim[sim_missing,])
sim_qhat <- predict(sim_qfit,newdata=sim[sim_missing,],type="response")
sim_zero <- sim[sim_missing,]; sim_zero$x <- 0
sim_eta <- predict(sim_gfit,newdata=sim_zero,type="link")
sim_b1 <- unname(coef(sim_gfit)["x"]); sim_b2 <- unname(coef(sim_gfit)["I(x^2)"])
sim_est_coarse <- sim_solve(sim_qhat,sim_eta,sim_b1,sim_b2,SIM_CFG$cells)
sim_est_fine <- sim_solve(sim_qhat,sim_eta,sim_b1,sim_b2,SIM_CFG$cells*SIM_CFG$refine)

# Population-level calculations use true p, F0 means and moments; sample calculations use actual observed contributions.
sim_row <- function(level,method,lower,upper,incompatible=0L) data.frame(level=level,method=method,
  lower=lower,upper=upper,width=upper-lower,incompatible=incompatible,
  contains_population_truth=if (is.finite(lower)&&is.finite(upper)) lower<=sim_truth&&sim_truth<=upper else NA)
sim_pop_A <- mean((1-sim_p)*sim_mu0)
sim_results <- rbind(
  sim_row("Population: known law","Manski",sim_pop_A+SIM_CFG$a*mean(sim_p),sim_pop_A+SIM_CFG$b*mean(sim_p)),
  sim_row("Population: known law","CJMS coarse",sim_pop_A+mean(sim_p*sim_pop_coarse$lower),sim_pop_A+mean(sim_p*sim_pop_coarse$upper)),
  sim_row("Population: known law","CJMS refined",sim_pop_A+mean(sim_p*sim_pop_fine$lower),sim_pop_A+mean(sim_p*sim_pop_fine$upper)),
  sim_row("Sample: estimated endpoints","Manski",sim_Aobs+SIM_CFG$a*sim_pobserved,sim_Aobs+SIM_CFG$b*sim_pobserved),
  sim_row("Sample: estimated endpoints","CJMS known g,q",sim_Aobs+sum(sim_pop_fine$lower[sim_missing])/sim_n,
    sim_Aobs+sum(sim_pop_fine$upper[sim_missing])/sim_n))
for (kind in c("coarse","refined")) {
  ep <- if(kind=="coarse") sim_est_coarse else sim_est_fine
  lo <- hi <- NA_real_
  if (all(ep$compatible)) {lo <- sim_Aobs+sum(ep$lower)/sim_n; hi <- sim_Aobs+sum(ep$upper)/sim_n}
  sim_results <- rbind(sim_results,sim_row("Sample: estimated endpoints",paste("CJMS fitted",kind),lo,hi,sum(!ep$compatible)))
}
sim_results$width_reduction_percent <- NA_real_
for (lev in unique(sim_results$level)) {
  ii <- sim_results$level==lev
  baseline <- sim_results$width[ii & sim_results$method=="Manski"]
  sim_results$width_reduction_percent[ii] <- 100*(1-sim_results$width[ii]/baseline)
}
stopifnot(sim_results$lower[3]>=sim_results$lower[2]-1e-8,
  sim_results$upper[3]<=sim_results$upper[2]+1e-8)
if (all(sim_est_coarse$compatible)&&all(sim_est_fine$compatible))
  stopifnot(all(sim_est_fine$lower>=sim_est_coarse$lower-1e-8),all(sim_est_fine$upper<=sim_est_coarse$upper+1e-8))
sim_summary <- data.frame(seed=SIM_CFG$seed,N=sim_n,missing=sum(sim_missing),
  calibrated_missing_fraction=mean(sim_p),realized_missing_fraction=sim_pobserved,
  population_truth=sim_truth,complete_simulated_sample_mean=mean(sim$L_full),
  mixing_min=min(sim_mix),mixing_max=max(sim_mix))
print(sim_summary);print(sim_results)
sim_write(sim_summary,"simulation_summary.csv");sim_write(sim_results,"simulation_bounds.csv")
sim_write(sim_est_fine,"fitted_profile_diagnostics.csv")

# The vertical line is the generating population mean; the complete sample mean is a different random quantity.
if (!requireNamespace("ggplot2",quietly=TRUE)) stop("ggplot2 is required for the figure.")
sim_plot <- ggplot2::ggplot(sim_results,ggplot2::aes(y=method))+
  ggplot2::geom_vline(xintercept=sim_truth,linetype="dashed",colour="#B85C38")+
  ggplot2::geom_segment(ggplot2::aes(x=lower,xend=upper,yend=method),linewidth=1,colour="#176B87",na.rm=TRUE)+
  ggplot2::geom_point(ggplot2::aes(x=lower),colour="#176B87",na.rm=TRUE)+
  ggplot2::geom_point(ggplot2::aes(x=upper),colour="#176B87",na.rm=TRUE)+
  ggplot2::geom_text(data=sim_results[!is.finite(sim_results$lower),],
    ggplot2::aes(x=sim_truth,label=paste0("Infeasible: ",incompatible," profiles")),
    colour="#9C3D26",hjust=-0.05,size=3)+
  ggplot2::facet_grid(level~.,scales="free_y",space="free_y")+
  ggplot2::labs(x="Mean of simulated LAC (mmol/L)",y=NULL,
    title="Conditional JMS: semi-synthetic illustration",
    subtitle="Real covariates; simulated LAC and response indicators",
    caption="Dashed line: known generating mean. Single realization; intervals are not confidence intervals.")+
  ggplot2::theme_minimal(base_size=11)
ggplot2::ggsave(file.path(SIM_CFG$output_dir,"simulation_bounds.png"),sim_plot,width=10,height=6,dpi=180,bg="white")
ggplot2::ggsave(file.path(SIM_CFG$output_dir,"simulation_bounds.pdf"),sim_plot,width=10,height=6,bg="white")
saveRDS(list(config=SIM_CFG,summary=sim_summary,results=sim_results,p_fit=sim_pfit,
  g_fit=sim_gfit,q_fit=sim_qfit),file.path(SIM_CFG$output_dir,"simulation_models.rds"))
stopifnot(identical(dataset_DX,sim_original_copy))
capture.output(sessionInfo(),file=file.path(SIM_CFG$output_dir,"sessionInfo.txt"))
