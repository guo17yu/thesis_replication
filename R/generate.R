# Generate all variables without reading clinical files, fitted parameters or patient covariates.
SIM_CFG <- list(seed=1909L,a=.1,b=5.8,cells=100L,refine=2L,
  Z=c("age","sex","dx1_category","MEWS"),output_dir="results/synthetic")
dir.create(SIM_CFG$output_dir,recursive=TRUE,showWarnings=FALSE)
sim_write <- function(x,name) write.csv(x,file.path(SIM_CFG$output_dir,name),row.names=FALSE)
set.seed(2026)
sim_n <- 3953L
dx <- c("cardio","digest","fever","metabol","neuro","other","poison","respir","unspecified")
z <- data.frame(age=sample(18:90,sim_n,TRUE),sex=rbinom(sim_n,1,.5),
 dx1_category=factor(sample(rep(dx,length.out=sim_n)),levels=dx),MEWS=rbinom(sim_n,8,.35))
sim <- z
sim_p <- plogis(-2-.012*(z$age-54)+.08*(z$MEWS-3)+.08*(z$sex-.5))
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


# Simulate continuous DDIM and a binary outcome for Chapter 4 and appendix examples.
set.seed(2027)
dd <- rgamma(sim_n,shape=2,rate=2/exp(-1+.18*sim$L_full+.011*(z$age-54)+.09*z$MEWS))
out <- rbinom(sim_n,1,plogis(-4+.25*dd+.018*(z$age-50)+.27*z$MEWS))
synthetic <- transform(z,lac=sim$lac,ddim=ifelse(sim$R_ddim==0,dd,NA_real_),
 R_lac=sim$R_lac,R_ddim=sim$R_ddim,outcome=out)
if (!identical(Sys.getenv("KEEP_CSV"),"yes")) write.csv(synthetic,"data/synthetic.csv",row.names=FALSE)
sim_write(data.frame(N=sim_n,missing=sum(sim_missing),truth=sim_truth,complete_mean=mean(sim$L_full)),
 "truth.csv")
