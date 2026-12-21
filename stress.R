# Use UTF-8 for source files on Windows.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE","English_United States.utf8")
}
# Hold synthetic covariates fixed across 100 paired draws varying label sparsity or auxiliary independence.
Sys.setenv(KEEP_CSV="yes")
source("R/generate.R",encoding="UTF-8")
Sys.unsetenv("KEEP_CSV")
set.seed(2028)
sparse <- factor(sample(c(rep(dx[1:7],length.out=sim_n-50),rep(dx[8],35),rep(dx[9],15))),levels=dx)
# Screen feasibility using the exact quadratic range, without estimating coverage.
screen <- function(d,tag,replicate_id){
  a <- d[d$R_lac==0,]; b <- d[d$R_lac==1,]
  if (!all(dx %in% b$dx1_category) || !all(dx %in% a$dx1_category))
    return(data.frame(id=replicate_id,scenario=tag,failed=TRUE,bad=NA_integer_,one_class=NA_integer_))
  g <- glm(R_ddim~x+I(x^2)+age+sex+MEWS+dx1_category,data=a,family=binomial())
  f <- glm(R_ddim~age+sex+MEWS+dx1_category,data=b,family=binomial())
  b$x <- 0
  eta <- predict(g,b,type="link")
  v <- coef(g)[2]; w <- coef(g)[3]
  pts <- c(0,1,if(w!=0) max(0,min(1,-v/(2*w))))
  lim <- range(v*pts+w*pts^2)
  bad <- sum(fitted(f)<plogis(eta+lim[1])-1e-10 | fitted(f)>plogis(eta+lim[2])+1e-10)
  counts <- table(b$dx1_category,b$R_ddim)
  data.frame(id=replicate_id,scenario=tag,failed=!g$converged || !f$converged,bad=bad,
    one_class=sum(apply(counts==0,1,any)))
}
set.seed(2029)
runs <- do.call(rbind,lapply(1:100,function(i){
  d <- sim[,SIM_CFG$Z]
  d$R_lac <- rbinom(sim_n,1,sim_p)
  mix <- rbinom(sim_n,1,sim_mix)
  x0 <- rbeta(sim_n,2,2)
  x1 <- rbeta(sim_n,ifelse(mix==1,8,2),ifelse(mix==1,2,8))
  x <- ifelse(d$R_lac==1,x1,x0)
  u <- runif(sim_n)
  d$x <- ifelse(d$R_lac==0,x,NA)
  d$R_ddim <- as.integer(u<plogis(-3+5*x+sim_offset))
  balanced <- screen(d,"balanced",i)
  thin <- d
  thin$dx1_category <- sparse
  sparse_result <- screen(thin,"sparse",i)
  # Add 5 to DDIM missingness log odds only for missing lactate as a strong violation.
  d$R_ddim <- as.integer(u<plogis(-3+5*x+sim_offset+5*d$R_lac))
  rbind(balanced,sparse_result,screen(d,"direct_shift",i))
}))
write.csv(runs,"results/repetitions.csv",row.names=FALSE)
summary_mc <- do.call(rbind,lapply(split(runs,runs$scenario),function(v)
  data.frame(scenario=v$scenario[1],draws=nrow(v),fit_or_level_failure=sum(v$failed),
    all_feasible=sum(!v$failed & v$bad==0,na.rm=TRUE),
    any_single_class=sum(v$one_class>0,na.rm=TRUE),
    median_incompatible=median(v$bad[!v$failed],na.rm=TRUE))))
print(summary_mc)
write.csv(summary_mc,"results/stress.csv",row.names=FALSE)
