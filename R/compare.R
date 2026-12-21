# Compare the full fit with a reduced q on exactly the same observations.
source("R/solver.R",encoding="UTF-8")
SIM_CFG <- list(a=.1,b=5.8)
cjms <- function(dat,tag,known=NULL,grids=c(100L,200L),reduced=TRUE){
 d <- as.data.frame(dat)
 stopifnot(all(is.na(d$lac)==(d$R_lac==1)),all(d$R_ddim %in% 0:1))
 d$age <- as.numeric(scale(d$age))
 d$MEWS <- as.numeric(scale(d$MEWS))
 d$x <- (d$lac-.1)/5.7
 ii <- d$R_lac==1
 a <- d[!ii,]; b <- d[ii,]; b$x <- 0
 n <- nrow(d); m <- nrow(b); obs <- sum(a$lac)/n
 g <- glm(R_ddim~x+I(x^2)+age+sex+MEWS+dx1_category,data=a,family=binomial())
 stopifnot(g$converged,all(is.finite(coef(g))))
 row <- function(method,k,lo,hi,below,above,margin) data.frame(
   cohort=tag,model=method,K=k,N=n,missing=m,below=below,above=above,
   incompatible=below+above,min_margin=margin,lower=lo,upper=hi,width=hi-lo,
   reduction_pct=100*(1-(hi-lo)/(5.7*m/n)))
 ans <- row("Manski",NA,obs+.1*m/n,obs+5.8*m/n,NA,NA,NA)
 for(method in c(if(!is.null(known)) "oracle","full",if(reduced) "q_no_DX1")){
   if(method=="oracle"){
     qq <- known$q[ii]; eta <- known$eta[ii]; slope <- 5; quad <- 0
   } else {
     form <- if(method=="full") R_ddim~age+sex+MEWS+dx1_category else R_ddim~age+sex+MEWS
     f <- glm(form,data=b,family=binomial())
     stopifnot(f$converged,all(is.finite(coef(f))))
     qq <- fitted(f); eta <- predict(g,b,type="link")
     slope <- unname(coef(g)[2]); quad <- unname(coef(g)[3])
   }
   for(k in grids){
     e <- sim_solve(qq,eta,slope,quad,k)
     low <- sum(qq<e$g_min-1e-10); high <- sum(qq>e$g_max+1e-10)
     stopifnot(sum(!e$compatible)==low+high)
     # Keep NA if any profile fails, without clipping or dropping records.
     ans <- rbind(ans,row(method,k,obs+sum(e$lower)/n,obs+sum(e$upper)/n,
                   low,high,min(qq-e$g_min,e$g_max-qq)))
   }
 }
 ans
}
