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
