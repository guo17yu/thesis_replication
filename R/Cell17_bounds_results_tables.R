# Run after Cells 11-15 to prepare thesis tables without changing data or bound assumptions.
if (!exists("analysis") || !exists("CFG") || !exists("bounds_results"))
  stop("Run the bounds preparation and estimation cells first.")
report_dir <- file.path(CFG$output_dir,"thesis_tables")
dir.create(report_dir,recursive=TRUE,showWarnings=FALSE)
report_write <- function(x,name) write.csv(x,file.path(report_dir,name),row.names=FALSE)
d <- as.data.frame(analysis)
stopifnot(!anyNA(d$R_lac),!anyNA(d$R_ddim),
  all(is.na(d$lac)==(d$R_lac==1)),!anyNA(d$age))
report_N <- nrow(d)

# Counts, proportions and observed LAC means for the four missingness patterns.
patterns <- expand.grid(R_ddim=0:1,R_lac=0:1)
patterns <- patterns[order(patterns$R_lac,patterns$R_ddim),]
pattern_table <- do.call(rbind,lapply(seq_len(nrow(patterns)),function(i) {
  z <- d[d$R_lac==patterns$R_lac[i] & d$R_ddim==patterns$R_ddim[i],]
  data.frame(R_lac=patterns$R_lac[i],R_ddim=patterns$R_ddim[i],n=nrow(z),
    proportion=nrow(z)/report_N,
    observed_mean_lac=if (any(!is.na(z$lac))) mean(z$lac,na.rm=TRUE) else NA_real_)
}))
print(pattern_table); report_write(pattern_table,"missingness_patterns.csv")
missingness_summary <- data.frame(N=report_N,
  LAC_missing=sum(d$R_lac),DDIM_missing=sum(d$R_ddim),
  p_DDIM_missing_LAC_observed=mean(d$R_ddim[d$R_lac==0]),
  p_DDIM_missing_LAC_missing=mean(d$R_ddim[d$R_lac==1]))
print(missingness_summary); report_write(missingness_summary,"missingness_summary.csv")

# Add missing counts and observed means to the age table, retaining precise endpoints.
d$report_age_group <- cut(d$age,c(-Inf,40,65,Inf),labels=c("<=40","41-65",">65"))
age_table <- do.call(rbind,lapply(levels(d$report_age_group),function(g) {
  z <- d[d$report_age_group==g,]
  n <- nrow(z); nmis <- sum(z$R_lac); obs <- z$lac[z$R_lac==0]
  A <- sum(obs)/n; p <- nmis/n
  data.frame(age_group=g,n=n,observed=length(obs),missing=nmis,
    p_missing=p,observed_mean=if(length(obs)) mean(obs) else NA_real_,
    observed_contribution=A,group_weight=n/report_N,
    lower=A+CFG$a*p,upper=A+CFG$b*p,width=(CFG$b-CFG$a)*p)
}))
print(age_table); report_write(endpoint_ci(age_table,d,TRUE),"age_bounds_precise.csv")
weighted <- data.frame(lower=sum(age_table$group_weight*age_table$lower),
  upper=sum(age_table$group_weight*age_table$upper))
stopifnot(sum(age_table$n)==report_N,
  abs(weighted$lower-ML)<1e-10,abs(weighted$upper-MU)<1e-10)
report_write(weighted,"age_weighted_check.csv")

# Preserve full precision in the bounds table and retain NA for infeasible method four.
report_write(endpoint_ci(bounds_results,d),"bounds_comparison.csv")

# Use the saved CJMS fit for sample sizes, coefficients and feasibility rather than earlier exploratory regressions.
model_path <- file.path(CFG$output_dir,"cjms_models.rds")
if (file.exists(model_path)) {
  fit <- readRDS(model_path)
  if (!isTRUE(all.equal(c(fit$config$a,fit$config$b),c(CFG$a,CFG$b))))
    stop("Saved CJMS range differs from the current configuration; rerun Cell 15.")
  details <- fit$fine$details
  if (nrow(details)!=sum(d$R_lac)) stop("Saved CJMS sample differs; rerun Cell 15.")
  if ("row_id" %in% names(d) && !identical(as.integer(details$row_id),as.integer(d$row_id[d$R_lac==1])))
    stop("Saved CJMS row IDs differ; rerun Cell 15.")
  details$gap <- pmax(details$q_hat-details$g_max,details$g_min-details$q_hat,0)
  summary_table <- data.frame(g_n=nobs(fit$g),q_n=nobs(fit$q),
    g_converged=fit$g$converged,q_converged=fit$q$converged,
    coarse_cells=fit$config$cells,fine_cells=fit$config$cells*fit$config$refine_factor,
    coarse_incompatible=sum(!fit$coarse$details$compatible),
    fine_incompatible=sum(!details$compatible),
    incompatible_percent=100*mean(!details$compatible),
    q_above=sum(details$q_hat>details$g_max+1e-10),
    q_below=sum(details$q_hat<details$g_min-1e-10),max_gap=max(details$gap))
  print(summary_table); report_write(summary_table,"cjms_diagnostics_summary.csv")
  coef_table <- data.frame(term=rownames(coef(summary(fit$g))),coef(summary(fit$g)),check.names=FALSE)
  report_write(coef_table,"cjms_g_coefficients.csv")
  report_write(head(details[order(details$gap,decreasing=TRUE),],10),"cjms_largest_gaps.csv")
} else message("No saved CJMS fit: report method four as not yet evaluated, not as infeasible.")
cat("Thesis tables saved to:",normalizePath(report_dir),"\n")
