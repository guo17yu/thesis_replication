# Match the relative paths in the thesis. Keep the original analysis outputs.
export_figures <- function(private) {
  target <- "figures"
  dir.create(file.path(target,"TUM-THESIS"),recursive=TRUE,showWarnings=FALSE)
  age_and_q2 <- c("age_fitted_prob.png","age_stan_prob.png","q2_apparent_calibration.png")
  src <- c(file.path("ddim_queries",age_and_q2),"gamma_results/gamma_model_comparison.png")
  dest <- c(age_and_q2,"TUM-THESIS/sensitivity_ana.png")
  if (private) {
    src <- c(src,"cjms_semisimulation/simulation_bounds.png")
    dest <- c(dest,"TUM-THESIS/simulation_bounds.png")
  }
  paths <- file.path(target,dest)
  stopifnot(all(file.exists(src)),all(file.size(src)>0),
            all(file.copy(src,paths,overwrite=TRUE)),
            all(tools::md5sum(src)==tools::md5sum(paths)))
  message("Exported ",length(paths)," figures to ",normalizePath(target))
}

# This additional figure describes the public sample only.
plot_synthetic_bounds <- function() {
  b <- read.csv("revised_results/all_bounds_same_cohort.csv")
  idx <- match(c("Manski","Conditional JMS coarse","Conditional JMS refined"),b$method)
  b <- b[idx,]
  truth <- read.csv("../expected/truth.csv")
  stopifnot(nrow(truth)==1L,all(b$N==truth$N),all(is.finite(b$lower)),
            all(is.finite(b$upper)),all(b$lower<=b$upper))
  b$y <- 3:1
  b$label <- sprintf("[%.4f, %.4f]",b$lower,b$upper)
  p <- ggplot(b,aes(y=y)) +
    geom_vline(xintercept=truth$truth,linetype="dashed",colour="#B85C38") +
    geom_segment(aes(x=lower,xend=upper,yend=y),linewidth=1.2,colour="#176B87") +
    geom_point(aes(x=lower),size=2.7,colour="#176B87") +
    geom_point(aes(x=upper),size=2.7,colour="#176B87") +
    geom_label(aes(x=(lower+upper)/2,label=label),nudge_y=.23,
               label.size=0,colour="#16495C",size=3.7) +
    scale_y_continuous(breaks=3:1,labels=c("Manski","CJMS (100 cells)","CJMS (200 cells)"),
                       limits=c(.65,3.55)) +
    labs(title="Mean lactate bounds in the fully synthetic sample",
         subtitle=sprintf("Fitted auxiliary models   |   %d records   |   %d missing lactate values",truth$N,truth$missing),
         y=NULL,x="Mean simulated lactate (mmol/L)",
         caption=sprintf("Dashed line: generating mean (%.4f mmol/L). Intervals show estimated bounds, not confidence intervals.",truth$truth)) +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),plot.caption=element_text(size=9,hjust=0))
  ggsave("figures/simulation_bounds_synthetic.png",p,width=9,height=4.8,dpi=220,bg="white")
}
