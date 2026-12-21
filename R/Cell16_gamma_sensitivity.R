# Cell 16 uses the existing dataset_DX without rereading, altering extremes, or substituting synthetic data.
GAMMA_CFG <- list(
  Z = c("age", "sex", "dx1_category", "MEWS"),
  gamma_grid = seq(-log(2), 0, length.out = 81L),
  output_dir = "gamma_results"
)
if (!exists("dataset_DX")) stop("Run original Cells 2 and 3 first.")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
dir.create(GAMMA_CFG$output_dir, recursive = TRUE, showWarnings = FALSE)
gamma_write <- function(x, name) write.csv(x, file.path(GAMMA_CFG$output_dir, name), row.names = FALSE)

# Use the same covariate-complete cohort as the bounds, retaining original row IDs.
gamma_keep <- complete.cases(dataset_DX[, GAMMA_CFG$Z, drop = FALSE])
gamma_data <- droplevels(as.data.frame(dataset_DX[gamma_keep, ]))
gamma_data$row_id <- which(gamma_keep)
stopifnot(all(c("lac", "R_lac") %in% names(gamma_data)),
          !anyNA(gamma_data$R_lac), all(gamma_data$R_lac %in% c(0, 1)),
          all(is.na(gamma_data$lac) == (gamma_data$R_lac == 1)))
gamma_obs <- gamma_data$R_lac == 0
gamma_N <- nrow(gamma_data)
if (!any(gamma_obs) || !any(!gamma_obs)) stop("Both response groups are needed.")
if (any(!is.finite(gamma_data$lac[gamma_obs]) | gamma_data$lac[gamma_obs] <= 0))
  stop("The Gamma working model requires positive finite observed lactate; do not silently drop values.")
gamma_audit <- data.frame(N_original = nrow(dataset_DX), N = gamma_N,
  observed = sum(gamma_obs), missing = sum(!gamma_obs),
  observed_mean = mean(gamma_data$lac[gamma_obs]), observed_max = max(gamma_data$lac[gamma_obs]))
print(gamma_audit)
gamma_write(gamma_audit, "cohort.csv")

# Gamma names the working distribution; lowercase gamma is the specified sensitivity parameter.
# Fit a log-mean regression among observed records without imputing missing LAC for fitting.
gamma_fit <- glm(reformulate(GAMMA_CFG$Z, "lac"),
  data = gamma_data[gamma_obs, ], family = Gamma(link = "log"),
  na.action = na.fail, control = glm.control(maxit = 200, epsilon = 1e-10))
if (!gamma_fit$converged || any(!is.finite(coef(gamma_fit)))) stop("Gamma mean regression failed.")
gamma_mu <- as.numeric(predict(gamma_fit, newdata = gamma_data, type = "response"))
if (any(!is.finite(gamma_mu) | gamma_mu <= 0)) stop("Invalid predicted means.")

# Estimate the common shape k by maximum likelihood, not the GLM Pearson dispersion estimate.
gamma_ratio <- gamma_data$lac[gamma_obs] / gamma_mu[gamma_obs]
gamma_d <- mean(gamma_ratio - log(gamma_ratio) - 1)
if (!is.finite(gamma_d) || gamma_d <= 0) stop("Degenerate shape likelihood.")
gamma_score <- function(k) log(k) - digamma(k) - gamma_d
gamma_hi <- 1
while (gamma_score(gamma_hi) > 0 && gamma_hi < 1e8) gamma_hi <- gamma_hi * 2
gamma_shape <- uniroot(gamma_score, c(1e-8, gamma_hi), tol = 1e-10)$root
gamma_rate <- gamma_shape / gamma_mu
gamma_Aobs <- sum(gamma_data$lac[gamma_obs]) / gamma_N

# Positive gamma must be below every relevant rate; the default primary analysis considers negative self-masking.
gamma_grid <- sort(unique(c(GAMMA_CFG$gamma_grid, 0)))
if (any(!is.finite(gamma_grid))) stop("Nonfinite sensitivity parameters.")
if (any(gamma_grid >= min(gamma_rate)))
  stop("Requested gamma reaches the fitted MGF boundary. Choose a valid domain; do not clip the denominator.")
gamma_curve <- do.call(rbind, lapply(gamma_grid, function(gam) {
  # Exponential tilting changes the rate to rate-gamma, requiring neither integration grids nor linear programming.
  mu1 <- gamma_shape / (gamma_rate[!gamma_obs] - gam)
  data.frame(gamma = gam, odds_ratio_per_mmol = exp(gam),
    missing_mean = mean(mu1), theta = gamma_Aobs + sum(mu1) / gamma_N,
    derivative = sum(gamma_shape / (gamma_rate[!gamma_obs] - gam)^2) / gamma_N)
}))
gamma_mar <- gamma_curve$theta[gamma_curve$gamma == 0]
gamma_curve$change_from_MAR <- gamma_curve$theta - gamma_mar
stopifnot(all(diff(gamma_curve$theta) >= -1e-10),
  all(gamma_curve$derivative >= 0),
  abs(gamma_mar - (gamma_Aobs + sum(gamma_mu[!gamma_obs]) / gamma_N)) < 1e-10)
gamma_write(gamma_curve, "gamma_curve.csv")

# Fixed odds-ratio scenarios aid interpretation and are not clinically validated parameter limits.
gamma_scenarios <- do.call(rbind, lapply(c(0.5, 0.75, 1), function(or) {
  gam <- log(or)
  mu1 <- gamma_shape / (gamma_rate[!gamma_obs] - gam)
  data.frame(gamma = gam, odds_ratio_per_mmol = or, missing_mean = mean(mu1),
    theta = gamma_Aobs + sum(mu1) / gamma_N,
    change_from_MAR = gamma_Aobs + sum(mu1) / gamma_N - gamma_mar)
}))
print(gamma_scenarios)
gamma_write(gamma_scenarios, "gamma_scenarios.csv")

# Distributional robustness check: assume L=mu(Z)U and use the empirical observed standardized-residual distribution.
# A shared U distribution is an additional working assumption; empirical support is not known physiological population support.
gamma_U <- gamma_ratio / mean(gamma_ratio)
gamma_missing_mu <- gamma_mu[!gamma_obs]
gamma_candidate <- outer(gamma_missing_mu, gamma_U)
gamma_empirical_eval <- function(gam) {
  logw <- gam * gamma_candidate
  logw <- logw - apply(logw, 1, max)
  w <- exp(logw)
  mu1 <- rowSums(w * gamma_candidate) / rowSums(w)
  data.frame(gamma=gam,odds_ratio_per_mmol=exp(gam),missing_mean=mean(mu1),
    theta=gamma_Aobs+sum(mu1)/gamma_N)
}
gamma_empirical <- do.call(rbind,lapply(gamma_grid,gamma_empirical_eval))
gamma_empirical$change_from_MAR <- gamma_empirical$theta-gamma_mar
stopifnot(all(diff(gamma_empirical$theta)>=-1e-10),
  abs(gamma_empirical$theta[gamma_empirical$gamma==0]-gamma_mar)<1e-8)
gamma_empirical_scenarios <- do.call(rbind,lapply(log(c(.5,.75,1)),gamma_empirical_eval))
gamma_empirical_scenarios$change_from_MAR <- gamma_empirical_scenarios$theta-gamma_mar
print(gamma_empirical_scenarios)
gamma_write(gamma_empirical,"gamma_empirical_curve.csv")
gamma_write(gamma_empirical_scenarios,"gamma_empirical_scenarios.csv")

# Check analytic tilted means using independent numerical integration, without replacing primary results.
gamma_check_ids <- unique(as.integer(quantile(which(!gamma_obs), c(0, .5, 1), names = FALSE)))
gamma_checks <- do.call(rbind, lapply(gamma_check_ids, function(i) {
  do.call(rbind, lapply(c(-log(2), 0), function(gam) {
    rate <- gamma_rate[i]
    denom <- integrate(function(l) exp(gam*l)*dgamma(l, shape=gamma_shape, rate=rate),
      0, Inf, rel.tol=1e-8)$value
    numer <- integrate(function(l) l*exp(gam*l)*dgamma(l, shape=gamma_shape, rate=rate),
      0, Inf, rel.tol=1e-8)$value
    analytic <- gamma_shape/(rate-gam)
    data.frame(row_id=gamma_data$row_id[i], gamma=gam, analytic=analytic,
      quadrature=numer/denom, absolute_error=abs(analytic-numer/denom))
  }))
}))
stopifnot(max(gamma_checks$absolute_error) < 1e-5)
gamma_write(gamma_checks, "numerical_checks.csv")

# PIT and tail diagnostics expose working-model limitations; convergence does not establish model validity.
gamma_pit <- pgamma(gamma_data$lac[gamma_obs], shape=gamma_shape, rate=gamma_rate[gamma_obs])
gamma_diag <- data.frame(row_id=gamma_data$row_id[gamma_obs],
  observed=gamma_data$lac[gamma_obs], fitted_mean=gamma_mu[gamma_obs], PIT=gamma_pit)
gamma_write(gamma_diag, "observed_distribution_diagnostics.csv")
gamma_tail <- do.call(rbind, lapply(c(5,10,20,30,70), function(t) {
  data.frame(threshold=t, observed_count=sum(gamma_data$lac[gamma_obs] >= t),
    expected_count=sum(pgamma(t, shape=gamma_shape, rate=gamma_rate[gamma_obs], lower.tail=FALSE)))
}))
gamma_write(gamma_tail, "tail_diagnostics.csv")
gamma_model <- data.frame(shape=gamma_shape, converged=gamma_fit$converged,
  min_fitted_rate=min(gamma_rate), max_numerical_error=max(gamma_checks$absolute_error),
  complete_case_mean=mean(gamma_data$lac[gamma_obs]), MAR_mean=gamma_mar)
print(gamma_model); print(gamma_tail)
gamma_write(gamma_model, "model_summary.csv")
gamma_write(data.frame(term=rownames(coef(summary(gamma_fit))),coef(summary(gamma_fit)),check.names=FALSE),
  "mean_model_coefficients.csv")

# Plot assumption sensitivity only, without an uncomputed confidence band.
gamma_plot <- ggplot2::ggplot(gamma_curve,ggplot2::aes(gamma,theta)) +
  ggplot2::geom_hline(yintercept=gamma_mar,linetype="dashed",colour="grey45") +
  ggplot2::geom_line(linewidth=1,colour="#176B87") +
  ggplot2::geom_point(data=gamma_scenarios,size=2,colour="#176B87") +
  ggplot2::scale_x_continuous(sec.axis=ggplot2::sec_axis(~exp(.),name="Missingness odds ratio per 1 mmol/L")) +
  ggplot2::labs(x=expression(gamma),y="Estimated population mean LAC (mmol/L)",
    title="Sensitivity to lactate self-masking",
    subtitle="Gamma working distribution; unchanged observed lactate values",
    caption="Dashed line: conditional-MAR reference. No sampling confidence band.") +
  ggplot2::theme_minimal(base_size=12)
print(gamma_plot)
ggplot2::ggsave(file.path(GAMMA_CFG$output_dir,"gamma_curve.png"),gamma_plot,width=8,height=5,dpi=200,bg="white")
ggplot2::ggsave(file.path(GAMMA_CFG$output_dir,"gamma_curve.pdf"),gamma_plot,width=8,height=5,bg="white")
gamma_compare <- rbind(
  data.frame(gamma=gamma_curve$gamma,theta=gamma_curve$theta,model="Gamma distribution"),
  data.frame(gamma=gamma_empirical$gamma,theta=gamma_empirical$theta,model="Empirical scaled residuals"))
gamma_comparison_plot <- ggplot2::ggplot(gamma_compare,ggplot2::aes(gamma,theta,colour=model)) +
  ggplot2::geom_hline(yintercept=gamma_mar,linetype="dashed",colour="grey60") +
  ggplot2::geom_line(linewidth=1) +
  ggplot2::scale_colour_manual(values=c("#B85C38","#176B87")) +
  ggplot2::scale_x_continuous(sec.axis=ggplot2::sec_axis(~exp(.),name="Missingness odds ratio per 1 mmol/L")) +
  ggplot2::labs(x=expression(gamma),y="Estimated population mean LAC (mmol/L)",colour=NULL,
    title="Self-masking sensitivity and distributional assumptions",
    caption="Observed data unchanged. Dashed line: MAR reference. No confidence bands.") +
  ggplot2::theme_minimal(base_size=12) + ggplot2::theme(legend.position="bottom")
ggplot2::ggsave(file.path(GAMMA_CFG$output_dir,"gamma_model_comparison.png"),gamma_comparison_plot,width=8,height=5,dpi=200,bg="white")
ggplot2::ggsave(file.path(GAMMA_CFG$output_dir,"gamma_model_comparison.pdf"),gamma_comparison_plot,width=8,height=5,bg="white")
gamma_pit_plot <- ggplot2::ggplot(gamma_diag,ggplot2::aes(PIT)) +
  ggplot2::geom_histogram(breaks=seq(0,1,by=.05),fill="#176B87",colour="white") +
  ggplot2::geom_hline(yintercept=nrow(gamma_diag)/20,linetype="dashed") +
  ggplot2::labs(title="Observed-group distribution diagnostic",subtitle="Uniform PIT is a model reference, not a formal test",
    y="Count",x="Fitted probability integral transform") + ggplot2::theme_minimal()
ggplot2::ggsave(file.path(GAMMA_CFG$output_dir,"gamma_PIT.png"),gamma_pit_plot,width=7,height=4,dpi=180,bg="white")
saveRDS(list(config=GAMMA_CFG,fit=gamma_fit,shape=gamma_shape,curve=gamma_curve,
  empirical_curve=gamma_empirical,empirical_scenarios=gamma_empirical_scenarios,
  scenarios=gamma_scenarios,audit=gamma_audit),file.path(GAMMA_CFG$output_dir,"gamma_analysis.rds"))
capture.output(sessionInfo(),file=file.path(GAMMA_CFG$output_dir,"sessionInfo.txt"))
