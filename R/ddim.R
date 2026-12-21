output_dir <- "ddim_queries"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
library(dplyr)
stopifnot(exists("dataset_DX"))
library(ggplot2)

covariates <- c("age", "sex", "dx1_category", "MEWS")
analysis <- droplevels(dataset_DX[complete.cases(dataset_DX[, covariates]), ])
pair <- droplevels(analysis[analysis$R_lac == 0 & analysis$R_ddim == 0, ])
stopifnot(all(is.finite(pair$lac)), all(is.finite(pair$ddim)), nrow(pair) > 20L)
threshold <- 0.5
pair$exceed <- as.integer(pair$ddim > threshold)
stopifnot(length(unique(pair$exceed)) == 2L)
save_table <- function(x, filename) {
  write.csv(x, file.path(output_dir, filename), row.names = FALSE, fileEncoding = "UTF-8")
}
save_table(data.frame(cohort = c("original", "Z_complete", "both_labs_observed"),
                      N = c(nrow(dataset_DX), nrow(analysis), nrow(pair))), "cohort_counts.csv")

# Q1 uses the existing linear mean model and the HC0 covariance matching the thesis formula.
fit_q1 <- lm(ddim ~ lac + age + sex + MEWS + dx1_category, data = pair, na.action = na.fail)
design_q1 <- model.matrix(fit_q1)
stopifnot(qr(design_q1)$rank == ncol(design_q1))
inverse_bread <- solve(crossprod(design_q1))
weighted_design <- design_q1 * as.numeric(residuals(fit_q1))
covariance_hc0 <- inverse_bread %*% crossprod(weighted_design) %*% inverse_bread
hc0_se <- sqrt(diag(covariance_hc0))
q1_coefs <- data.frame(term = names(coef(fit_q1)), estimate = coef(fit_q1),
                       ordinary_se = sqrt(diag(vcov(fit_q1))), hc0_se = hc0_se,
                       hc0_lower = coef(fit_q1) - qnorm(.975) * hc0_se,
                       hc0_upper = coef(fit_q1) + qnorm(.975) * hc0_se,
                       hc0_p_value = 2 * pnorm(-abs(coef(fit_q1) / hc0_se)), row.names = NULL)
save_table(q1_coefs, "q1_coefficients_hc0.csv")

# The Q2 response is whether DDIM exceeds 0.5, rather than the missingness indicator R_ddim.
fit_q2 <- glm(exceed ~ lac + age + sex + MEWS + dx1_category,
              family = binomial(), data = pair, na.action = na.fail,
              control = glm.control(maxit = 100))
stopifnot(fit_q2$converged, !fit_q2$boundary, all(is.finite(coef(fit_q2))))
q2_summary <- summary(fit_q2)$coefficients
q2_coefs <- data.frame(term = rownames(q2_summary), estimate = q2_summary[, 1],
                       se = q2_summary[, 2], p_value = q2_summary[, 4],
                       odds_ratio = exp(q2_summary[, 1]),
                       or_lower = exp(q2_summary[, 1] - qnorm(.975) * q2_summary[, 2]),
                       or_upper = exp(q2_summary[, 1] + qnorm(.975) * q2_summary[, 2]), row.names = NULL)
save_table(q2_coefs, "q2_logistic_coefficients.csv")

# Select three observed covariate profiles using predictors alone, avoiding invented combinations.
target_lac <- as.numeric(quantile(pair$lac, c(.25, .5, .75), type = 1))
modal_diagnosis <- names(which.max(table(pair$dx1_category)))
modal_sex <- as.numeric(names(which.max(table(pair$sex))))
profile_indices <- vapply(target_lac, function(lac_value) {
  candidates <- which(pair$lac == lac_value)
  group <- candidates[as.character(pair$dx1_category[candidates]) == modal_diagnosis]
  if (length(group)) candidates <- group
  group <- candidates[pair$sex[candidates] == modal_sex]
  if (length(group)) candidates <- group
  distance <- abs(pair$age[candidates] - median(pair$age)) / max(1, IQR(pair$age)) +
    abs(pair$MEWS[candidates] - median(pair$MEWS)) / max(1, IQR(pair$MEWS))
  candidates[which.min(distance)]
}, integer(1))
profiles <- pair[profile_indices, c("lac", covariates)]
profiles$profile <- paste0("P", seq_len(nrow(profiles)))
profiles$lac_quantile <- c(.25, .5, .75)

# Calculate HC0 intervals for conditional means and logit-Wald intervals for exceedance probabilities.
prediction_design <- function(fit, newdata) {
  design <- model.matrix(delete.response(terms(fit)), newdata,
                         contrasts.arg = fit$contrasts, xlev = fit$xlevels)
  design[, names(coef(fit)), drop = FALSE]
}
h <- prediction_design(fit_q1, profiles)
profiles$q1 <- drop(h %*% coef(fit_q1))
profiles$q1_hc0_se <- sqrt(rowSums((h %*% covariance_hc0) * h))
profiles$q1_lower <- profiles$q1 - qnorm(.975) * profiles$q1_hc0_se
profiles$q1_upper <- profiles$q1 + qnorm(.975) * profiles$q1_hc0_se
q2_pred <- predict(fit_q2, newdata = profiles, type = "link", se.fit = TRUE)
profiles$q2 <- plogis(q2_pred$fit)
profiles$q2_lower <- plogis(q2_pred$fit - qnorm(.975) * q2_pred$se.fit)
profiles$q2_upper <- plogis(q2_pred$fit + qnorm(.975) * q2_pred$se.fit)

# Local counts describe support density; neighborhood averages are not used to estimate the conditional target.
profiles$local_n <- vapply(seq_len(nrow(profiles)), function(i) {
  sum(pair$sex == profiles$sex[i] & pair$dx1_category == profiles$dx1_category[i] &
        abs(pair$age - profiles$age[i]) <= 10 &
        abs(pair$MEWS - profiles$MEWS[i]) <= 1 & abs(pair$lac - profiles$lac[i]) <= .5)
}, integer(1))

# Negative linear predictions motivate a positive-mean comparison; quasi-Poisson supplies a mean estimating equation.
stopifnot(all(pair$ddim >= 0))
fit_q1_log <- glm(ddim ~ lac + age + sex + MEWS + dx1_category,
                  family = quasipoisson(link = "log"), data = pair, na.action = na.fail,
                  control = glm.control(maxit = 100))
stopifnot(fit_q1_log$converged, all(is.finite(coef(fit_q1_log))))
log_design <- model.matrix(fit_q1_log)
log_mean <- fitted(fit_q1_log)
log_bread_inverse <- solve(crossprod(log_design, log_design * as.numeric(log_mean)))
log_score <- log_design * as.numeric(pair$ddim - log_mean)
log_covariance <- log_bread_inverse %*% crossprod(log_score) %*% log_bread_inverse
log_se <- sqrt(diag(log_covariance))
save_table(data.frame(term = names(coef(fit_q1_log)), estimate = coef(fit_q1_log),
                      robust_se = log_se, mean_ratio = exp(coef(fit_q1_log)),
                      ratio_lower = exp(coef(fit_q1_log) - qnorm(.975) * log_se),
                      ratio_upper = exp(coef(fit_q1_log) + qnorm(.975) * log_se)),
           "q1_log_mean_coefficients.csv")
log_h <- prediction_design(fit_q1_log, profiles)
log_prediction <- drop(log_h %*% coef(fit_q1_log))
log_prediction_se <- sqrt(rowSums((log_h %*% log_covariance) * log_h))
profiles$q1_log_mean <- exp(log_prediction)
profiles$q1_log_lower <- exp(log_prediction - qnorm(.975) * log_prediction_se)
profiles$q1_log_upper <- exp(log_prediction + qnorm(.975) * log_prediction_se)
save_table(profiles, "q1_q2_profile_estimates.csv")

# Summarize model diagnostics without interpreting in-sample measures as external validation.
diagnostics <- data.frame(
  N = nrow(pair), threshold = threshold, exceeded = sum(pair$exceed),
  empirical_exceedance = mean(pair$exceed), q1_r_squared = summary(fit_q1)$r.squared,
  q1_negative_fitted_count = sum(fitted(fit_q1) < 0), q1_min_fitted = min(fitted(fit_q1)),
  q1_max_cooks_distance = max(cooks.distance(fit_q1)),
  q1_log_converged = fit_q1_log$converged, q1_log_min_fitted = min(log_mean),
  q1_log_max_fitted = max(log_mean),
  q2_converged = fit_q2$converged, q2_design_rank = fit_q2$rank,
  q2_parameter_count = length(coef(fit_q2)), q2_min_fitted = min(fitted(fit_q2)),
  q2_max_fitted = max(fitted(fit_q2)), q2_max_abs_coefficient = max(abs(coef(fit_q2))),
  q2_apparent_brier = mean((pair$exceed - fitted(fit_q2))^2))
save_table(diagnostics, "model_diagnostics.csv")

# Record variable ranges and aggregate coding checks without exporting names or patient identifiers.
variable_summary <- do.call(rbind, lapply(c("age", "MEWS", "lac", "ddim"), function(variable) {
  values <- analysis[[variable]][is.finite(analysis[[variable]])]
  data.frame(variable = variable, n = length(values), min = min(values),
             q25 = quantile(values, .25, names = FALSE), median = median(values),
             mean = mean(values), q75 = quantile(values, .75, names = FALSE), max = max(values))
}))
save_table(variable_summary, "variable_summary.csv")

# Group in-sample predicted probabilities for a descriptive calibration diagnostic.
calibration <- data.frame(predicted = fitted(fit_q2), observed = pair$exceed)
calibration$group <- dplyr::ntile(calibration$predicted, 10)
calibration_summary <- calibration %>% group_by(group) %>%
  summarise(n = n(), predicted = mean(predicted), observed = mean(observed), .groups = "drop")
save_table(calibration_summary, "q2_apparent_calibration.csv")
calibration_plot <- ggplot(calibration_summary, aes(predicted, observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.8, colour = "#176B87") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "D-dimer exceedance: apparent calibration", x = "Mean fitted exceedance probability",
       y = "Observed exceedance fraction",
       subtitle = "Ten groups of fitted probabilities in the pair-observed sample",
       caption = "Threshold: 0.5 on the recorded DDIM scale. Predictions and outcomes use the same fitting sample.") +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "q2_apparent_calibration.png"), calibration_plot,
        width = 8, height = 6, dpi = 200, bg = "white")

# Save the complete model output and software versions for verification against the thesis.
capture.output(summary(fit_q1), summary(fit_q2), summary(fit_q1_log),
               as.data.frame(profiles), diagnostics, sessionInfo(),
               file = file.path(output_dir, "R_output.txt"))
print(profiles)
print(q1_coefs[q1_coefs$term %in% c("lac", "age", "MEWS", "sex"), ])
print(q2_coefs[q2_coefs$term %in% c("lac", "age", "MEWS", "sex"), ])
print(diagnostics)
