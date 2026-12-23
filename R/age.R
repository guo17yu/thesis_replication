# Reproduce missingness regressions, reverse regression and age standardization.
obs <- analysis[analysis$R_lac==0,]
mod0 <- glm(R_ddim~sex+age+dx1_category+MEWS,analysis,family=binomial())
mod1 <- glm(R_ddim~sex+age+MEWS+lac+dx1_category,obs,family=binomial())
reverse <- lm(lac~ddim+sex+age+MEWS+dx1_category,data=pair)
for(nm in c("mod0","mod1","reverse"))
  write.csv(coef(summary(get(nm))),file.path(output_dir,paste0(nm,".csv")))
standardize_age <- function(grid, critical) t(vapply(grid,function(a){
 new <- obs
 new$age <- a
 X <- model.matrix(delete.response(terms(mod1)),new)
 v <- plogis(drop(X%*%coef(mod1)))
 m <- mean(v)
 grad <- colMeans(X*(v*(1-v)))/(m*(1-m))
 se <- sqrt(drop(t(grad)%*%vcov(mod1)%*%grad))
 lim <- plogis(qlogis(m)+c(-1,1)*critical*se)
 c(age=a,prob=m,lower=lim[1],upper=lim[2])
},numeric(4)))
std_age <- standardize_age(seq(min(obs$age),max(obs$age)),1.96)
write.csv(std_age,file.path(output_dir,"standardized_age.csv"),row.names=FALSE)
# Preserve the annual CSV and use the thesis display grid for the smooth curve.
curve_data <- as.data.frame(standardize_age(seq(min(obs$age),max(obs$age),length.out=120),qnorm(.975)))
plot_data <- data.frame(age=obs$age,fitted_probability=fitted(mod1))
scatter_diag <- ggplot(plot_data, aes(age, fitted_probability)) +
  geom_point(alpha = .18, size = 1.15, colour = "#176B87") +
  labs(title = "Fitted D-dimer missingness probabilities by age",
       subtitle = paste0("LAC-observed analysis records (n = ", nrow(plot_data), ")"),
       x = "Age (years)", y = "Fitted probability of D-dimer missingness",
       caption = "Each point uses that record's observed covariates; variation also reflects sex, MEWS, diagnosis and LAC.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.caption = element_text(size = 9, hjust = 0))
curve_diag <- ggplot(curve_data, aes(age, prob)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#176B87", alpha = .17) +
  geom_line(colour = "#176B87", linewidth = 1) +
  geom_rug(data = plot_data, aes(x = age), inherit.aes = FALSE,
           alpha = .035, sides = "b") +
  labs(title = "Standardized D-dimer missingness probability by age",
       subtitle = "Averaged over the LAC-observed sample's sex, MEWS, diagnosis and lactate values",
       x = "Age (years)", y = "Standardized probability of D-dimer missingness",
       caption = "Shading: pointwise 95% model-based confidence intervals, conditional on the standardization covariates.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.caption = element_text(size = 9, hjust = 0))
ggsave(file.path(output_dir,"age_fitted_prob.png"),scatter_diag,width=9.5,height=5.8,dpi=220,bg="white")
ggsave(file.path(output_dir,"age_stan_prob.png"),curve_diag,width=9.5,height=5.8,dpi=220,bg="white")
