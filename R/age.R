# Reproduce missingness regressions, reverse regression and age standardization.
obs <- analysis[analysis$R_lac==0,]
mod0 <- glm(R_ddim~sex+age+dx1_category+MEWS,analysis,family=binomial())
mod1 <- glm(R_ddim~sex+age+MEWS+lac+dx1_category,obs,family=binomial())
reverse <- lm(lac~ddim+sex+age+MEWS+dx1_category,data=pair)
for(nm in c("mod0","mod1","reverse"))
  write.csv(coef(summary(get(nm))),file.path(output_dir,paste0(nm,".csv")))
std_age <- t(vapply(seq(min(obs$age),max(obs$age)),function(a){
 new <- obs
 new$age <- a
 X <- model.matrix(delete.response(terms(mod1)),new)
 v <- plogis(drop(X%*%coef(mod1)))
 m <- mean(v)
 grad <- colMeans(X*(v*(1-v)))/(m*(1-m))
 se <- sqrt(drop(t(grad)%*%vcov(mod1)%*%grad))
 lim <- plogis(qlogis(m)+c(-1,1)*1.96*se)
 c(age=a,prob=m,lower=lim[1],upper=lim[2])
},numeric(4)))
write.csv(std_age,file.path(output_dir,"standardized_age.csv"),row.names=FALSE)
p1 <- ggplot(data.frame(age=obs$age,prob=fitted(mod1)),aes(age,prob))+
 geom_point(alpha=.18,colour="#176B87")+theme_minimal()+labs(y="Fitted P(R_D = 1)",x="Age")
p2 <- ggplot(as.data.frame(std_age),aes(age,prob))+
 geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.18)+geom_line(colour="#176B87")+
 theme_minimal()+labs(y="Standardized P(R_D = 1)",x="Age")
ggsave(file.path(output_dir,"age_fitted_prob.png"),p1,width=7,height=4)
ggsave(file.path(output_dir,"age_stan_prob.png"),p2,width=7,height=4)
