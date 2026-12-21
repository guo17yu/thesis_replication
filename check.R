# Use UTF-8 for source files on Windows.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE","English_United States.utf8")
}
# Run the fourth method directly on the public CSV with base R.
Sys.setlocale("LC_COLLATE","C")
source("R/compare.R",encoding="UTF-8")
d <- read.csv("data/synthetic.csv")
d$dx1_category <- factor(d$dx1_category)
z <- cjms(d,"synthetic")
print(z)
dir.create("results",showWarnings=FALSE)
write.csv(z,"results/check.csv",row.names=FALSE)
stopifnot(nrow(d)==3953,sum(d$R_lac)==477,all(z$incompatible[z$model=="full"]==0),
 abs(z$lower[3]-2.79735317)<1e-5,abs(z$upper[3]-2.88111734)<1e-5)
cat("PASS: fitted Conditional JMS on the fully synthetic CSV.\n")
