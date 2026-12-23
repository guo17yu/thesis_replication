# Use UTF-8 for source files on Windows.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE","English_United States.utf8")
}
if (exists('dataset_DX')) stop('Use Rscript --vanilla in a fresh session.')
# Fit the estimators using only the released observations.
Sys.setlocale("LC_COLLATE","C")
library(dplyr)
library(ggplot2)
root <- getwd()
run_file <- function(name) source(file.path(root,"R",name),encoding="UTF-8",local=globalenv())
dir.create("results",showWarnings=FALSE)
dataset_DX <- read.csv("data/synthetic.csv")
dataset_DX$dx1_category <- factor(dataset_DX$dx1_category)
setwd("results")
run_file("ddim.R")
run_file("age.R")
run_file("Cells_11_12_missing_group_bounds.R")
run_file("Cells_13_15_missing_group_bounds.R")
run_file("bounds_ci.R")
run_file("Cell17_bounds_results_tables.R")
run_file("Cell16_gamma_sensitivity.R")
run_file("figures.R")
export_figures(private=FALSE)
plot_synthetic_bounds()
setwd(root)

# Cross-check both grid sizes with the independent CSV entry point.
stopifnot(!is.null(cj),all(is.finite(cj$lower)),all(is.finite(cj$upper)))
reference <- read.csv("expected/check.csv")
ref <- reference[reference$model=="full",]
stopifnot(max(abs(cj$lower-ref$lower),abs(cj$upper-ref$upper))<1e-6)
cat("PASS: synthetic workflow and both CJMS grids.\n")
run_file("verify_outputs.R")
