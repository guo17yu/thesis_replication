# thesis_replication

## Recoverability and partial identification of lactate

This replication package includes a fully synthetic CSV. It contains no original patient rows, real covariates, fitted clinical parameters, identifiers, or clinical model objects. Use a fresh R process from the extracted repository root. R 4.3.2 was used for testing.

## Fast verification (base R only)

    Rscript --vanilla check.R

The check fits both logistic models on the observed CSV, solves the interval LP on 100 and 200 cells, and checks its fitted endpoints. Expected: 477 missing LAC records, zero incompatible profiles, refined bounds [2.797353, 2.881117]. See expected/check.csv. Grid refinement does not quantify sampling uncertainty.

## Main analysis

Install dplyr and ggplot2 once with install.packages(c("dplyr","ggplot2")). Then run:

    Rscript --vanilla run_all.R

The results/ directory includes DDIM Q1 and Q2 with intervals, calibration, age analysis, the exploratory risk contrast (1,000 bootstrap replications), Manski and conditional bounds, age strata, JMS scenarios, CJMS diagnostics, gamma sensitivity and plots. The bound endpoints are estimates under restrictions, not confidence limits. Caps, ordering and gamma models are illustrative scenarios and are not guaranteed by the simulation. The synthetic outcome and DDIM are auxiliary examples for software testing. The synthetic output cannot reproduce confidential clinical estimates.

## Generation and repeated experiments

    Rscript --vanilla R/generate.R
    Rscript --vanilla stress.R

The generator recreates data/synthetic.csv and writes an independent truth summary to results/synthetic/. It uses seeds 2026 for covariates, 1909 for LAC and missingness, and 2027 for DDIM and outcome. Age is sampled uniformly over integers 18 to 90, sex is binary, MEWS is binomial and nine diagnosis labels are approximately balanced. The logit of LAC missingness is -2 - .012(age-54) + .08(MEWS-3) + .08(sex-.5). For scaled lactate v in [0,1] and covariate offset t, g=expit(-3+5v+t) and q=expit(-1+t). A beta mixture makes the auxiliary moment hold in the generating population. LAC is .1+5.7v. R_lac and R_ddim use 1 for missing, 0 for observed. Hidden measurements are excluded from the CSV and estimation. The population truth is conditional on the fixed synthetic design.

stress.R uses the same fixed synthetic covariates and 100 paired new draws (seeds 2028 and 2029). It varies diagnosis sparsity or adds 5 log-odds units to DDIM missingness for unmeasured LAC only. It screens the exact quadratic range before discretization. A missing factor level or failed fit counts against full feasibility. The experiment evaluates feasibility only. The column any_single_class counts evaluable runs with any diagnosis reporting only one response class. The precomputed summaries in expected/ use synthetic data only.

## Restricted replication

For authorized local use, set THESIS_CSV to the path of a preprocessed clinical CSV with the same nine columns and coding as data/synthetic.csv. Then run Rscript --vanilla run_private.R in a separate private copy. Raw data conversion and local diagnostic text coding are excluded. This entry point runs the clinical and semi-synthetic analyses and compares them with the synthetic control. The reduced q regression is a post hoc diagnostic.

Do not publish clinical inputs, private_results/, logs, saved model objects or semi-synthetic records. The public workflow reproduces the synthetic experiment only.
