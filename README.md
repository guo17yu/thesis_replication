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

## Guide to the reference results

`run_all.R` writes to `results/` and checks the published synthetic run under [expected/run_all](expected/run_all). It never refreshes the reference by copying a new run over it. The original run supplies the tables and figures. The two thesis tables also include newly calculated endpoint intervals from the same synthetic records.

| Analysis | Outputs under expected/run_all |
| --- | --- |
| Cohort, variables and DDIM missingness | [ddim_queries](expected/run_all/ddim_queries): cohort_counts, variable_summary, mod0, mod1 and reverse |
| DDIM conditional mean and exceedance | [Profile estimates](expected/run_all/ddim_queries/q1_q2_profile_estimates.csv), HC0 and log-mean fits, logistic coefficients, diagnostics and apparent calibration |
| Age and DDIM testing | [Age predictions](expected/run_all/ddim_queries/standardized_age.csv) and two age plots |
| Standardized outcome contrast | [Risk difference](expected/run_all/revised_results/standardized_risk_contrast.csv) and all 1,000 bootstrap draws in outcome_bootstrap.csv |
| LAC missingness and bounds | [Method comparison](expected/run_all/revised_results/thesis_tables/bounds_comparison.csv), pattern counts, conditional predictions and CJMS profile diagnostics on both grids |
| Age-specific LAC means | [Subgroup bounds](expected/run_all/revised_results/thesis_tables/age_bounds_precise.csv) and the weighted endpoint check |
| Sensitivity to self-masking | [gamma_results](expected/run_all/gamma_results): Gamma and empirical curves, scenarios, fitted model, numerical and tail diagnostics, PIT and comparison plots |

For direct, regression, standard and restricted JMS estimates, the two pairs of CI columns give separate pointwise 95% Wald intervals for the lower and upper endpoints under independent sampling and fixed limits. These do not give joint coverage or a CI for the partially identified mean. The age table uses within-group observations. CJMS is a feasibility experiment. Its CI fields remain NA even for a feasible grid because the sample-mean calculation does not account for fitting the auxiliary models and solving the constrained optimization.

The check compares 39 CSV files in row order with tolerance 1e-6 times the larger of 1 and the absolute reference value. It checks that six PNGs, two PDFs and three text reports exist and are nonempty. Rendering and session details can vary. Saved R model objects and the automatic Rplots.pdf remain local. The separate check.R, stress.R and generator summaries remain in expected/ at the top level.

## Figure exports

The private workflow writes the five PNGs used by the thesis to `private_results/figures/` with the relative paths below. The public workflow writes synthetic illustrations to `results/figures/`. Only the private workflow can reproduce the clinical and semi-synthetic results.

| Relative path | Content | Script |
| --- | --- | --- |
| `age_fitted_prob.png` | Fitted D-dimer missingness probabilities | R/age.R |
| `age_stan_prob.png` | Standardized probabilities, pointwise 95% intervals and observed ages | R/age.R |
| `q2_apparent_calibration.png` | Ten groups of predicted exceedance probabilities | R/ddim.R |
| `TUM-THESIS/sensitivity_ana.png` | Two sensitivity curves, copied from gamma_model_comparison.png | R/Cell16_gamma_sensitivity.R |
| `TUM-THESIS/simulation_bounds.png` | Semi-synthetic CJMS using clinical covariates, private only | R/Cell18_conditional_JMS_semisimulation.R |
| `simulation_bounds_synthetic.png` | Additional fully synthetic CJMS illustration, public only | R/figures.R |

The age curve uses a 120-point display grid. The annual CSV retains the original integer-age grid. See the [fully synthetic plot](expected/simulation_bounds_synthetic.png) for the public experiment. Its dashed line uses the generating mean from expected/truth.csv. Keep it separate from the semi-synthetic figure.
