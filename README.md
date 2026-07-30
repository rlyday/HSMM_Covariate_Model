# CodeForSharing

# Covariate-dependent hidden semi-Markov model

## Version 0.1.7 parameter CSV export update

This release automatically saves each state's Gaussian emission mean vector and
covariance matrix as separate CSV files, along with the complete embedded-state
transition-probability matrix. The subject-specific HSMM Viterbi decoding added
in version 0.1.6 is retained.

The absolute log-likelihood convergence fix introduced in version 0.1.5.1 is
also retained.


This folder contains research-oriented R scripts for fitting a hidden semi-Markov model (HSMM) in which subject-level, time-invariant covariates affect state dwell-time distributions.

The implementation uses multivariate Gaussian state-dependent emissions and the compiled backward and Viterbi routines in `mhsmm`. It supports Gamma and shifted-Poisson dwell models, automatic grouping of subjects with identical covariate design rows, posterior state probabilities, subject-specific Viterbi decoding, publication-oriented diagnostic figures, and subject-level bootstrap inference.

## Software status

Version 0.1.7 is research software rather than a formal R package. It was developed and tested with:

- R 4.3.3
- `mhsmm` 0.4.21
- `mvtnorm` 1.2-4
- Windows 11

The implementation calls an internal compiled routine from `mhsmm`, so run `INSTALLATION_CHECK.R` and the included example before fitting a large dataset.

## Folder contents

```text
R/                         Core model implementation and plotting helpers
examples/run_example.R     Fully runnable example analysis
examples/example_data/     Small simulated example dataset
analysis_template.R        Template to copy and edit for a new analysis
INSTALLATION_CHECK.R       Package and compiled-routine check
QUICK_START.md             Minimal setup instructions
README.md                  Full user guide
VERSION                    Software version
```

## Install required packages

```r
install.packages(c("mhsmm", "mvtnorm"))
```

Install `readxl` only when importing Excel subject files:

```r
install.packages("readxl")
```

No state-alignment package is required. Bootstrap alignment uses an internal pure-R Hungarian assignment solver.

## First run

Open R with this folder as the working directory, then run:

```r
source("INSTALLATION_CHECK.R")
source("examples/run_example.R")
```

The example uses 24 simulated subjects, 160 observations per subject, four regions, three states, and a shifted-Poisson dwell model. It writes numerical results and figures to `examples/example_output/`.

## Supported data formats

### 1. List of subject matrices

This is the preferred in-memory format. Each matrix contains time points in rows and regions in columns.

```r
subject_data <- list(
  subject1 = matrix(..., nrow = 490, ncol = 55),
  subject2 = matrix(..., nrow = 475, ncol = 55)
)
```

Subjects may have unequal sequence lengths, but all subjects must have the same number of regions.

### 2. Stacked matrix plus sequence lengths

```r
stacked_data <- as.matrix(read.csv("stacked_timeseries.csv"))
lengths <- read.csv("lengths.csv")$length
```

Then pass both `data = stacked_data` and `lengths = lengths` to `fit_covariate_hsmm()`.

### 3. ZIP or folder containing one Excel file per subject

```r
subject_data <- read_subject_excel_zip(
  "subject_files.zip",
  col_names = FALSE
)
```

Excel files are ordered naturally by the first number in each filename, so `sub2.xlsx` is placed before `sub10.xlsx`.

### Covariate table

The covariate table must contain one row per subject. Its row order must match the subject order unless an explicit ID column is supplied.

```r
covariates <- read_covariates_csv("covariates.csv")
```

With named subject matrices and an ID column:

```r
fit <- fit_covariate_hsmm(
  data = subject_data,
  covariates = covariates,
  formula = ~ sex + age,
  subject_id_col = "SubjectID",
  n_states = 4,
  dwell = "gamma"
)
```

## Model fitting

Load the functions once per R session:

```r
source("R/load_all.R")
```

### EM convergence rule

The `tolerance` argument is an **absolute** tolerance on the total observed-data log-likelihood, matching `mhsmm::hsmmfit()`. Beginning at iteration 3, fitting stops when:

```text
abs(loglik_current - loglik_previous) < tolerance
```

With the default `tolerance = 1e-4`, a fit is not considered converged while the total log-likelihood is still changing by whole units. For large datasets, increase `max_iter` as needed rather than replacing this with a relative tolerance.

### Gamma dwell model

```r
gamma_fit <- fit_covariate_hsmm(
  data = subject_data,
  covariates = covariates,
  formula = ~ sex + age + diagnosis,
  n_states = 4,
  dwell = "gamma",
  standardize = TRUE,
  max_dwell = 100,
  max_iter = 100,
  tolerance = 1e-4,
  seed = 1234,
  verbose = TRUE
)
```

For state `k`, the Gamma model uses

```text
mu_ik = exp(x_i' beta_k)
U_ik ~ Gamma(shape = alpha_k, scale = mu_ik / alpha_k)
```

Therefore, `exp(beta)` is the multiplicative change in expected dwell time for a one-unit covariate increase, holding the remaining covariates fixed.

### Shifted-Poisson dwell model

```r
poisson_fit <- fit_covariate_hsmm(
  data = subject_data,
  covariates = covariates,
  formula = ~ sex + age + diagnosis,
  n_states = 4,
  dwell = "shifted_poisson",
  standardize = TRUE,
  max_dwell = 100,
  max_iter = 100,
  tolerance = 1e-4,
  seed = 1234,
  verbose = TRUE
)
```

The model is

```text
U_ik = 1 + V_ik
V_ik ~ Poisson(lambda_ik)
lambda_ik = exp(x_i' beta_k)
```

Thus, `exp(beta)` is a multiplicative effect on `lambda`, which equals expected dwell time minus one. It is not exactly a multiplicative effect on the complete expected dwell time `1 + lambda`.

## Initialization

The implementation uses one reproducible initialization:

- Equal initial-state probabilities.
- Zero self-transition probabilities and equal off-diagonal transition probabilities.
- State emission means and covariance matrices initialized from equal temporal segments of each subject's scan.
- Reproducible random dwell-parameter starting values.

Set `seed` to reproduce the initialization. Multiple starting values are not included in this version.

## Standardization

With `standardize = TRUE`, every region is centered and scaled separately within each subject. This matches the original analysis workflow. A region with zero or undefined within-subject variance causes an error.

Missing or non-finite time-series values must be handled before fitting. The wrapper does not silently remove time points because that would alter sequence boundaries.

## Automatic covariate grouping

The covariate design matrix is created using `model.matrix()`. Subjects with exactly identical design rows are processed together in one call to the compiled E-step. Continuous covariates are not rounded or categorized. When every design row is unique, the method performs one E-step call per subject.

Version 0.1.4 requires an intercept in the dwell-time formula.

## Choosing `max_dwell`

`max_dwell` is the largest dwell duration represented in the E-step. A value that is too small can truncate meaningful tail probability. Every fit contains a `tail_diagnostic` table, and a warning is generated when fitted mass near the boundary is appreciable.

Inspect:

```r
fit$tail_diagnostic
max(fit$tail_diagnostic$boundary_mass)
```

Increase `max_dwell` and refit when boundary flags are present.

## Main outputs

```r
print(fit)
summary(fit)
coef(fit)
expected_state_occupancy(fit)
expected_state_visits(fit)
fitted_expected_dwell(fit)
posterior_probabilities(fit, subject = 1)
viterbi_states(fit, subject = 1)
decoded_states(fit, subject = 1)
state_sequence_table(fit, method = "viterbi")
state_sequence_table(fit, method = "marginal")
posterior_probability_table(fit)
state_mean_vector_table(fit, state = 1)
state_covariance_matrix_table(fit, state = 1)
transition_probability_table(fit)
save_model_parameter_csvs(fit, output_dir = "analysis_output")
state_correlation_matrices(fit)
dwell_distribution_data(fit)
```

The fitted object contains:

- State-specific dwell-regression coefficients.
- Gamma shape parameters, when applicable.
- State emission means and covariance matrices.
- Embedded-state transition matrix and initial probabilities.
- Observed log-likelihood history.
- Smoothed posterior state probabilities.
- Pointwise maximum-posterior state assignments.
- Tail-boundary diagnostics.
- The fitted data and design rows needed to reconstruct subject-specific
  Viterbi paths when `keep_data = TRUE`.

`viterbi_states()` returns the most likely complete HSMM path for one, several, or all subjects. It calls the
compiled Viterbi decoder in `mhsmm` separately for each subject after replacing
the model's reference sojourn distribution with that subject's fitted
covariate-dependent dwell probability matrix.

`decoded_states()` remains available for marginal posterior decoding. It
independently selects the state with the largest smoothed posterior probability
at each time point. This is useful for pointwise interpretation and comparison,
but it is not constrained to be the most likely complete path.

The standard analysis template saves:

```text
state_1_mean_vector.csv
state_1_covariance_matrix.csv
state_2_mean_vector.csv
state_2_covariance_matrix.csv
...
transition_probabilities.csv
viterbi_state_sequences.csv
marginal_map_state_sequences.csv
posterior_state_probabilities.csv
```

There is one mean-vector and covariance-matrix file for every fitted state. The
transition CSV is arranged with one row per origin state and one column per
destination state. The posterior file is controlled by
`SAVE_POSTERIOR_PROBABILITIES` because it can be large for long sequences.

When `standardize = TRUE`, the emission means and covariance matrices are on the
within-subject standardized measurement scale used to fit the model. Set
`FIGURE_REGION_LABELS` in `analysis_template.R` to supply custom variable labels
for both these parameter CSV files and the correlation figures.

## Viterbi versus marginal decoding

Use Viterbi sequences as the primary hard state trajectory when summarizing
state visits, transition timing, or realized dwell lengths. Use posterior
probabilities to assess uncertainty at each time point. The marginal
maximum-posterior sequence is retained as a sensitivity comparison.

Because dwell distributions depend on subject-level covariates, a single
reference-profile Viterbi call would be incorrect. This implementation decodes
subjects one at a time and supplies the appropriate fitted dwell matrix for
each subject.

## Figures

The plotting helpers use base R graphics and therefore require no additional plotting package. The analysis template can automatically save:

- A transition-probability heat map with probabilities printed in each cell.
- A raster plot of Viterbi state sequences for selected subjects by default.
- Detailed posterior-probability plots with a Viterbi sequence strip by default.
- A common-scale panel of state-specific correlation matrices.
- A separate correlation heat map for every state.
- State-specific fitted sojourn distributions at selected covariate profiles.

Save the complete figure set with:

```r
save_covariate_hsmm_figures(
  fit = fit,
  output_dir = "analysis_output/figures",
  sequence_subjects = 1:12,
  posterior_subjects = 1,
  sequence_method = "viterbi"
)
```

The correlation figures are obtained by converting each fitted state covariance matrix to a correlation matrix. Supply `region_labels` when meaningful ROI or component names are available.

### Sojourn distributions at covariate profiles

For a model fit with `formula = ~ Sex + Age + CC`, profiles can be specified explicitly:

```r
profiles <- data.frame(
  Sex = c(0, 1, 0, 1),
  Age = c(10, 10, 15, 15),
  CC = c(0, 0, 0, 0)
)

profile_labels <- c(
  "Sex 0, age 10",
  "Sex 1, age 10",
  "Sex 0, age 15",
  "Sex 1, age 15"
)

plot_sojourn_distributions(
  fit,
  newdata = profiles,
  profile_labels = profile_labels,
  max_duration = 80,
  file = "analysis_output/figures/sojourn_distributions.png"
)
```

Every column required by the fitted formula must be included in `newdata`. Factor variables must use levels present in the fitted data. When `newdata = NULL`, the software creates a reference profile and a small set of one-at-a-time covariate contrasts automatically. Explicit profiles are preferable for final scientific figures because they make the intended comparison unambiguous.

For the Gamma model, the plotted curves are fitted Gamma densities and covariates alter the expected dwell time. For shifted Poisson, the plotted curves are probability masses on durations 1, 2, and so forth, and covariates alter `lambda = E(dwell) - 1`.

Individual plotting functions are also available:

```r
plot_transition_matrix(fit)
plot_state_sequences(fit, subjects = 1:12, sequence_method = "viterbi")
plot_subject_posterior(fit, subject = 1, sequence_method = "viterbi")
plot_all_state_correlations(fit)
plot_state_correlation_matrix(fit, state = 1)
plot_sojourn_distributions(fit, newdata = profiles)
```

## Choosing Gamma versus shifted Poisson

Fit both families using the same subjects, states, covariates, standardization, initialization seed, convergence tolerance, and `max_dwell`. Consider:

- Convergence and log-likelihood behavior.
- Tail-boundary diagnostics.
- State occupancy and state stability.
- Scientific plausibility of the dwell-time variance assumption.
- Subject-level held-out prediction or cross-validation.
- Whether substantive covariate conclusions are robust across families.

The current Gamma implementation evaluates a Gamma density at integer dwell durations, whereas shifted Poisson uses a discrete probability mass. Consequently, raw cross-family likelihood, AIC, and BIC comparisons should be treated as descriptive rather than definitive.

## Subject-level bootstrap inference

The bootstrap resamples entire subjects, retaining each sampled subject's full time series and covariate row. Every replicate is fully refitted. States are then aligned to the original full-data fit using a globally optimal one-to-one assignment based primarily on emission covariance similarity, with a smaller contribution from emission mean similarity.

Begin with a small software test:

```r
boot_test <- bootstrap_covariate_hsmm(
  fit = gamma_fit,
  B = 5,
  seed = 2026,
  checkpoint_file = "bootstrap_test_checkpoint.rds",
  resume = TRUE,
  verbose = TRUE
)
```

Then use a larger number of replicates for inference:

```r
boot <- bootstrap_covariate_hsmm(
  fit = gamma_fit,
  B = 200,
  seed = 2026,
  checkpoint_file = "bootstrap_B200_checkpoint.rds",
  resume = TRUE,
  verbose = TRUE
)
```

Inspect and save results:

```r
print(boot)
bootstrap_failures(boot)
write.csv(boot$inference, "bootstrap_inference.csv", row.names = FALSE)
saveRDS(boot, "bootstrap_results.rds")
```

Checkpointing allows an interrupted serial bootstrap to resume. The default `warm_start = TRUE` starts each bootstrap fit from the original fitted parameters but still performs a complete EM refit.

A small number of bootstrap replicates is only a software test. Approximately 200 replicates is a reasonable starting point for standard errors and Wald inference; 500 or more is preferable for stable percentile intervals.

## Checks before reporting results

1. Confirm that the model converged.
2. Inspect the full log-likelihood history.
3. Confirm that transition rows sum to one and the diagonal is zero.
4. Inspect expected state occupancy and expected state visits.
5. Inspect posterior probabilities and state-specific emission patterns.
6. Confirm that the `max_dwell` boundary diagnostic is acceptable.
7. Review optimizer warnings and bootstrap failure rates.
8. Assess sensitivity to another scientifically plausible dwell family.

## Known limitations

- Calls an internal compiled routine from `mhsmm` 0.4.21.
- No guarantee of the global optimum and no multiple-start search.
- No high-dimensional covariance regularization or shrinkage.
- No time-varying covariates.
- No automatic missing-data handling.
- Bootstrap execution is serial in this version.
- State labels are arbitrary and must be interpreted through their emission/connectivity structure.
