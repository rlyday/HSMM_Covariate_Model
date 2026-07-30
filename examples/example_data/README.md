# Example dataset

The example contains 24 simulated subjects with 160 observations and four regions per subject.

Files:

- `stacked_timeseries.csv`: all subject time series stacked vertically.
- `lengths.csv`: sequence length for each subject, in the same order as the stacked matrix.
- `covariates.csv`: subject ID, binary group, and centered age covariate.
- `true_dwell_coefficients.csv`: generating shifted-Poisson regression coefficients.
- `true_transition_matrix.csv`: generating embedded-state transition matrix.
- `true_states.csv`: generating hidden state at every time point.

The truth files are provided only for learning and validation. They are not used by the fitting script.
