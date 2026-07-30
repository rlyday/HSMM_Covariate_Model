# Quick start

1. Extract the entire ZIP into a new folder.
2. Open R and set the extracted folder as the working directory.
3. Install the required packages once:

```r
install.packages(c("mhsmm", "mvtnorm"))
```

Install `readxl` only when using Excel input files.

4. Check the local installation:

```r
source("INSTALLATION_CHECK.R")
```

5. Run the included example:

```r
source("examples/run_example.R")
```

6. Copy `analysis_template.R`, edit the input paths, model settings, and optional figure profiles, and run it section by section.
7. Inspect each `state_<n>_mean_vector.csv` and
   `state_<n>_covariance_matrix.csv`, plus `transition_probabilities.csv`.
8. Inspect `viterbi_state_sequences.csv`, `marginal_map_state_sequences.csv`,
   and, when enabled, `posterior_state_probabilities.csv`.
9. Inspect the transition, Viterbi state-sequence, posterior-probability,
   correlation, and sojourn-distribution figures written to the output folder.
10. Save the fitted object before beginning a bootstrap.
11. Test the bootstrap with `B = 5`, then start a new checkpoint with the final requested number of replicates.


## Convergence note

Version 0.1.7 retains the same stopping metric as `mhsmm::hsmmfit()`: the absolute change in total observed log-likelihood must be less than `tolerance` (default `1e-4`), with checking beginning at iteration 3. Large datasets may need a substantially larger `max_iter`.
