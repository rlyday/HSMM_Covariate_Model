# Version 0.1.7 patch notes

## Added

- Automatic CSV export of every state-specific Gaussian emission mean vector.
- Automatic CSV export of every state-specific Gaussian emission covariance
  matrix.
- Automatic CSV export of the complete embedded-state transition-probability
  matrix.
- `state_mean_vector_table()` for a tidy mean vector for one fitted state.
- `state_covariance_matrix_table()` for a labeled covariance matrix for one
  fitted state.
- `transition_probability_table()` for a labeled transition matrix.
- `save_model_parameter_csvs()` to write all of these files to a selected
  output folder.

## Output filenames

For each fitted state, the analysis writes:

```text
state_1_mean_vector.csv
state_1_covariance_matrix.csv
state_2_mean_vector.csv
state_2_covariance_matrix.csv
...
```

The transition matrix is written as:

```text
transition_probabilities.csv
```

All files are written directly to `OUTPUT_DIR`.

## Scale note

When `STANDARDIZE <- TRUE`, the emission mean vectors and covariance matrices
are on the within-subject standardized measurement scale used during fitting.
Custom variable labels supplied through `FIGURE_REGION_LABELS` are also used in
the parameter CSV files.

## Retained from version 0.1.6

- Subject-specific HSMM Viterbi decoding through `mhsmm` 0.4.21.
- Viterbi and marginal state-sequence CSV exports.
- Optional posterior-probability CSV export.
- Viterbi-based state-sequence figures.

## Retained convergence behavior

The EM convergence test matches `mhsmm::hsmmfit()`:

```text
iteration > 2 and abs(current log-likelihood - previous log-likelihood) < tolerance
```

The likelihood-decrease safeguard remains in place.
