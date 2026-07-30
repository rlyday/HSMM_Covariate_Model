# ============================================================
# Runnable CovariateHSMM example
# ============================================================

.find_project_root <- function() {
  source_files <- unlist(
    lapply(sys.frames(), function(frame) {
      value <- frame$ofile
      if (is.null(value) || length(value) == 0L || is.na(value[1L]) || !nzchar(value[1L])) {
        character(0)
      } else {
        as.character(value[1L])
      }
    }),
    use.names = FALSE
  )

  matches <- source_files[basename(source_files) == "run_example.R"]
  if (length(matches) > 0L) {
    return(dirname(dirname(normalizePath(tail(matches, 1L), mustWork = TRUE))))
  }

  candidates <- c(getwd(), dirname(getwd()))
  candidates <- candidates[file.exists(file.path(candidates, "R", "load_all.R"))]
  if (length(candidates) == 0L) {
    stop("Could not locate the project root. Set the working directory to the extracted folder.", call. = FALSE)
  }
  normalizePath(candidates[1L], mustWork = TRUE)
}

project_root <- .find_project_root()
source(file.path(project_root, "R", "load_all.R"))

example_dir <- file.path(project_root, "examples", "example_data")
output_dir <- file.path(project_root, "examples", "example_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read the included stacked example data.
stacked_data <- as.matrix(
  utils::read.csv(file.path(example_dir, "stacked_timeseries.csv"), check.names = FALSE)
)
lengths <- utils::read.csv(file.path(example_dir, "lengths.csv"))$length
covariates <- read_covariates_csv(
  file.path(example_dir, "covariates.csv"),
  subject_id_col = "SubjectID"
)

stopifnot(sum(lengths) == nrow(stacked_data))
stopifnot(length(lengths) == nrow(covariates))

# Fit the shifted-Poisson model used to generate the example.
example_fit <- fit_covariate_hsmm(
  data = stacked_data,
  lengths = lengths,
  covariates = covariates,
  formula = ~ Group + AgeCentered,
  subject_id_col = "SubjectID",
  n_states = 3,
  dwell = "shifted_poisson",
  standardize = TRUE,
  max_dwell = 80,
  max_iter = 30,
  tolerance = 1e-4,
  seed = 1234,
  verbose = TRUE
)

print(example_fit)
print(summary(example_fit))
cat("\nMaximum fitted boundary mass:", max(example_fit$tail_diagnostic$boundary_mass), "\n")

saveRDS(example_fit, file.path(output_dir, "example_fit.rds"))
utils::write.csv(coef(example_fit), file.path(output_dir, "estimated_coefficients.csv"), row.names = FALSE)
utils::write.csv(expected_state_occupancy(example_fit), file.path(output_dir, "state_occupancy.csv"), row.names = FALSE)
utils::write.csv(expected_state_visits(example_fit), file.path(output_dir, "expected_state_visits.csv"), row.names = FALSE)
utils::write.csv(fitted_expected_dwell(example_fit), file.path(output_dir, "fitted_expected_dwell.csv"), row.names = FALSE)
utils::write.csv(example_fit$tail_diagnostic, file.path(output_dir, "tail_diagnostic.csv"), row.names = FALSE)

# Save one mean-vector CSV and one covariance-matrix CSV per state, plus the
# complete transition-probability matrix. Because standardize = TRUE above, the
# emission parameters are on the within-subject standardized scale.
example_parameter_files <- save_model_parameter_csvs(
  fit = example_fit,
  output_dir = output_dir
)
stopifnot(
  length(example_parameter_files$mean_vectors) == example_fit$n_states,
  length(example_parameter_files$covariance_matrices) == example_fit$n_states,
  all(file.exists(example_parameter_files$mean_vectors)),
  all(file.exists(example_parameter_files$covariance_matrices)),
  file.exists(example_parameter_files$transition_probabilities)
)

# Save both sequence decoders and the full posterior probabilities.
example_viterbi <- viterbi_states(example_fit)
stopifnot(
  length(example_viterbi) == example_fit$n_subjects,
  identical(
    unname(vapply(example_viterbi, length, integer(1))),
    unname(example_fit$data$lengths)
  )
)
utils::write.csv(
  state_sequence_table(example_fit, method = "viterbi"),
  file.path(output_dir, "viterbi_state_sequences.csv"),
  row.names = FALSE
)
utils::write.csv(
  state_sequence_table(example_fit, method = "marginal"),
  file.path(output_dir, "marginal_map_state_sequences.csv"),
  row.names = FALSE
)
utils::write.csv(
  posterior_probability_table(example_fit),
  file.path(output_dir, "posterior_state_probabilities.csv"),
  row.names = FALSE
)

# Save publication-oriented diagnostic and interpretation figures.
example_profiles <- data.frame(
  Group = c(0, 1, 0, 1),
  AgeCentered = c(-1, -1, 1, 1)
)
example_profile_labels <- c(
  "Group 0, younger",
  "Group 1, younger",
  "Group 0, older",
  "Group 1, older"
)

save_covariate_hsmm_figures(
  fit = example_fit,
  output_dir = file.path(output_dir, "figures"),
  prefix = "example_shifted_poisson",
  sequence_subjects = 1:12,
  posterior_subjects = 1,
  dwell_profiles = example_profiles,
  dwell_profile_labels = example_profile_labels,
  dwell_max_duration = 60,
  save_individual_correlations = TRUE,
  sequence_method = "viterbi"
)

# State labels are arbitrary. The included true coefficients are for learning;
# formal recovery comparisons require aligning fitted states to generating states.
true_beta <- utils::read.csv(file.path(example_dir, "true_dwell_coefficients.csv"))
cat("\nGenerating dwell coefficients (state labels may differ from fitted labels):\n")
print(true_beta)

# Optional bootstrap software test. Change to TRUE to run three replicates.
RUN_BOOTSTRAP_TEST <- FALSE

if (RUN_BOOTSTRAP_TEST) {
  example_boot <- bootstrap_covariate_hsmm(
    fit = example_fit,
    B = 3,
    seed = 2026,
    checkpoint_file = file.path(output_dir, "example_bootstrap_B3_checkpoint.rds"),
    resume = TRUE,
    verbose = TRUE
  )
  print(example_boot)
  print(bootstrap_failures(example_boot))
  saveRDS(example_boot, file.path(output_dir, "example_bootstrap_B3.rds"))
  utils::write.csv(
    example_boot$inference,
    file.path(output_dir, "example_bootstrap_B3_inference.csv"),
    row.names = FALSE
  )
}

cat("\nExample complete. Results were written to:\n", output_dir, "\n", sep = "")
