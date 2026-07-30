# =============================================================================
# COVARIATE-DEPENDENT HIDDEN SEMI-MARKOV MODEL (HSMM) ANALYSIS TEMPLATE
# =============================================================================
#
# PURPOSE
# -------
# This script provides a complete template for fitting a covariate-dependent
# hidden semi-Markov model using the functions in the accompanying R/ folder.
#
# HOW TO USE THIS SCRIPT
# ----------------------
# 1. Keep this script inside the main CodeForSharing folder, alongside R/.
# 2. Open the CodeForSharing project folder as your working directory in R.
# 3. Edit the values in SECTION 1: USER SETTINGS.
# 4. Run the script section by section.
# 5. Review all warnings, convergence information, and diagnostic output.
#
# IMPORTANT
# ---------
# Most users should only need to edit SECTION 1. The remaining sections read
# the data, fit the model, save results, create figures, and optionally run a
# bootstrap based on those settings.
# =============================================================================


# LOAD ALL ANALYSIS FUNCTIONS --------------------------------------------------
# This file sources the supporting R scripts in the correct order.
# The path is relative to the main CodeForSharing folder, so the working
# directory must be set to that folder before this line is run.
source("R/load_all.R")


# =============================================================================
# 1. USER SETTINGS
# =============================================================================

# ----------------------------------------------------------------------------
# 1A. CHOOSE THE INPUT FORMAT
# ----------------------------------------------------------------------------
# Select exactly ONE of the following input modes:
#
#   "excel_zip"
#       A ZIP file containing one Excel file per subject.
#
#   "excel_folder"
#       A folder containing one Excel file per subject.
#
#   "stacked_csv"
#       One CSV containing all subjects stacked vertically, plus a separate
#       lengths CSV that indicates how many rows belong to each subject.
#
#   "rds_list"
#       An RDS file containing a list of subject-level numeric matrices.
#
# Only the file paths required by the selected INPUT_MODE are used. The other
# path settings can remain as placeholders.
INPUT_MODE <- "excel_zip"


# ----------------------------------------------------------------------------
# 1B. SPECIFY INPUT FILE PATHS
# ----------------------------------------------------------------------------
# Replace the relevant placeholder paths with the actual paths on your computer.
# Forward slashes work in R on Windows, for example:
#   "C:/Users/YourName/Documents/Data/subject_files.zip"
#
# Double backslashes also work, for example:
#   "C:\\Users\\YourName\\Documents\\Data\\subject_files.zip"
#
# INPUT_MODE = "excel_zip":
EXCEL_ZIP_PATH <- "PATH/TO/subject_files.zip"

# INPUT_MODE = "excel_folder":
EXCEL_FOLDER_PATH <- "PATH/TO/subject_excel_folder"

# INPUT_MODE = "stacked_csv":
STACKED_CSV_PATH <- "PATH/TO/stacked_timeseries.csv"
LENGTHS_CSV_PATH <- "PATH/TO/lengths.csv"

# INPUT_MODE = "rds_list":
RDS_LIST_PATH <- "PATH/TO/subject_matrix_list.rds"

# Required for every input mode:
# This CSV contains one row per subject and the subject-level covariates used in
# DWELL_FORMULA below.
COVARIATE_CSV_PATH <- "PATH/TO/covariates.csv"


# ----------------------------------------------------------------------------
# 1C. DEFINE HOW SUBJECTS ARE MATCHED TO COVARIATE ROWS
# ----------------------------------------------------------------------------
# Enter the name of the subject-ID column in the covariate CSV, such as
# "subject_id", when IDs should be used to verify or determine subject matching.
#
# Use NULL when the rows of the covariate CSV are already in exactly the same
# subject order as the subject time-series data.
SUBJECT_ID_COLUMN <- NULL


# ----------------------------------------------------------------------------
# 1D. DEFINE THE MODEL
# ----------------------------------------------------------------------------
# Dwell-time distribution:
#   "gamma"            = discretized gamma dwell-time model
#   "shifted_poisson"  = shifted-Poisson dwell-time model
DWELL_MODEL <- "gamma"

# Covariates included in the dwell-time model.
# Every variable named here must appear as a column in the covariate CSV.
# Do not include the outcome/time-series variables in this formula.
DWELL_FORMULA <- ~ Sex + Age

# Number of latent states to estimate.
N_STATES <- 4

# TRUE standardizes each measurement variable separately within each subject
# before model fitting. This is commonly useful when subjects differ in scale.
STANDARDIZE_WITHIN_SUBJECT <- TRUE

# Largest dwell duration represented explicitly in the model.
# After fitting, inspect tail_diagnostic.csv and the reported boundary mass to
# determine whether this value may need to be increased.
MAX_DWELL <- 100

# Maximum number of EM iterations.
MAX_ITER <- 100

# Convergence tolerance based on the absolute change in the total observed
# log-likelihood. A value of 1e-4 matches the stopping rule used by
# mhsmm::hsmmfit(). Large datasets may need a larger MAX_ITER, but TOLERANCE
# should generally remain at 1e-4 when reproducing that stopping rule.
TOLERANCE <- 1e-4

# Random-number seed used for reproducible initialization.
SEED <- 1234


# ----------------------------------------------------------------------------
# 1E. CHOOSE THE OUTPUT LOCATION
# ----------------------------------------------------------------------------
# Results will be saved in this folder. If it does not exist, the script creates
# it inside the current working directory.
OUTPUT_DIR <- "analysis_output"

# TRUE writes the full smoothed posterior probability table to CSV. This can be
# a large file for long sequences, but it is useful for assessing uncertainty.
SAVE_POSTERIOR_PROBABILITIES <- TRUE


# ----------------------------------------------------------------------------
# 1F. CONFIGURE OPTIONAL FIGURES
# ----------------------------------------------------------------------------
# Set to FALSE to fit and save the model without creating figures.
RUN_FIGURES <- TRUE

# State-sequence decoder used in the standard figures.
#   "viterbi"   = most likely complete HSMM path; recommended for trajectories
#   "marginal"  = highest posterior-probability state at each time point
FIGURE_SEQUENCE_METHOD <- "viterbi"

# Subjects displayed in the state-sequence raster.
#   NULL          = use the first 12 subjects
#   c(1, 3, 8)    = use subjects 1, 3, and 8
FIGURE_SEQUENCE_SUBJECTS <- NULL

# Subjects receiving detailed posterior-probability figures.
#   NULL          = skip posterior-probability figures
#   1             = create a figure for subject 1
#   c(1, 2, 5)    = create figures for subjects 1, 2, and 5
FIGURE_POSTERIOR_SUBJECTS <- 1

# Optional labels for measurement variables/regions in parameter CSV files and
# correlation heat maps. Use NULL to use the matrix column names. If the matrices
# have no column names, generic labels such as region_1, region_2, ... are used.
FIGURE_REGION_LABELS <- NULL

# Covariate profiles used in the fitted sojourn-distribution figure.
#
# With FIGURE_SOJOURN_PROFILES <- NULL, the plotting function automatically
# creates a reference profile and selected one-at-a-time covariate contrasts.
#
# For complete control, provide a data frame containing every variable used in
# DWELL_FORMULA. Each row defines one covariate profile to plot.
FIGURE_SOJOURN_PROFILES <- NULL

# Optional display labels corresponding to the rows of
# FIGURE_SOJOURN_PROFILES. Leave NULL when profiles are generated automatically.
FIGURE_SOJOURN_LABELS <- NULL

# Maximum duration displayed in the sojourn-distribution figure.
# NULL uses MAX_DWELL.
FIGURE_SOJOURN_MAX_DURATION <- NULL

# Example for DWELL_FORMULA <- ~ Sex + Age + CC:
#
# FIGURE_SOJOURN_PROFILES <- data.frame(
#   Sex = c(0, 1, 0, 1),
#   Age = c(10, 10, 15, 15),
#   CC  = c(0, 0, 0, 0)
# )
#
# FIGURE_SOJOURN_LABELS <- c(
#   "Sex 0, age 10",
#   "Sex 1, age 10",
#   "Sex 0, age 15",
#   "Sex 1, age 15"
# )


# ----------------------------------------------------------------------------
# 1G. CONFIGURE THE OPTIONAL SUBJECT-LEVEL BOOTSTRAP
# ----------------------------------------------------------------------------
# Bootstrapping can take substantially longer than fitting the original model.
# It is recommended to first run the entire analysis with RUN_BOOTSTRAP <- FALSE.
RUN_BOOTSTRAP <- FALSE

# Number of bootstrap samples. Begin with 5 only as a software test. Use a much
# larger value for final statistical inference, as appropriate for the analysis.
BOOTSTRAP_B <- 5

# Separate random-number seed for reproducible bootstrap sampling.
BOOTSTRAP_SEED <- 2026


# =============================================================================
# 2. READ AND VALIDATE THE DATA
# =============================================================================

# Create the output folder now so all later results have a valid destination.
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Read the subject-level covariate table. When SUBJECT_ID_COLUMN is not NULL,
# the specified ID column is retained for subject matching and validation.
covariates <- read_covariates_csv(
  COVARIATE_CSV_PATH,
  subject_id_col = SUBJECT_ID_COLUMN
)

# The lengths vector is needed only for stacked CSV input. For all other input
# modes, each subject's number of observations is obtained directly from the
# separate subject matrix/file.
lengths <- NULL

if (INPUT_MODE == "excel_zip") {
  # Read one Excel file per subject from a ZIP archive.
  # col_names = FALSE assumes every row and column contains numeric data and
  # that the subject files do not have a header row.
  subject_data <- read_subject_excel_zip(
    EXCEL_ZIP_PATH,
    col_names = FALSE
  )

} else if (INPUT_MODE == "excel_folder") {
  # Read one Excel file per subject from a folder.
  # col_names = FALSE assumes the files do not have a header row.
  subject_data <- read_subject_excel_folder(
    EXCEL_FOLDER_PATH,
    col_names = FALSE
  )

} else if (INPUT_MODE == "stacked_csv") {
  # Read all observations from one CSV and convert them to a numeric matrix.
  # The stacked CSV should contain only the measurement columns used by the
  # model, arranged so that all rows for subject 1 come first, followed by all
  # rows for subject 2, and so on.
  subject_data <- as.matrix(
    utils::read.csv(STACKED_CSV_PATH, check.names = FALSE)
  )

  # The lengths CSV must contain a column named exactly "length" and one row
  # per subject. Each value gives that subject's number of rows in the stacked
  # time-series CSV.
  #
  # Example when three subjects each have 490 observations:
  #   length
  #   490
  #   490
  #   490
  lengths_table <- utils::read.csv(
    LENGTHS_CSV_PATH,
    check.names = FALSE
  )

  if (!"length" %in% names(lengths_table)) {
    stop(
      "The lengths CSV must contain a column named 'length'.",
      call. = FALSE
    )
  }

  lengths <- lengths_table$length

} else if (INPUT_MODE == "rds_list") {
  # Read a previously saved R list. Each list element should be one subject's
  # numeric time-by-variable matrix.
  subject_data <- readRDS(RDS_LIST_PATH)

} else {
  # Stop immediately when INPUT_MODE does not exactly match an allowed value.
  stop(
    paste0(
      "Unknown INPUT_MODE: '", INPUT_MODE, "'. Choose 'excel_zip', ",
      "'excel_folder', 'stacked_csv', or 'rds_list'."
    ),
    call. = FALSE
  )
}


# =============================================================================
# 3. FIT THE COVARIATE-DEPENDENT HSMM
# =============================================================================

# system.time() records elapsed, user, and system computation time for the fit.
fit_runtime <- system.time({
  fit <- fit_covariate_hsmm(
    data = subject_data,
    lengths = lengths,
    covariates = covariates,
    formula = DWELL_FORMULA,
    subject_id_col = SUBJECT_ID_COLUMN,
    n_states = N_STATES,
    dwell = DWELL_MODEL,
    standardize = STANDARDIZE_WITHIN_SUBJECT,
    max_dwell = MAX_DWELL,
    max_iter = MAX_ITER,
    tolerance = TOLERANCE,
    seed = SEED,
    verbose = TRUE
  )
})

# Display run time, a compact model printout, and the model summary in the
# console. Review these before interpreting or sharing results.
print(fit_runtime)
print(fit)
print(summary(fit))


# =============================================================================
# 4. SAVE AND INSPECT MODEL RESULTS
# =============================================================================

# Save the full fitted model object. This RDS file can be read later with
# readRDS() without refitting the model.
saveRDS(
  fit,
  file.path(OUTPUT_DIR, paste0(DWELL_MODEL, "_fit.rds"))
)

# Save the estimated dwell-model coefficients.
utils::write.csv(
  coef(fit),
  file.path(OUTPUT_DIR, "dwell_coefficients.csv"),
  row.names = FALSE
)

# Save each state's Gaussian emission mean vector and covariance matrix as
# separate CSV files, plus the complete embedded-state transition matrix. When
# STANDARDIZE is TRUE, the means and covariances are on the within-subject
# standardized measurement scale used to fit the model.
parameter_csv_files <- save_model_parameter_csvs(
  fit = fit,
  output_dir = OUTPUT_DIR,
  region_labels = FIGURE_REGION_LABELS
)

# Save posterior summaries of state occupancy and expected state visits.
utils::write.csv(
  expected_state_occupancy(fit),
  file.path(OUTPUT_DIR, "state_occupancy.csv"),
  row.names = FALSE
)

utils::write.csv(
  expected_state_visits(fit),
  file.path(OUTPUT_DIR, "expected_state_visits.csv"),
  row.names = FALSE
)

# Decode and save the most likely complete HSMM path for every subject. The
# decoder uses each subject's own fitted covariate-dependent dwell distribution.
viterbi_sequence_output <- state_sequence_table(
  fit,
  method = "viterbi"
)
utils::write.csv(
  viterbi_sequence_output,
  file.path(OUTPUT_DIR, "viterbi_state_sequences.csv"),
  row.names = FALSE
)

# Also save the pointwise maximum-posterior sequence for comparison. Unlike
# Viterbi, this independently chooses the most probable state at each time point.
marginal_sequence_output <- state_sequence_table(
  fit,
  method = "marginal"
)
utils::write.csv(
  marginal_sequence_output,
  file.path(OUTPUT_DIR, "marginal_map_state_sequences.csv"),
  row.names = FALSE
)

# Save the complete smoothed posterior state probabilities when requested.
if (SAVE_POSTERIOR_PROBABILITIES) {
  utils::write.csv(
    posterior_probability_table(fit),
    file.path(OUTPUT_DIR, "posterior_state_probabilities.csv"),
    row.names = FALSE
  )
}

# Save fitted expected dwell times for the observed subject covariates.
utils::write.csv(
  fitted_expected_dwell(fit),
  file.path(OUTPUT_DIR, "fitted_expected_dwell.csv"),
  row.names = FALSE
)

# Save diagnostics describing probability mass near MAX_DWELL. Large boundary
# mass can indicate that MAX_DWELL should be increased and the model refitted.
utils::write.csv(
  fit$tail_diagnostic,
  file.path(OUTPUT_DIR, "tail_diagnostic.csv"),
  row.names = FALSE
)

# Save the observed log-likelihood value from each EM iteration. This is useful
# for assessing convergence behavior and diagnosing stalled fits.
utils::write.csv(
  data.frame(
    iteration = seq_along(fit$loglik),
    loglik = fit$loglik
  ),
  file.path(OUTPUT_DIR, "loglik_history.csv"),
  row.names = FALSE
)

# Print two especially important diagnostics to the console.
cat("\nConverged:", fit$converged, "\n")
cat(
  "Maximum boundary mass:",
  max(fit$tail_diagnostic$boundary_mass),
  "\n"
)
cat(
  "Saved Viterbi state sequences for",
  fit$n_subjects,
  "subjects to",
  file.path(OUTPUT_DIR, "viterbi_state_sequences.csv"),
  "\n"
)
cat(
  "Saved state mean vectors, state covariance matrices, and transition",
  "probabilities to",
  OUTPUT_DIR,
  "\n"
)


# =============================================================================
# 5. CREATE AND SAVE FIGURES
# =============================================================================

if (RUN_FIGURES) {
  # Figures are placed in a dedicated subfolder of OUTPUT_DIR.
  figure_dir <- file.path(OUTPUT_DIR, "figures")

  # This helper creates the standard model-diagnostic and results figures using
  # the figure settings defined in Section 1F.
  saved_figures <- save_covariate_hsmm_figures(
    fit = fit,
    output_dir = figure_dir,
    prefix = DWELL_MODEL,
    sequence_subjects = FIGURE_SEQUENCE_SUBJECTS,
    posterior_subjects = FIGURE_POSTERIOR_SUBJECTS,
    dwell_profiles = FIGURE_SOJOURN_PROFILES,
    dwell_profile_labels = FIGURE_SOJOURN_LABELS,
    dwell_max_duration = FIGURE_SOJOURN_MAX_DURATION,
    region_labels = FIGURE_REGION_LABELS,
    save_individual_correlations = TRUE,
    sequence_method = FIGURE_SEQUENCE_METHOD
  )

  # Print the paths of the saved figure files.
  print(saved_figures)
}


# =============================================================================
# 6. OPTIONAL SUBJECT-LEVEL BOOTSTRAP
# =============================================================================

if (RUN_BOOTSTRAP) {
  # The checkpoint file allows an interrupted bootstrap to resume rather than
  # restarting from the beginning.
  checkpoint_path <- file.path(
    OUTPUT_DIR,
    paste0(
      DWELL_MODEL,
      "_bootstrap_B",
      BOOTSTRAP_B,
      "_checkpoint.rds"
    )
  )

  # Resample subjects, refit the model, and calculate bootstrap inference.
  boot <- bootstrap_covariate_hsmm(
    fit = fit,
    B = BOOTSTRAP_B,
    seed = BOOTSTRAP_SEED,
    checkpoint_file = checkpoint_path,
    resume = TRUE,
    verbose = TRUE
  )

  # Review the bootstrap summary and any failed replications in the console.
  print(boot)
  print(bootstrap_failures(boot))

  # Save the complete bootstrap object.
  saveRDS(
    boot,
    file.path(
      OUTPUT_DIR,
      paste0(DWELL_MODEL, "_bootstrap_B", BOOTSTRAP_B, ".rds")
    )
  )

  # Save the primary bootstrap inference table as a CSV.
  utils::write.csv(
    boot$inference,
    file.path(
      OUTPUT_DIR,
      paste0(
        DWELL_MODEL,
        "_bootstrap_inference_B",
        BOOTSTRAP_B,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  # Save information about bootstrap replications that did not complete
  # successfully. An empty table indicates that no failures were recorded.
  utils::write.csv(
    bootstrap_failures(boot),
    file.path(
      OUTPUT_DIR,
      paste0(
        DWELL_MODEL,
        "_bootstrap_failures_B",
        BOOTSTRAP_B,
        ".csv"
      )
    ),
    row.names = FALSE
  )
}
