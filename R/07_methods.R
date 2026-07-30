print.covariate_hsmm_fit <- function(x, ...) {
  cat("Covariate-dependent hidden semi-Markov model\n")
  cat("  Dwell model: ", x$dwell, "\n", sep = "")
  cat("  Subjects: ", x$n_subjects, "\n", sep = "")
  cat("  Regions: ", x$n_regions, "\n", sep = "")
  cat("  States: ", x$n_states, "\n", sep = "")
  cat("  Iterations: ", x$iterations, "\n", sep = "")
  cat("  Converged: ", x$converged, "\n", sep = "")
  cat("  Final log-likelihood: ", tail(x$loglik, 1), "\n", sep = "")
  if (length(x$loglik) > 1L) {
    cat(
      "  Final absolute log-likelihood change: ",
      abs(tail(diff(x$loglik), 1L)),
      "\n",
      sep = ""
    )
  }
  cat("  Absolute convergence tolerance: ", x$settings$tolerance, "\n", sep = "")
  invisible(x)
}

coef.covariate_hsmm_fit <- function(object, ...) {
  beta <- object$model$dwell_beta
  out <- do.call(rbind, lapply(seq_len(nrow(beta)), function(state) {
    data.frame(
      state = state,
      term = colnames(beta),
      estimate = as.numeric(beta[state, ]),
      exponentiated = exp(as.numeric(beta[state, ])),
      row.names = NULL,
      check.names = FALSE
    )
  }))
  out$interpretation <- if (object$dwell == "gamma") {
    "Multiplicative effect on expected dwell time"
  } else {
    "Multiplicative effect on shifted-Poisson lambda (expected dwell time minus 1)"
  }
  out
}

summary.covariate_hsmm_fit <- function(object, ...) {
  result <- list(
    call_summary = data.frame(
      dwell = object$dwell,
      subjects = object$n_subjects,
      regions = object$n_regions,
      states = object$n_states,
      iterations = object$iterations,
      converged = object$converged,
      loglik = tail(object$loglik, 1),
      final_absolute_loglik_change = if (length(object$loglik) > 1L) {
        abs(tail(diff(object$loglik), 1L))
      } else {
        NA_real_
      },
      absolute_tolerance = object$settings$tolerance
    ),
    coefficients = coef(object),
    gamma_shape = object$model$dwell_shape,
    transition = object$model$transition,
    initial = object$model$init,
    tail_diagnostic = object$tail_diagnostic
  )
  class(result) <- "summary_covariate_hsmm_fit"
  result
}

print.summary_covariate_hsmm_fit <- function(x, ...) {
  print(x$call_summary, row.names = FALSE)
  cat("\nDwell-time regression coefficients:\n")
  print(x$coefficients, row.names = FALSE)
  if (!is.null(x$gamma_shape)) {
    cat("\nGamma shape parameters:\n")
    print(x$gamma_shape)
  }
  cat("\nTransition matrix:\n")
  print(x$transition)
  invisible(x)
}

posterior_probabilities <- function(fit, subject = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) stop("The fitted object was saved without data.", call. = FALSE)
  split_posterior <- lapply(seq_len(fit$n_subjects), function(i) {
    fit$posterior[fit$data$row_starts[i]:fit$data$row_ends[i], , drop = FALSE]
  })
  names(split_posterior) <- fit$data$subject_names
  if (is.null(subject)) return(split_posterior)
  if (is.character(subject)) subject <- match(subject, names(split_posterior))
  if (length(subject) != 1L || is.na(subject) || subject < 1L || subject > fit$n_subjects) {
    stop("Invalid subject selection.", call. = FALSE)
  }
  split_posterior[[subject]]
}

decoded_states <- function(fit, subject = NULL) {
  posterior <- posterior_probabilities(fit, subject = subject)
  if (is.list(posterior)) {
    return(lapply(posterior, function(x) max.col(x, ties.method = "first")))
  }
  max.col(posterior, ties.method = "first")
}

viterbi_states <- function(fit, subject = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  covhsmm_check_packages()

  if (is.null(fit$data)) {
    stop(
      "The fitted object was saved without data, so Viterbi sequences cannot be reconstructed.",
      call. = FALSE
    )
  }

  subject_names <- fit$data$subject_names
  if (is.null(subject)) {
    subject_index <- seq_len(fit$n_subjects)
  } else {
    if (is.character(subject)) subject <- match(subject, subject_names)
    subject_index <- as.integer(subject)
    if (
      length(subject_index) < 1L ||
      anyNA(subject_index) ||
      any(subject_index < 1L) ||
      any(subject_index > fit$n_subjects)
    ) {
      stop("Invalid subject selection.", call. = FALSE)
    }
  }
  return_list <- length(subject_index) != 1L

  decode_one_subject <- function(i) {
    subject_matrix <- fit$data$stacked[
      fit$data$row_starts[i]:fit$data$row_ends[i],
      ,
      drop = FALSE
    ]

    dwell_object <- covhsmm_build_dwell(
      design = fit$data$X[i, , drop = TRUE],
      beta = fit$model$dwell_beta,
      dwell = fit$model$dwell,
      shape = fit$model$dwell_shape,
      max_dwell = fit$max_dwell,
      control = fit$control
    )

    # mhsmm's HSMM Viterbi implementation accepts a nonparametric dwell
    # probability matrix. Supplying the fitted matrix separately for each
    # subject preserves this model's covariate-dependent dwell distribution.
    subject_model <- fit$model
    subject_model$sojourn <- list(
      type = "nonparametric",
      d = dwell_object$d
    )
    subject_model$d <- NULL
    subject_model$D <- NULL
    class(subject_model) <- "hsmmspec"

    subject_data <- list(
      x = subject_matrix,
      N = nrow(subject_matrix)
    )
    class(subject_data) <- "hsmm.data"

    prediction <- stats::predict(
      subject_model,
      newdata = subject_data,
      method = "viterbi",
      M = fit$max_dwell
    )

    states <- as.integer(prediction$s)
    if (
      length(states) != nrow(subject_matrix) ||
      anyNA(states) ||
      any(states < 1L | states > fit$n_states)
    ) {
      stop(
        "mhsmm returned an invalid Viterbi sequence for subject ",
        subject_names[i],
        ".",
        call. = FALSE
      )
    }
    states
  }

  sequences <- lapply(subject_index, decode_one_subject)
  names(sequences) <- subject_names[subject_index]

  if (return_list) sequences else sequences[[1L]]
}

state_sequence_table <- function(fit, method = c("viterbi", "marginal")) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  method <- match.arg(method)

  sequences <- if (method == "viterbi") {
    viterbi_states(fit)
  } else {
    decoded_states(fit)
  }

  state_column <- if (method == "viterbi") {
    "viterbi_state"
  } else {
    "marginal_map_state"
  }

  rows <- lapply(seq_along(sequences), function(i) {
    out <- data.frame(
      subject = names(sequences)[i],
      time_point = seq_along(sequences[[i]]),
      state = as.integer(sequences[[i]]),
      row.names = NULL,
      check.names = FALSE
    )
    names(out)[3L] <- state_column
    out
  })

  do.call(rbind, rows)
}

posterior_probability_table <- function(fit) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  posterior <- posterior_probabilities(fit)

  rows <- lapply(seq_along(posterior), function(i) {
    probabilities <- as.data.frame(
      posterior[[i]],
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    names(probabilities) <- paste0(
      "posterior_state_",
      seq_len(ncol(probabilities))
    )

    data.frame(
      subject = names(posterior)[i],
      time_point = seq_len(nrow(probabilities)),
      probabilities,
      row.names = NULL,
      check.names = FALSE
    )
  })

  do.call(rbind, rows)
}


covhsmm_region_labels <- function(fit, region_labels = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))

  if (is.null(region_labels) && !is.null(fit$data)) {
    stored_labels <- colnames(fit$data$stacked)
    if (
      !is.null(stored_labels) &&
      length(stored_labels) == fit$n_regions &&
      all(nzchar(stored_labels))
    ) {
      region_labels <- stored_labels
    }
  }

  if (is.null(region_labels)) {
    region_labels <- paste0("region_", seq_len(fit$n_regions))
  }

  region_labels <- as.character(region_labels)
  if (
    length(region_labels) != fit$n_regions ||
    anyNA(region_labels) ||
    any(!nzchar(region_labels))
  ) {
    stop(
      "region_labels must contain one non-empty label per measurement variable.",
      call. = FALSE
    )
  }

  if (anyDuplicated(region_labels)) {
    stop("region_labels must be unique.", call. = FALSE)
  }

  region_labels
}

state_mean_vector_table <- function(fit, state, region_labels = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  state <- as.integer(state)
  if (
    length(state) != 1L ||
    is.na(state) ||
    state < 1L ||
    state > fit$n_states
  ) {
    stop("Invalid state selection.", call. = FALSE)
  }

  labels <- covhsmm_region_labels(fit, region_labels)
  mean_vector <- as.numeric(fit$model$parms.emission$mu[[state]])
  if (length(mean_vector) != fit$n_regions || any(!is.finite(mean_vector))) {
    stop("The fitted state mean vector is invalid.", call. = FALSE)
  }

  data.frame(
    state = state,
    variable = labels,
    mean = mean_vector,
    row.names = NULL,
    check.names = FALSE
  )
}

state_covariance_matrix_table <- function(fit, state, region_labels = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  state <- as.integer(state)
  if (
    length(state) != 1L ||
    is.na(state) ||
    state < 1L ||
    state > fit$n_states
  ) {
    stop("Invalid state selection.", call. = FALSE)
  }

  labels <- covhsmm_region_labels(fit, region_labels)
  covariance <- as.matrix(fit$model$parms.emission$sigma[[state]])
  if (
    !identical(dim(covariance), c(fit$n_regions, fit$n_regions)) ||
    any(!is.finite(covariance))
  ) {
    stop("The fitted state covariance matrix is invalid.", call. = FALSE)
  }

  values <- as.data.frame(covariance, stringsAsFactors = FALSE)
  names(values) <- labels

  data.frame(
    variable = labels,
    values,
    row.names = NULL,
    check.names = FALSE
  )
}

transition_probability_table <- function(fit) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  transition <- as.matrix(fit$model$transition)
  if (
    !identical(dim(transition), c(fit$n_states, fit$n_states)) ||
    any(!is.finite(transition))
  ) {
    stop("The fitted transition matrix is invalid.", call. = FALSE)
  }

  values <- as.data.frame(transition, stringsAsFactors = FALSE)
  names(values) <- paste0("to_state_", seq_len(fit$n_states))

  data.frame(
    from_state = paste0("state_", seq_len(fit$n_states)),
    values,
    row.names = NULL,
    check.names = FALSE
  )
}

save_model_parameter_csvs <- function(fit,
                                      output_dir,
                                      region_labels = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (
    length(output_dir) != 1L ||
    is.na(output_dir) ||
    !nzchar(output_dir)
  ) {
    stop("output_dir must be a non-empty path.", call. = FALSE)
  }

  labels <- covhsmm_region_labels(fit, region_labels)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  mean_files <- character(fit$n_states)
  covariance_files <- character(fit$n_states)

  for (state in seq_len(fit$n_states)) {
    mean_files[state] <- file.path(
      output_dir,
      paste0("state_", state, "_mean_vector.csv")
    )
    covariance_files[state] <- file.path(
      output_dir,
      paste0("state_", state, "_covariance_matrix.csv")
    )

    utils::write.csv(
      state_mean_vector_table(fit, state, region_labels = labels),
      mean_files[state],
      row.names = FALSE
    )
    utils::write.csv(
      state_covariance_matrix_table(fit, state, region_labels = labels),
      covariance_files[state],
      row.names = FALSE
    )
  }

  transition_file <- file.path(output_dir, "transition_probabilities.csv")
  utils::write.csv(
    transition_probability_table(fit),
    transition_file,
    row.names = FALSE
  )

  names(mean_files) <- paste0("state_", seq_len(fit$n_states))
  names(covariance_files) <- paste0("state_", seq_len(fit$n_states))

  invisible(list(
    mean_vectors = mean_files,
    covariance_matrices = covariance_files,
    transition_probabilities = transition_file
  ))
}

covhsmm_parameter_count <- function(fit) {
  k <- fit$n_states
  p <- fit$n_regions
  q <- ncol(fit$model$dwell_beta)
  initial <- k - 1L
  transition <- k * (k - 2L)
  emissions <- k * p + k * p * (p + 1L) / 2
  dwell <- if (fit$dwell == "gamma") k * (q + 1L) else k * q
  initial + transition + emissions + dwell
}

model_information_criteria <- function(fit) {
  parameters <- covhsmm_parameter_count(fit)
  ll <- tail(fit$loglik, 1)
  data.frame(
    dwell = fit$dwell,
    loglik = ll,
    parameters = parameters,
    AIC = -2 * ll + 2 * parameters,
    BIC_subjects = -2 * ll + log(fit$n_subjects) * parameters,
    BIC_timepoints = -2 * ll + log(nrow(fit$posterior)) * parameters
  )
}

compare_covariate_hsmm_models <- function(...) {
  fits <- list(...)
  if (length(fits) < 2L || !all(vapply(fits, inherits, logical(1), "covariate_hsmm_fit"))) {
    stop("Supply two or more fitted covariate_hsmm_fit objects.", call. = FALSE)
  }
  do.call(rbind, lapply(fits, model_information_criteria))
}

fitted_expected_dwell <- function(fit, long = TRUE) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) stop("The fitted object was saved without data.", call. = FALSE)
  linear_predictor <- fit$data$X %*% t(fit$model$dwell_beta)
  expected <- covhsmm_safe_exp(linear_predictor)
  if (fit$dwell == "shifted_poisson") expected <- expected + 1
  colnames(expected) <- paste0("state", seq_len(fit$n_states))
  rownames(expected) <- fit$data$subject_names
  if (!isTRUE(long)) return(expected)
  data.frame(
    subject = rep(fit$data$subject_names, each = fit$n_states),
    state = rep(seq_len(fit$n_states), times = fit$n_subjects),
    expected_dwell = as.vector(t(expected)),
    row.names = NULL
  )
}

expected_state_occupancy <- function(fit) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  occupancy <- colSums(fit$posterior)
  data.frame(
    state = seq_len(fit$n_states),
    expected_timepoints = occupancy,
    expected_proportion = occupancy / sum(occupancy)
  )
}

expected_state_visits <- function(fit) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  visits <- Reduce(`+`, lapply(fit$estep$groups, function(x) colSums(x$eta)))
  data.frame(state = seq_len(fit$n_states), expected_visits = visits)
}
