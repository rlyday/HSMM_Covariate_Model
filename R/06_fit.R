covhsmm_initial_parameters_from_fit <- function(fit) {
  list(
    init = fit$model$init,
    transition = fit$model$transition,
    parms.emission = fit$model$parms.emission,
    dwell_beta = fit$model$dwell_beta,
    dwell_shape = fit$model$dwell_shape
  )
}

covhsmm_apply_initial_parameters <- function(model, parameters, prepared) {
  if (is.null(parameters)) return(model)
  if (!identical(dim(parameters$dwell_beta), dim(model$dwell_beta))) {
    stop("Initial dwell coefficients do not match the requested model dimensions.", call. = FALSE)
  }
  if (!identical(colnames(parameters$dwell_beta), colnames(model$dwell_beta))) {
    stop("Initial coefficient names do not match the current design matrix.", call. = FALSE)
  }
  model$init <- parameters$init
  model$transition <- parameters$transition
  model$parms.emission <- parameters$parms.emission
  model$dwell_beta <- parameters$dwell_beta
  model$dwell_shape <- parameters$dwell_shape
  model
}

fit_covariate_hsmm <- function(data,
                               covariates = NULL,
                               formula = NULL,
                               n_states,
                               dwell = c("gamma", "shifted_poisson"),
                               lengths = NULL,
                               subject_id_col = NULL,
                               standardize = TRUE,
                               max_dwell = NULL,
                               max_iter = 100L,
                               tolerance = 1e-4,
                               seed = 1L,
                               control = list(),
                               initial_parameters = NULL,
                               keep_data = TRUE,
                               verbose = TRUE) {
  covhsmm_check_packages()
  dwell <- match.arg(dwell)
  control <- covhsmm_merge_control(control)
  max_iter <- as.integer(max_iter)
  if (max_iter < 2L) stop("max_iter must be at least 2.", call. = FALSE)
  if (!is.finite(tolerance) || tolerance <= 0) stop("tolerance must be positive.", call. = FALSE)

  if (inherits(data, "covariate_hsmm_data")) {
    prepared <- data
    if (!is.null(formula) && !identical(stats::as.formula(formula), prepared$formula)) {
      stop("formula cannot be changed after data have been prepared.", call. = FALSE)
    }
  } else {
    if (is.null(covariates) || is.null(formula)) {
      stop("covariates and formula are required for unprepared data.", call. = FALSE)
    }
    prepared <- prepare_covariate_hsmm_data(
      data = data,
      covariates = covariates,
      formula = formula,
      lengths = lengths,
      subject_id_col = subject_id_col,
      standardize = standardize
    )
  }

  if (is.null(max_dwell)) max_dwell <- max(prepared$lengths)
  max_dwell <- as.integer(max_dwell)
  if (max_dwell < 2L || max_dwell > max(prepared$lengths)) {
    stop("max_dwell must be between 2 and the longest subject sequence.", call. = FALSE)
  }

  model <- initialize_covariate_hsmm(
    prepared = prepared,
    n_states = as.integer(n_states),
    dwell = dwell,
    max_dwell = max_dwell,
    seed = as.integer(seed),
    control = control
  )
  model <- covhsmm_apply_initial_parameters(model, initial_parameters, prepared)
  model <- covhsmm_refresh_sojourn_summary(model)

  loglik <- numeric(0)
  converged <- FALSE
  last_estep <- NULL
  optimizer_history <- vector("list", max_iter)

  for (iteration in seq_len(max_iter)) {
    covhsmm_message("EM iteration ", iteration, verbose = verbose)
    estep <- covhsmm_run_estep(prepared, model, control)
    loglik[iteration] <- estep$loglik
    covhsmm_message("  observed log-likelihood: ", format(estep$loglik, digits = 12), verbose = verbose)

    if (iteration > 1L) {
      absolute_change <- covhsmm_absolute_change(
        loglik[iteration],
        loglik[iteration - 1L]
      )
      decrease <- loglik[iteration] - loglik[iteration - 1L]
      if (decrease < -control$likelihood_decrease_tolerance) {
        warning(
          "The observed log-likelihood decreased by ", format(decrease, digits = 8),
          " at iteration ", iteration, ". Inspect the fit carefully.",
          call. = FALSE
        )
      }
      covhsmm_message(
        "  absolute log-likelihood change: ",
        format(absolute_change, digits = 12),
        verbose = verbose
      )

      # Match mhsmm::hsmmfit(): begin checking after iteration 2 and
      # stop when the absolute change in total observed log-likelihood
      # is smaller than the requested tolerance.
      if (
        iteration > 2L &&
        absolute_change < tolerance &&
        decrease >= -control$likelihood_decrease_tolerance
      ) {
        converged <- TRUE
        last_estep <- estep
        break
      }
    }

    if (iteration == max_iter) {
      last_estep <- estep
      break
    }

    old_model <- model
    model$init <- estep$updated_init
    model$transition <- estep$updated_transition
    model$parms.emission <- covhsmm_update_emissions(prepared, estep$gamma, model, control)
    dwell_update <- covhsmm_update_dwell(prepared, estep, model, control)
    model$dwell_beta <- dwell_update$beta
    model$dwell_shape <- dwell_update$shape
    model <- covhsmm_refresh_sojourn_summary(model)
    optimizer_history[[iteration]] <- dwell_update$optimizer

    if (any(!is.finite(model$dwell_beta))) {
      model <- old_model
      stop("The dwell-time M-step produced non-finite coefficients.", call. = FALSE)
    }
  }

  tail_diagnostic <- last_estep$tail_diagnostic
  if (any(tail_diagnostic$flag)) {
    warning(
      "Some fitted dwell distributions retain appreciable mass near max_dwell. ",
      "Consider increasing max_dwell and refitting.",
      call. = FALSE
    )
  }

  decoded <- max.col(last_estep$gamma, ties.method = "first")
  out <- list(
    model = model,
    formula = prepared$formula,
    design_names = prepared$design_names,
    dwell = dwell,
    n_states = model$J,
    n_regions = prepared$n_regions,
    n_subjects = prepared$n_subjects,
    max_dwell = max_dwell,
    loglik = loglik,
    converged = converged,
    iterations = length(loglik),
    posterior = last_estep$gamma,
    decoded = decoded,
    estep = last_estep,
    tail_diagnostic = tail_diagnostic,
    control = control,
    optimizer_history = optimizer_history[seq_len(max(1L, length(loglik) - 1L))],
    settings = list(
      standardize = prepared$standardized,
      max_iter = max_iter,
      tolerance = tolerance,
      convergence_metric = "absolute total observed log-likelihood change",
      convergence_check_starts = 3L,
      seed = seed,
      initialization = "equal temporal segments; equal off-diagonal transitions"
    ),
    data = if (isTRUE(keep_data)) prepared else NULL
  )
  class(out) <- "covariate_hsmm_fit"
  out
}
