
covhsmm_solve_assignment <- function(cost) {
  cost <- as.matrix(cost)
  storage.mode(cost) <- "double"

  if (length(dim(cost)) != 2L ||
      nrow(cost) < 1L ||
      nrow(cost) != ncol(cost) ||
      any(!is.finite(cost))) {
    stop(
      "Alignment cost must be a non-empty square matrix of finite values.",
      call. = FALSE
    )
  }

  # Pure-R Hungarian algorithm for the square linear assignment problem.
  # The returned vector maps each reference-state row to one candidate-state
  # column while minimizing the total matching cost.
  n <- nrow(cost)
  u <- numeric(n + 1L)
  v <- numeric(n + 1L)
  p <- integer(n + 1L)
  way <- integer(n + 1L)

  for (i in seq_len(n)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, n + 1L)
    used <- rep(FALSE, n + 1L)

    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 0L

      for (j in 2L:(n + 1L)) {
        if (!used[j]) {
          current <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]

          if (current < minv[j]) {
            minv[j] <- current
            way[j] <- j0
          }

          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }

      if (!is.finite(delta) || j1 == 0L) {
        stop("The state-assignment problem could not be solved.", call. = FALSE)
      }

      for (j in seq_len(n + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }

      j0 <- j1
      if (p[j0] == 0L) break
    }

    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }

  assignment <- integer(n)
  for (j in 2L:(n + 1L)) {
    if (p[j] > 0L) assignment[p[j]] <- j - 1L
  }

  if (any(assignment == 0L) || anyDuplicated(assignment)) {
    stop("The state-assignment solver returned an invalid permutation.", call. = FALSE)
  }

  assignment
}

covhsmm_alignment_cost <- function(reference, candidate, mean_weight = 0.25) {
  k <- reference$n_states
  cost <- matrix(NA_real_, nrow = k, ncol = k)
  for (i in seq_len(k)) {
    ref_cov <- reference$model$parms.emission$sigma[[i]]
    ref_mean <- reference$model$parms.emission$mu[[i]]
    covariance_scale <- sqrt(sum(ref_cov^2)) + 1e-12
    mean_scale <- sqrt(sum(ref_mean^2)) + 1
    for (j in seq_len(k)) {
      candidate_cov <- candidate$model$parms.emission$sigma[[j]]
      candidate_mean <- candidate$model$parms.emission$mu[[j]]
      covariance_distance <- sqrt(sum((ref_cov - candidate_cov)^2)) / covariance_scale
      mean_distance <- sqrt(sum((ref_mean - candidate_mean)^2)) / mean_scale
      cost[i, j] <- covariance_distance + mean_weight * mean_distance
    }
  }
  cost
}

align_covariate_hsmm_states <- function(reference, candidate, reorder_posterior = TRUE) {
  covhsmm_check_packages(require_alignment = TRUE)
  if (reference$n_states != candidate$n_states) stop("State counts differ.", call. = FALSE)
  cost <- covhsmm_alignment_cost(reference, candidate)
  permutation <- covhsmm_solve_assignment(cost)

  candidate$model$init <- candidate$model$init[permutation]
  candidate$model$transition <- candidate$model$transition[permutation, permutation, drop = FALSE]
  candidate$model$parms.emission$mu <- candidate$model$parms.emission$mu[permutation]
  candidate$model$parms.emission$sigma <- candidate$model$parms.emission$sigma[permutation]
  candidate$model$dwell_beta <- candidate$model$dwell_beta[permutation, , drop = FALSE]
  if (!is.null(candidate$model$dwell_shape)) {
    candidate$model$dwell_shape <- candidate$model$dwell_shape[permutation]
  }
  candidate$model <- covhsmm_refresh_sojourn_summary(candidate$model)
  if (isTRUE(reorder_posterior)) {
    candidate$posterior <- candidate$posterior[, permutation, drop = FALSE]
    candidate$decoded <- max.col(candidate$posterior, ties.method = "first")
  }
  candidate$state_alignment <- list(permutation = permutation, cost = cost)
  candidate
}

covhsmm_bootstrap_prepared_data <- function(fit, sampled_index) {
  original <- fit$data
  subjects <- lapply(sampled_index, function(i) {
    original$stacked[original$row_starts[i]:original$row_ends[i], , drop = FALSE]
  })
  names(subjects) <- sprintf("bootstrap_%04d", seq_along(subjects))
  covariates <- original$covariates[sampled_index, , drop = FALSE]
  rownames(covariates) <- names(subjects)

  # Reuse sampled rows of the original model matrix. This preserves factor
  # coding and any formula transformations exactly across bootstrap samples.
  X <- original$X[sampled_index, , drop = FALSE]
  if (qr(X)$rank < ncol(X)) {
    stop("The resampled bootstrap design matrix is rank deficient.", call. = FALSE)
  }
  model_frame <- original$model_frame[sampled_index, , drop = FALSE]
  covhsmm_assemble_prepared(
    subjects = subjects,
    covariates = covariates,
    formula = original$formula,
    model_frame = model_frame,
    X = X,
    standardized = original$standardized
  )
}

covhsmm_run_bootstrap_replicate <- function(fit,
                                            replicate,
                                            seed,
                                            max_iter,
                                            tolerance,
                                            warm_start,
                                            verbose) {
  set.seed(seed + replicate)
  sampled_index <- sample.int(fit$n_subjects, size = fit$n_subjects, replace = TRUE)
  prepared <- covhsmm_bootstrap_prepared_data(fit, sampled_index)
  initial <- if (isTRUE(warm_start)) covhsmm_initial_parameters_from_fit(fit) else NULL

  candidate <- fit_covariate_hsmm(
    data = prepared,
    n_states = fit$n_states,
    dwell = fit$dwell,
    max_dwell = fit$max_dwell,
    max_iter = max_iter,
    tolerance = tolerance,
    seed = seed + replicate,
    control = fit$control,
    initial_parameters = initial,
    keep_data = FALSE,
    verbose = verbose
  )
  candidate <- align_covariate_hsmm_states(fit, candidate, reorder_posterior = FALSE)
  list(
    replicate = replicate,
    converged = candidate$converged,
    beta = candidate$model$dwell_beta,
    shape = candidate$model$dwell_shape,
    loglik = tail(candidate$loglik, 1),
    permutation = candidate$state_alignment$permutation
  )
}

bootstrap_covariate_hsmm <- function(fit,
                                     B = 50L,
                                     seed = 2026L,
                                     max_iter = fit$settings$max_iter,
                                     tolerance = fit$settings$tolerance,
                                     warm_start = TRUE,
                                     require_convergence = TRUE,
                                     checkpoint_file = NULL,
                                     resume = TRUE,
                                     verbose = TRUE) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) {
    stop("Bootstrap inference requires a fitted object that retains its data.", call. = FALSE)
  }
  covhsmm_check_packages(require_alignment = TRUE)
  B <- as.integer(B)
  if (B < 2L) stop("B must be at least 2.", call. = FALSE)

  results <- vector("list", B)
  if (!is.null(checkpoint_file) && isTRUE(resume) && file.exists(checkpoint_file)) {
    saved <- readRDS(checkpoint_file)
    if (length(saved) == B) results <- saved
  }

  for (b in seq_len(B)) {
    if (!is.null(results[[b]])) next
    covhsmm_message("Bootstrap replicate ", b, " of ", B, verbose = verbose)
    results[[b]] <- tryCatch(
      covhsmm_run_bootstrap_replicate(
        fit = fit,
        replicate = b,
        seed = seed,
        max_iter = max_iter,
        tolerance = tolerance,
        warm_start = warm_start,
        verbose = FALSE
      ),
      error = function(e) list(replicate = b, error = conditionMessage(e), converged = FALSE)
    )
    if (!is.null(checkpoint_file)) saveRDS(results, checkpoint_file)
  }

  fitted <- vapply(results, function(x) !is.null(x$beta) && all(is.finite(x$beta)), logical(1))
  converged <- vapply(results, function(x) isTRUE(x$converged), logical(1))
  usable <- fitted & (!isTRUE(require_convergence) | converged)
  if (sum(usable) < 2L) {
    stop(
      "Fewer than two usable bootstrap replicates were available. ",
      "Inspect failures or increase max_iter.",
      call. = FALSE
    )
  }
  beta_array <- simplify2array(lapply(results[usable], `[[`, "beta"))
  if (length(dim(beta_array)) == 2L) dim(beta_array) <- c(dim(fit$model$dwell_beta), sum(usable))
  beta_se <- apply(beta_array, c(1, 2), stats::sd)
  original_beta <- fit$model$dwell_beta
  z <- original_beta / beta_se
  p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  normal_lower <- original_beta - stats::qnorm(0.975) * beta_se
  normal_upper <- original_beta + stats::qnorm(0.975) * beta_se
  percentile_lower <- apply(beta_array, c(1, 2), stats::quantile, probs = 0.025, na.rm = TRUE)
  percentile_upper <- apply(beta_array, c(1, 2), stats::quantile, probs = 0.975, na.rm = TRUE)

  table <- do.call(rbind, lapply(seq_len(fit$n_states), function(state) {
    data.frame(
      state = state,
      term = colnames(original_beta),
      estimate = original_beta[state, ],
      bootstrap_se = beta_se[state, ],
      z = z[state, ],
      p_value = p[state, ],
      normal_lower = normal_lower[state, ],
      normal_upper = normal_upper[state, ],
      percentile_lower = percentile_lower[state, ],
      percentile_upper = percentile_upper[state, ],
      row.names = NULL
    )
  }))

  out <- list(
    original_fit = fit,
    B_requested = B,
    B_fitted = sum(fitted),
    B_converged = sum(converged & fitted),
    B_usable = sum(usable),
    results = results,
    fitted = fitted,
    converged = converged,
    usable = usable,
    beta_array = beta_array,
    beta_se = beta_se,
    inference = table,
    seed = seed,
    warm_start = warm_start,
    require_convergence = require_convergence
  )
  class(out) <- "covariate_hsmm_bootstrap"
  out
}

print.covariate_hsmm_bootstrap <- function(x, ...) {
  cat("Subject-level nonparametric bootstrap for covariate HSMM\n")
  cat("  Requested replicates: ", x$B_requested, "\n", sep = "")
  cat("  Replicates with finite estimates: ", x$B_fitted, "\n", sep = "")
  cat("  Converged replicates: ", x$B_converged, "\n", sep = "")
  cat("  Replicates used for inference: ", x$B_usable, "\n\n", sep = "")
  print(x$inference, row.names = FALSE)
  invisible(x)
}

bootstrap_failures <- function(bootstrap_result) {
  stopifnot(inherits(bootstrap_result, "covariate_hsmm_bootstrap"))
  rows <- lapply(bootstrap_result$results, function(x) {
    if (!is.null(x$error)) {
      data.frame(replicate = x$replicate, status = "error", message = x$error)
    } else if (!isTRUE(x$converged)) {
      data.frame(replicate = x$replicate, status = "not_converged", message = NA_character_)
    } else {
      NULL
    }
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) {
    return(data.frame(replicate = integer(0), status = character(0), message = character(0)))
  }
  do.call(rbind, rows)
}
