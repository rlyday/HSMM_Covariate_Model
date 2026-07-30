covhsmm_update_emissions <- function(prepared, gamma, model, control) {
  if (any(colSums(gamma) <= 0)) {
    stop("At least one state has zero expected occupancy.", call. = FALSE)
  }
  updated <- mhsmm::mstep.mvnorm(prepared$stacked, gamma)
  updated$sigma <- lapply(
    updated$sigma,
    covhsmm_stabilize_covariance,
    jitter = control$covariance_jitter
  )
  updated
}

covhsmm_group_dwell_statistics <- function(estep, max_dwell, n_states) {
  duration <- seq_len(max_dwell)
  shifted <- duration - 1L
  lapply(estep$groups, function(group) {
    eta <- group$eta
    list(
      W = colSums(eta),
      U = colSums(eta * duration),
      L = colSums(eta * log(duration)),
      S = colSums(eta * shifted)
    )
  })
}

covhsmm_update_shifted_poisson <- function(prepared, estep, model, control) {
  stats_by_group <- covhsmm_group_dwell_statistics(
    estep,
    max_dwell = model$max_dwell,
    n_states = model$J
  )
  Xg <- do.call(rbind, lapply(prepared$groups, function(group) group$design))
  beta <- model$dwell_beta
  optimizer <- vector("list", model$J)

  for (state in seq_len(model$J)) {
    W <- vapply(stats_by_group, function(x) x$W[state], numeric(1))
    S <- vapply(stats_by_group, function(x) x$S[state], numeric(1))
    use <- W > 1e-12
    if (sum(use) < ncol(Xg)) {
      warning("Insufficient expected visits to update shifted-Poisson state ", state, ".", call. = FALSE)
      next
    }
    X <- Xg[use, , drop = FALSE]
    W <- W[use]
    S <- S[use]
    if (qr(X)$rank < ncol(X)) {
      warning("The effective shifted-Poisson design is rank deficient for state ", state, ".", call. = FALSE)
      next
    }

    objective <- function(b) {
      lp <- as.vector(X %*% b)
      lambda <- covhsmm_safe_exp(lp)
      sum(W * lambda - S * lp)
    }
    gradient <- function(b) {
      lp <- as.vector(X %*% b)
      lambda <- covhsmm_safe_exp(lp)
      as.vector(crossprod(X, W * lambda - S))
    }

    fit <- stats::optim(
      par = beta[state, ],
      fn = objective,
      gr = gradient,
      method = "L-BFGS-B",
      lower = rep(-control$beta_bound, ncol(X)),
      upper = rep(control$beta_bound, ncol(X)),
      control = list(
        maxit = control$optimizer_maxit,
        factr = control$optimizer_reltol / .Machine$double.eps
      )
    )
    if (fit$convergence != 0L || any(!is.finite(fit$par))) {
      warning("Shifted-Poisson optimizer did not converge for state ", state, ".", call. = FALSE)
    } else {
      beta[state, ] <- fit$par
    }
    optimizer[[state]] <- fit
  }

  list(beta = beta, shape = NULL, optimizer = optimizer)
}

covhsmm_update_gamma <- function(prepared, estep, model, control) {
  stats_by_group <- covhsmm_group_dwell_statistics(
    estep,
    max_dwell = model$max_dwell,
    n_states = model$J
  )
  Xg <- do.call(rbind, lapply(prepared$groups, function(group) group$design))
  beta <- model$dwell_beta
  shape <- model$dwell_shape
  optimizer <- vector("list", model$J)

  for (state in seq_len(model$J)) {
    W <- vapply(stats_by_group, function(x) x$W[state], numeric(1))
    U <- vapply(stats_by_group, function(x) x$U[state], numeric(1))
    L <- vapply(stats_by_group, function(x) x$L[state], numeric(1))
    use <- W > 1e-12 & is.finite(W) & is.finite(U) & is.finite(L)
    if (sum(use) < ncol(Xg)) {
      warning("Insufficient expected visits to update Gamma state ", state, ".", call. = FALSE)
      next
    }
    X <- Xg[use, , drop = FALSE]
    W <- W[use]
    U <- U[use]
    L <- L[use]
    if (qr(X)$rank < ncol(X)) {
      warning("The effective Gamma design is rank deficient for state ", state, ".", call. = FALSE)
      next
    }

    # Under the mean/shape parameterization used here,
    #   mu_g = exp(x_g^T beta), scale_g = mu_g / alpha,
    # the beta maximizer does not depend on alpha.  It is exactly the
    # weighted Gamma-GLM mean update using the posterior expected mean
    # duration U_g / W_g and expected visit count W_g as the weight.
    response <- U / W
    beta_fit <- tryCatch(
      suppressWarnings(
        stats::glm.fit(
          x = X,
          y = response,
          weights = W,
          start = beta[state, ],
          family = stats::Gamma(link = "log"),
          control = stats::glm.control(
            epsilon = control$optimizer_reltol,
            maxit = control$optimizer_maxit,
            trace = FALSE
          )
        )
      ),
      error = function(e) e
    )

    beta_ok <- !inherits(beta_fit, "error") &&
      isTRUE(beta_fit$converged) &&
      length(beta_fit$coefficients) == ncol(X) &&
      all(is.finite(beta_fit$coefficients))

    if (!beta_ok) {
      detail <- if (inherits(beta_fit, "error")) conditionMessage(beta_fit) else "GLM did not converge"
      warning(
        "Gamma mean optimizer failed for state ", state, ": ", detail,
        ". Retaining the previous dwell parameters for this state.",
        call. = FALSE
      )
      optimizer[[state]] <- list(beta = beta_fit, shape = NULL, convergence = 1L)
      next
    }

    b_new <- as.numeric(beta_fit$coefficients)
    lp <- as.vector(X %*% b_new)
    if (any(!is.finite(lp))) {
      warning(
        "Gamma mean update produced a non-finite linear predictor for state ", state,
        ". Retaining the previous dwell parameters for this state.",
        call. = FALSE
      )
      optimizer[[state]] <- list(beta = beta_fit, shape = NULL, convergence = 1L)
      next
    }
    mu <- covhsmm_safe_exp(lp, bound = 50)

    # With beta fixed at its exact maximizer, alpha is a one-dimensional
    # problem. Optimizing log(alpha) guarantees a positive shape and avoids
    # the non-finite trial points that can occur in a joint high-dimensional
    # L-BFGS-B update.
    shape_objective <- function(log_alpha) {
      alpha <- exp(log_alpha)
      q <- sum(
        (alpha - 1) * L -
          alpha * U / mu -
          alpha * W * lp +
          W * alpha * log(alpha) -
          W * lgamma(alpha)
      )
      value <- -q
      if (!is.finite(value)) .Machine$double.xmax / 1e100 else value
    }

    shape_fit <- tryCatch(
      stats::optimize(
        f = shape_objective,
        interval = c(control$log_shape_lower, control$log_shape_upper),
        tol = control$optimizer_reltol
      ),
      error = function(e) e
    )

    shape_ok <- !inherits(shape_fit, "error") &&
      is.finite(shape_fit$minimum) &&
      is.finite(shape_fit$objective)

    if (!shape_ok) {
      detail <- if (inherits(shape_fit, "error")) conditionMessage(shape_fit) else "shape optimization returned a non-finite result"
      warning(
        "Gamma shape optimizer failed for state ", state, ": ", detail,
        ". Retaining the previous dwell parameters for this state.",
        call. = FALSE
      )
      optimizer[[state]] <- list(beta = beta_fit, shape = shape_fit, convergence = 1L)
      next
    }

    beta[state, ] <- b_new
    shape[state] <- exp(shape_fit$minimum)
    optimizer[[state]] <- list(
      beta = beta_fit,
      shape = shape_fit,
      convergence = 0L
    )
  }

  list(beta = beta, shape = shape, optimizer = optimizer)
}

covhsmm_update_dwell <- function(prepared, estep, model, control) {
  if (model$dwell == "gamma") {
    covhsmm_update_gamma(prepared, estep, model, control)
  } else if (model$dwell == "shifted_poisson") {
    covhsmm_update_shifted_poisson(prepared, estep, model, control)
  } else {
    stop("Unsupported dwell model.", call. = FALSE)
  }
}
