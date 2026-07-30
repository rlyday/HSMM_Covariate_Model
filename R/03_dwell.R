covhsmm_build_dwell <- function(design,
                                beta,
                                dwell,
                                shape = NULL,
                                max_dwell,
                                control) {
  k <- nrow(beta)
  u <- seq_len(max_dwell)
  linear_predictor <- as.vector(beta %*% design)
  d <- matrix(0, nrow = max_dwell, ncol = k)

  if (dwell == "gamma") {
    if (is.null(shape) || length(shape) != k) stop("Gamma shapes are missing.", call. = FALSE)
    mean_dwell <- covhsmm_safe_exp(linear_predictor)
    for (state in seq_len(k)) {
      d[, state] <- stats::dgamma(
        u,
        shape = shape[state],
        scale = mean_dwell[state] / shape[state]
      )
    }
  } else if (dwell == "shifted_poisson") {
    lambda <- covhsmm_safe_exp(linear_predictor)
    for (state in seq_len(k)) {
      d[, state] <- stats::dpois(u - 1L, lambda = lambda[state])
    }
  } else {
    stop("Unsupported dwell model.", call. = FALSE)
  }

  d[!is.finite(d) | d < control$probability_floor] <- control$probability_floor
  survivor <- apply(d, 2L, function(x) rev(cumsum(rev(x))))
  list(d = d, D = survivor, linear_predictor = linear_predictor)
}

covhsmm_build_group_dwell <- function(prepared, model, control) {
  lapply(prepared$groups, function(group) {
    covhsmm_build_dwell(
      design = group$design,
      beta = model$dwell_beta,
      dwell = model$dwell,
      shape = model$dwell_shape,
      max_dwell = model$max_dwell,
      control = control
    )
  })
}

covhsmm_dwell_tail_diagnostic <- function(group_dwell, threshold = 0.01) {
  if (length(group_dwell) == 0L) return(NULL)
  values <- lapply(seq_along(group_dwell), function(g) {
    d <- group_dwell[[g]]$d
    m <- nrow(d)
    boundary <- seq.int(max(1L, m - 4L), m)
    total <- colSums(d)
    tail <- colSums(d[boundary, , drop = FALSE]) / pmax(total, .Machine$double.xmin)
    data.frame(group = g, state = seq_len(ncol(d)), boundary_mass = tail)
  })
  out <- do.call(rbind, values)
  out$flag <- out$boundary_mass > threshold
  out
}

covhsmm_refresh_sojourn_summary <- function(model) {
  reference <- rep(0, ncol(model$dwell_beta))
  names(reference) <- colnames(model$dwell_beta)
  if ("(Intercept)" %in% names(reference)) reference["(Intercept)"] <- 1
  lp <- as.vector(model$dwell_beta %*% reference)

  if (model$dwell == "gamma") {
    mean_dwell <- covhsmm_safe_exp(lp)
    model$sojourn <- list(
      type = "gamma",
      shape = model$dwell_shape,
      scale = mean_dwell / model$dwell_shape,
      reference_design = reference
    )
  } else {
    model$sojourn <- list(
      type = "poisson",
      lambda = covhsmm_safe_exp(lp),
      shift = rep(1L, model$J),
      reference_design = reference
    )
  }
  model
}
