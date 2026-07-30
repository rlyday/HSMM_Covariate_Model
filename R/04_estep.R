covhsmm_emission_density <- function(x, model, probability_floor) {
  p <- sapply(seq_len(model$J), function(state) {
    model$dens.emission(x, state, model)
  })
  p <- as.matrix(p)
  if (nrow(p) != nrow(x) || ncol(p) != model$J) {
    stop("The emission density function returned an unexpected dimension.", call. = FALSE)
  }
  if (any(!is.finite(p))) stop("Non-finite emission densities were produced.", call. = FALSE)
  if (any(apply(p, 1L, max) <= 0)) {
    stop("At least one time point has zero emission density under every state.", call. = FALSE)
  }
  pmax(p, probability_floor)
}

covhsmm_run_group_estep <- function(group, x, dwell_object, model, control) {
  p <- covhsmm_emission_density(x, model, control$probability_floor)
  n_rows <- nrow(x)
  k <- model$J
  m <- model$max_dwell

  ans <- .C(
    "backward",
    transition = as.double(model$transition),
    init = as.double(model$init),
    p = as.double(p),
    d = as.double(dwell_object$d),
    D = as.double(dwell_object$D),
    timelength = as.integer(group$lengths),
    J = as.integer(k),
    M = as.integer(rep(m, k)),
    L1 = double(n_rows * k),
    N = double(n_rows),
    eta = double(m * k),
    F1 = double(k * n_rows),
    si = double(k * n_rows),
    gamma = double(k * n_rows),
    nsequences = as.integer(length(group$lengths)),
    totallength = as.integer(n_rows),
    G = double(k * n_rows),
    PACKAGE = "mhsmm"
  )

  gamma <- matrix(ans$gamma, ncol = k)
  eta <- matrix(ans$eta, ncol = k)
  L1 <- matrix(ans$L1, ncol = k)
  transition <- matrix(ans$transition, ncol = k)

  if (any(!is.finite(gamma)) || any(!is.finite(eta)) || any(!is.finite(L1))) {
    stop("The mhsmm E-step produced non-finite posterior quantities.", call. = FALSE)
  }
  gamma[gamma < 0 & gamma > -1e-10] <- 0
  eta[eta < 0 & eta > -1e-10] <- 0
  if (any(gamma < 0) || any(eta < 0)) {
    stop("The mhsmm E-step produced materially negative posterior quantities.", call. = FALSE)
  }
  if (any(!is.finite(ans$N)) || any(ans$N <= 0)) {
    stop("The mhsmm E-step produced invalid likelihood scaling values.", call. = FALSE)
  }

  ranges <- covhsmm_row_ranges(group$lengths)
  list(
    gamma = gamma,
    eta = eta,
    L1 = L1,
    transition = transition,
    scaling = ans$N,
    loglik = sum(log(ans$N)),
    first_rows = ranges$starts,
    last_rows = ranges$ends,
    global_rows = group$global_rows,
    subject_count = length(group$lengths),
    group_id = group$id
  )
}

covhsmm_tail_for_group <- function(dwell_object, group_id, threshold) {
  d <- dwell_object$d
  m <- nrow(d)
  boundary <- seq.int(max(1L, m - 4L), m)
  total <- colSums(d)
  tail <- colSums(d[boundary, , drop = FALSE]) / pmax(total, .Machine$double.xmin)
  data.frame(
    group = group_id,
    state = seq_len(ncol(d)),
    boundary_mass = tail,
    flag = tail > threshold
  )
}

covhsmm_run_estep <- function(prepared, model, control) {
  group_results <- vector("list", length(prepared$groups))
  tail_results <- vector("list", length(prepared$groups))
  full_gamma <- matrix(NA_real_, nrow = nrow(prepared$stacked), ncol = model$J)
  initial_counts <- rep(0, model$J)
  transition_counts <- matrix(0, nrow = model$J, ncol = model$J)
  loglik <- 0

  for (g in seq_along(prepared$groups)) {
    group <- prepared$groups[[g]]
    dwell_object <- covhsmm_build_dwell(
      design = group$design,
      beta = model$dwell_beta,
      dwell = model$dwell,
      shape = model$dwell_shape,
      max_dwell = model$max_dwell,
      control = control
    )
    result <- covhsmm_run_group_estep(
      group = group,
      x = prepared$stacked[group$global_rows, , drop = FALSE],
      dwell_object = dwell_object,
      model = model,
      control = control
    )

    # Retain only the group-level dwell sufficient statistic required by the
    # M-step; large gamma and L1 arrays are pooled immediately and discarded.
    group_results[[g]] <- list(
      eta = result$eta,
      group_id = result$group_id,
      subject_count = result$subject_count
    )
    tail_results[[g]] <- covhsmm_tail_for_group(
      dwell_object,
      group_id = group$id,
      threshold = control$tail_warning_threshold
    )
    full_gamma[result$global_rows, ] <- result$gamma
    loglik <- loglik + result$loglik

    initial_counts <- initial_counts + colSums(
      result$gamma[result$first_rows, , drop = FALSE]
    )

    # The mhsmm C routine returns a row-normalized transition update. Its row
    # denominator is the sum of L1 over all but the final two positions of
    # each sequence. Reconstruct numerator counts so groups can be pooled
    # before row normalization.
    departure_rows <- unlist(lapply(seq_along(result$first_rows), function(i) {
      start <- result$first_rows[i]
      end <- result$last_rows[i] - 2L
      if (end < start) integer(0) else seq.int(start, end)
    }), use.names = FALSE)
    expected_departures <- if (length(departure_rows) > 0L) {
      colSums(result$L1[departure_rows, , drop = FALSE])
    } else {
      rep(0, model$J)
    }
    for (state in seq_len(model$J)) {
      if (is.finite(expected_departures[state]) && expected_departures[state] > 0 &&
          all(is.finite(result$transition[state, ]))) {
        transition_counts[state, ] <- transition_counts[state, ] +
          result$transition[state, ] * expected_departures[state]
      }
    }
  }

  if (anyNA(full_gamma)) stop("Internal error while restoring posterior row order.", call. = FALSE)

  list(
    loglik = loglik,
    gamma = full_gamma,
    groups = group_results,
    tail_diagnostic = do.call(rbind, tail_results),
    updated_init = covhsmm_normalize_probability(initial_counts, model$init),
    updated_transition = covhsmm_normalize_transition(
      transition_counts,
      old_transition = model$transition
    )
  )
}
