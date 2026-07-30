covhsmm_initialize_emissions <- function(prepared, n_states, jitter) {
  p <- prepared$n_regions
  counts <- numeric(n_states)
  sums <- lapply(seq_len(n_states), function(i) numeric(p))
  crossproducts <- lapply(seq_len(n_states), function(i) matrix(0, p, p))

  # Match the legacy equal-temporal-segment initialization without retaining
  # a second full copy of all subject data in memory.
  for (i in seq_len(prepared$n_subjects)) {
    subject <- prepared$stacked[prepared$row_starts[i]:prepared$row_ends[i], , drop = FALSE]
    boundaries <- floor(seq(0, nrow(subject), length.out = n_states + 1L))
    for (state in seq_len(n_states)) {
      start <- boundaries[state] + 1L
      end <- boundaries[state + 1L]
      if (end - start + 1L < 2L) {
        stop(
          "A subject has too few time points for equal-segment initialization with ",
          n_states, " states.",
          call. = FALSE
        )
      }
      block <- subject[start:end, , drop = FALSE]
      counts[state] <- counts[state] + nrow(block)
      sums[[state]] <- sums[[state]] + colSums(block)
      crossproducts[[state]] <- crossproducts[[state]] + crossprod(block)
    }
  }

  means <- vector("list", n_states)
  covariances <- vector("list", n_states)
  for (state in seq_len(n_states)) {
    if (counts[state] <= 1L) stop("Insufficient data to initialize a state covariance.", call. = FALSE)
    means[[state]] <- sums[[state]] / counts[state]
    centered_ss <- crossproducts[[state]] - counts[state] * tcrossprod(means[[state]])
    sigma <- centered_ss / (counts[state] - 1)
    covariances[[state]] <- covhsmm_stabilize_covariance(sigma, jitter)
  }
  list(mu = means, sigma = covariances)
}

initialize_covariate_hsmm <- function(prepared,
                                      n_states,
                                      dwell,
                                      max_dwell,
                                      seed,
                                      control) {
  if (n_states < 2L) stop("n_states must be at least 2.", call. = FALSE)
  if (n_states >= min(prepared$lengths)) {
    stop("n_states must be smaller than every subject's sequence length.", call. = FALSE)
  }
  set.seed(seed)

  initial <- rep(1 / n_states, n_states)
  transition <- matrix(1 / (n_states - 1), nrow = n_states, ncol = n_states)
  diag(transition) <- 0
  emissions <- covhsmm_initialize_emissions(
    prepared,
    n_states = n_states,
    jitter = control$covariance_jitter
  )

  n_beta <- ncol(prepared$X)
  beta <- matrix(0, nrow = n_states, ncol = n_beta)
  colnames(beta) <- colnames(prepared$X)
  shape <- NULL

  if (dwell == "gamma") {
    shape <- sample(5:10, size = n_states, replace = TRUE)
    scale <- sample(10:30, size = n_states, replace = TRUE)
    initial_mean <- shape * scale
    beta[, "(Intercept)"] <- log(initial_mean)
    sojourn <- list(type = "gamma", shape = shape, scale = scale)
  } else if (dwell == "shifted_poisson") {
    initial_lambda <- sample(10:50, size = n_states, replace = TRUE)
    beta[, "(Intercept)"] <- log(initial_lambda)
    sojourn <- list(
      type = "poisson",
      lambda = initial_lambda,
      shift = rep(1L, n_states)
    )
  } else {
    stop("Unsupported dwell model.", call. = FALSE)
  }

  model <- list(
    J = n_states,
    init = initial,
    transition = transition,
    parms.emission = emissions,
    sojourn = sojourn,
    dens.emission = mhsmm::dmvnorm.hsmm,
    mstep = mhsmm::mstep.mvnorm,
    dwell = dwell,
    dwell_beta = beta,
    dwell_shape = shape,
    max_dwell = max_dwell
  )
  class(model) <- "hsmmspec"
  model
}
