`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

covhsmm_check_packages <- function(require_excel = FALSE, require_alignment = FALSE) {
  packages <- c("mhsmm", "mvtnorm")
  if (isTRUE(require_excel)) packages <- c(packages, "readxl")

  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(
      "Please install the following package(s) before continuing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  installed <- as.character(utils::packageVersion("mhsmm"))
  if (!identical(installed, "0.4.21")) {
    warning(
      "This implementation was written against mhsmm 0.4.21; installed version is ",
      installed, ". Run the smoke test before a full analysis.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

covhsmm_default_control <- function() {
  list(
    covariance_jitter = 1e-8,
    probability_floor = 1e-300,
    optimizer_maxit = 300L,
    optimizer_reltol = 1e-9,
    beta_bound = 20,
    log_shape_lower = log(0.05),
    log_shape_upper = log(1e4),
    likelihood_decrease_tolerance = 1e-5,
    tail_warning_threshold = 0.01
  )
}

covhsmm_merge_control <- function(control = list()) {
  defaults <- covhsmm_default_control()
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0L) {
    stop("Unknown control option(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  utils::modifyList(defaults, control)
}

covhsmm_numeric_matrix <- function(x, name = "matrix") {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (length(dim(x)) != 2L || nrow(x) < 1L || ncol(x) < 1L) {
    stop(name, " must be a non-empty numeric matrix.", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop(name, " contains missing or non-finite values.", call. = FALSE)
  }
  x
}

covhsmm_natural_order <- function(x) {
  base <- basename(x)
  match_object <- regexpr("[0-9]+", base)
  number_text <- ifelse(
    match_object > 0,
    regmatches(base, match_object),
    NA_character_
  )
  number <- suppressWarnings(as.integer(number_text))
  number[is.na(number)] <- .Machine$integer.max
  order(number, base)
}

covhsmm_row_ranges <- function(lengths) {
  lengths <- as.integer(lengths)
  ends <- cumsum(lengths)
  starts <- ends - lengths + 1L
  list(starts = starts, ends = ends)
}

covhsmm_normalize_probability <- function(x, fallback = NULL) {
  x[!is.finite(x) | x < 0] <- 0
  total <- sum(x)
  if (total <= 0) {
    if (is.null(fallback)) return(rep(1 / length(x), length(x)))
    return(fallback / sum(fallback))
  }
  x / total
}

covhsmm_normalize_transition <- function(counts, old_transition = NULL) {
  counts <- as.matrix(counts)
  k <- nrow(counts)
  diag(counts) <- 0
  out <- matrix(0, nrow = k, ncol = k)

  for (state in seq_len(k)) {
    row_total <- sum(counts[state, ])
    if (is.finite(row_total) && row_total > 0) {
      out[state, ] <- counts[state, ] / row_total
    } else if (!is.null(old_transition)) {
      out[state, ] <- old_transition[state, ]
    } else {
      out[state, -state] <- 1 / (k - 1)
    }
  }
  diag(out) <- 0
  out
}

covhsmm_stabilize_covariance <- function(sigma, jitter = 1e-8) {
  sigma <- as.matrix(sigma)
  sigma <- (sigma + t(sigma)) / 2
  p <- nrow(sigma)
  if (p != ncol(sigma)) stop("Covariance matrix must be square.", call. = FALSE)

  attempt <- jitter
  for (i in 0:8) {
    candidate <- sigma + diag(attempt, p)
    ok <- tryCatch({
      chol(candidate)
      TRUE
    }, error = function(e) FALSE)
    if (ok) return(candidate)
    attempt <- if (attempt == 0) 1e-10 else attempt * 10
  }
  stop(
    "A state covariance matrix could not be made positive definite with a small numerical jitter. ",
    "Check the number of regions, state occupancy, and initialization.",
    call. = FALSE
  )
}

covhsmm_safe_exp <- function(x, bound = 700) {
  exp(pmin(pmax(x, -bound), bound))
}

covhsmm_absolute_change <- function(current, previous) {
  abs(current - previous)
}

# Retained for backward compatibility with user scripts written before 0.1.5.1.
covhsmm_relative_change <- function(current, previous) {
  abs(current - previous) / (abs(previous) + 1)
}

covhsmm_message <- function(..., verbose = TRUE) {
  if (isTRUE(verbose)) message(...)
  invisible(NULL)
}
