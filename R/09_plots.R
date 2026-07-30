# Publication-oriented visualization helpers for fitted covariate HSMMs.
# These functions use base R graphics so no additional plotting package is required.

covhsmm_state_colors <- function(n_states) {
  grDevices::hcl.colors(n_states, palette = "Dark 3")
}

covhsmm_profile_colors <- function(n_profiles) {
  grDevices::hcl.colors(n_profiles, palette = "Dynamic")
}

covhsmm_probability_palette <- function(n = 101L) {
  grDevices::hcl.colors(n, palette = "Blues 3")
}

covhsmm_correlation_palette <- function(n = 201L) {
  grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(n)
}

covhsmm_plot_device <- function(file, width, height, res) {
  if (is.null(file)) return(FALSE)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  grDevices::png(filename = file, width = width, height = height, res = res)
  TRUE
}

covhsmm_restore_plot_device <- function(old_par, opened_device) {
  try(graphics::layout(matrix(1)), silent = TRUE)
  try(graphics::par(old_par), silent = TRUE)
  if (isTRUE(opened_device)) grDevices::dev.off()
  invisible(NULL)
}

covhsmm_resolve_subjects <- function(fit, subjects = NULL, default_n = 12L) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) {
    stop(
      "The fitted object was saved without data, so subject-level plots are unavailable.",
      call. = FALSE
    )
  }

  if (is.null(subjects)) {
    subjects <- seq_len(min(as.integer(default_n), fit$n_subjects))
  }

  subject_names <- fit$data$subject_names
  if (is.character(subjects)) {
    index <- match(subjects, subject_names)
    if (anyNA(index)) {
      missing <- subjects[is.na(index)]
      stop("Subject(s) not found: ", paste(missing, collapse = ", "), call. = FALSE)
    }
    return(index)
  }

  index <- as.integer(subjects)
  if (
    length(index) < 1L ||
    any(!is.finite(index)) ||
    any(index < 1L) ||
    any(index > fit$n_subjects)
  ) {
    stop("Invalid subject index supplied.", call. = FALSE)
  }
  index
}

covhsmm_filename_safe <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x[nchar(x) == 0L] <- "subject"
  x
}

covhsmm_draw_continuous_key <- function(zlim, palette, label, side = 4L) {
  key_values <- seq(zlim[1L], zlim[2L], length.out = length(palette))
  # Keep margins deliberately small because this panel is narrow. Larger
  # margins can trigger "figure margins too large" on PNG devices.
  graphics::par(
    mar = c(2.2, 0.2, 2.2, 2.6),
    mgp = c(1.5, 0.35, 0),
    tcl = -0.25,
    cex.axis = 0.78
  )
  graphics::image(
    x = c(0, 1),
    y = key_values,
    z = matrix(rep(key_values, each = 2L), nrow = 2L),
    col = palette,
    zlim = zlim,
    axes = FALSE,
    xlab = "",
    ylab = ""
  )
  graphics::axis(side, las = 1, cex.axis = 0.78)
  graphics::mtext(label, side = side, line = 1.55, cex = 0.82)
  graphics::box()
}

plot_transition_matrix <- function(fit,
                                   file = NULL,
                                   width = 850,
                                   height = 700,
                                   res = 120,
                                   digits = 2,
                                   main = "Estimated transition probabilities") {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))

  transition <- fit$model$transition
  n_states <- nrow(transition)
  palette <- covhsmm_probability_palette()
  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::layout(matrix(c(1, 2), nrow = 1L), widths = c(5, 1.05))
  graphics::par(mar = c(5, 5, 4, 1))

  graphics::image(
    x = seq_len(n_states),
    y = seq_len(n_states),
    z = t(transition[n_states:1L, , drop = FALSE]),
    col = palette,
    zlim = c(0, 1),
    axes = FALSE,
    xlab = "To state",
    ylab = "From state",
    main = main,
    asp = 1
  )
  graphics::axis(1, at = seq_len(n_states), labels = paste0("State ", seq_len(n_states)))
  graphics::axis(
    2,
    at = seq_len(n_states),
    labels = paste0("State ", rev(seq_len(n_states))),
    las = 1
  )

  for (from_state in seq_len(n_states)) {
    for (to_state in seq_len(n_states)) {
      value <- transition[from_state, to_state]
      text_color <- if (value >= 0.55) "white" else "black"
      graphics::text(
        x = to_state,
        y = n_states - from_state + 1L,
        labels = format(round(value, digits), nsmall = digits),
        col = text_color,
        font = 2
      )
    }
  }
  graphics::box()
  covhsmm_draw_continuous_key(c(0, 1), palette, "Probability")
  invisible(transition)
}

plot_state_sequences <- function(fit,
                                 subjects = NULL,
                                 max_time = NULL,
                                 file = NULL,
                                 width = 1400,
                                 height = NULL,
                                 res = 120,
                                 main = NULL,
                                 show_subject_labels = TRUE,
                                 sequence_method = c("viterbi", "marginal")) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  sequence_method <- match.arg(sequence_method)
  subject_index <- covhsmm_resolve_subjects(fit, subjects, default_n = 12L)
  subject_names <- fit$data$subject_names[subject_index]
  selected <- if (sequence_method == "viterbi") {
    sequences <- viterbi_states(fit, subject = subject_index)
    if (!is.list(sequences)) {
      sequences <- list(sequences)
      names(sequences) <- subject_names
    }
    sequences
  } else {
    decoded_states(fit)[subject_index]
  }

  if (is.null(main)) {
    main <- if (sequence_method == "viterbi") {
      "Viterbi state sequences"
    } else {
      "Marginal maximum-posterior state sequences"
    }
  }

  selected_lengths <- vapply(selected, length, integer(1))
  if (is.null(max_time)) max_time <- max(selected_lengths)
  max_time <- as.integer(max_time)
  if (!is.finite(max_time) || max_time < 1L) {
    stop("max_time must be a positive integer.", call. = FALSE)
  }

  sequence_matrix <- matrix(
    NA_real_,
    nrow = length(subject_index),
    ncol = max_time,
    dimnames = list(subject_names, NULL)
  )
  for (i in seq_along(selected)) {
    take <- min(length(selected[[i]]), max_time)
    sequence_matrix[i, seq_len(take)] <- selected[[i]][seq_len(take)]
  }

  if (is.null(height)) {
    height <- max(500, 55 * length(subject_index) + 220)
  }

  n_states <- fit$n_states
  state_colors <- covhsmm_state_colors(n_states)
  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::par(mar = c(5, 9, 4, 8), xpd = NA)
  extra_x <- max(2, round(max_time * 0.13))
  if (nrow(sequence_matrix) == 1L) {
    y_values <- c(0, 1)
    z_values <- cbind(sequence_matrix[1L, ], sequence_matrix[1L, ])
    y_axis_at <- 0.5
    y_axis_labels <- subject_names
  } else {
    y_values <- seq_len(nrow(sequence_matrix))
    z_values <- t(sequence_matrix[nrow(sequence_matrix):1L, , drop = FALSE])
    y_axis_at <- seq_along(subject_names)
    y_axis_labels <- rev(subject_names)
  }

  graphics::image(
    x = seq_len(max_time),
    y = y_values,
    z = z_values,
    col = state_colors,
    breaks = seq(0.5, n_states + 0.5, by = 1),
    axes = FALSE,
    xlab = "Time point",
    ylab = "",
    main = main,
    xlim = c(1, max_time + extra_x),
    useRaster = TRUE
  )
  graphics::axis(1)

  if (isTRUE(show_subject_labels)) {
    if (length(y_axis_labels) > 40L) {
      keep <- unique(round(seq(1, length(y_axis_labels), length.out = 20L)))
      graphics::axis(
        2,
        at = y_axis_at[keep],
        labels = y_axis_labels[keep],
        las = 1,
        cex.axis = 0.72
      )
    } else {
      graphics::axis(2, at = y_axis_at, labels = y_axis_labels, las = 1, cex.axis = 0.82)
    }
  }

  graphics::legend(
    x = max_time + max(1, round(max_time * 0.015)),
    y = nrow(sequence_matrix),
    legend = paste("State", seq_len(n_states)),
    fill = state_colors,
    border = NA,
    bty = "n",
    xjust = 0,
    yjust = 1,
    cex = 0.9
  )
  graphics::box()
  invisible(sequence_matrix)
}

plot_subject_posterior <- function(fit,
                                   subject = 1L,
                                   file = NULL,
                                   width = 1400,
                                   height = 650,
                                   res = 120,
                                   main = NULL,
                                   sequence_method = c("viterbi", "marginal")) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  sequence_method <- match.arg(sequence_method)
  subject_index <- covhsmm_resolve_subjects(fit, subject, default_n = 1L)
  if (length(subject_index) != 1L) {
    stop("plot_subject_posterior() accepts one subject at a time.", call. = FALSE)
  }

  subject_name <- fit$data$subject_names[subject_index]
  posterior <- posterior_probabilities(fit, subject = subject_index)
  decoded <- if (sequence_method == "viterbi") {
    viterbi_states(fit, subject = subject_index)
  } else {
    max.col(posterior, ties.method = "first")
  }
  sequence_label <- if (sequence_method == "viterbi") {
    "Viterbi"
  } else {
    "Marginal MAP"
  }
  n_states <- fit$n_states
  state_colors <- covhsmm_state_colors(n_states)
  transparent_colors <- grDevices::adjustcolor(state_colors, alpha.f = 0.78)
  time <- seq_len(nrow(posterior))

  if (is.null(main)) main <- paste("Posterior state probabilities:", subject_name)

  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::layout(matrix(c(1, 2), nrow = 2L), heights = c(5, 0.8))
  graphics::par(mar = c(1, 5, 4, 2))
  graphics::plot(
    range(time),
    c(0, 1),
    type = "n",
    xlab = "",
    ylab = "Posterior probability",
    main = main,
    axes = FALSE
  )
  graphics::axis(2, las = 1)
  graphics::box()

  cumulative <- t(apply(posterior, 1L, cumsum))
  lower <- cbind(0, cumulative[, -n_states, drop = FALSE])
  for (state in seq_len(n_states)) {
    graphics::polygon(
      x = c(time, rev(time)),
      y = c(lower[, state], rev(cumulative[, state])),
      col = transparent_colors[state],
      border = NA
    )
  }
  graphics::abline(h = c(0, 1), col = "grey50", lwd = 0.5)
  graphics::legend(
    "topright",
    legend = paste("State", seq_len(n_states)),
    fill = state_colors,
    border = NA,
    bty = "n",
    ncol = min(n_states, 4L),
    cex = 0.86
  )

  graphics::par(mar = c(4.5, 5, 0.3, 2))
  graphics::image(
    x = time,
    y = c(0, 1),
    z = cbind(decoded, decoded),
    col = state_colors,
    breaks = seq(0.5, n_states + 0.5, by = 1),
    axes = FALSE,
    xlab = "Time point",
    ylab = sequence_label,
    useRaster = TRUE
  )
  graphics::axis(1)
  graphics::box()
  invisible(list(
    posterior = posterior,
    decoded = decoded,
    sequence_method = sequence_method
  ))
}

state_correlation_matrices <- function(fit) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  lapply(fit$model$parms.emission$sigma, stats::cov2cor)
}

covhsmm_region_labels <- function(fit, region_labels = NULL) {
  p <- fit$n_regions
  if (is.null(region_labels) && !is.null(fit$data)) {
    region_labels <- colnames(fit$data$stacked)
  }
  if (is.null(region_labels) || length(region_labels) != p || any(!nzchar(region_labels))) {
    region_labels <- paste0("R", seq_len(p))
  }
  as.character(region_labels)
}

covhsmm_plot_matrix_panel <- function(matrix_value,
                                      palette,
                                      zlim,
                                      title,
                                      labels,
                                      show_labels = TRUE,
                                      show_values = FALSE,
                                      digits = 2L) {
  p <- nrow(matrix_value)
  graphics::image(
    x = seq_len(p),
    y = seq_len(p),
    z = t(matrix_value[p:1L, , drop = FALSE]),
    col = palette,
    zlim = zlim,
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = title,
    asp = 1,
    useRaster = TRUE
  )

  if (isTRUE(show_labels)) {
    graphics::axis(1, at = seq_len(p), labels = labels, las = 2, cex.axis = 0.68)
    graphics::axis(2, at = seq_len(p), labels = rev(labels), las = 2, cex.axis = 0.68)
  }

  if (isTRUE(show_values) && p <= 12L) {
    for (row in seq_len(p)) {
      for (column in seq_len(p)) {
        value <- matrix_value[row, column]
        graphics::text(
          column,
          p - row + 1L,
          labels = format(round(value, digits), nsmall = digits),
          cex = 0.58,
          col = if (abs(value) > 0.55) "white" else "black"
        )
      }
    }
  }
  graphics::box()
}

plot_state_correlation_matrix <- function(fit,
                                          state,
                                          region_labels = NULL,
                                          file = NULL,
                                          width = 850,
                                          height = 760,
                                          res = 120,
                                          show_labels = NULL,
                                          show_values = FALSE,
                                          digits = 2,
                                          main = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  state <- as.integer(state)
  if (length(state) != 1L || is.na(state) || state < 1L || state > fit$n_states) {
    stop("Invalid state.", call. = FALSE)
  }

  correlation <- state_correlation_matrices(fit)[[state]]
  labels <- covhsmm_region_labels(fit, region_labels)
  if (is.null(show_labels)) show_labels <- fit$n_regions <= 30L
  if (is.null(main)) main <- paste("State", state, "correlation matrix")
  palette <- covhsmm_correlation_palette()

  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::layout(matrix(c(1, 2), nrow = 1L), widths = c(5, 1.05))
  margin_bottom <- if (isTRUE(show_labels)) 8 else 3
  margin_left <- if (isTRUE(show_labels)) 8 else 3
  graphics::par(mar = c(margin_bottom, margin_left, 4, 1))
  covhsmm_plot_matrix_panel(
    matrix_value = correlation,
    palette = palette,
    zlim = c(-1, 1),
    title = main,
    labels = labels,
    show_labels = show_labels,
    show_values = show_values,
    digits = digits
  )
  covhsmm_draw_continuous_key(c(-1, 1), palette, "Correlation")
  invisible(correlation)
}

plot_all_state_correlations <- function(fit,
                                        region_labels = NULL,
                                        file = NULL,
                                        width = 1400,
                                        height = 1050,
                                        res = 120,
                                        show_labels = NULL,
                                        main = "State-specific correlation matrices") {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))

  correlations <- state_correlation_matrices(fit)
  labels <- covhsmm_region_labels(fit, region_labels)
  n_states <- fit$n_states
  if (is.null(show_labels)) show_labels <- fit$n_regions <= 15L
  palette <- covhsmm_correlation_palette()

  n_rows <- ceiling(sqrt(n_states))
  n_columns <- ceiling(n_states / n_rows)
  panel_count <- n_rows * n_columns
  layout_matrix <- matrix(seq_len(panel_count), nrow = n_rows, ncol = n_columns, byrow = TRUE)
  layout_matrix <- cbind(layout_matrix, rep(panel_count + 1L, n_rows))

  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::layout(layout_matrix, widths = c(rep(1, n_columns), 0.35))
  graphics::par(oma = c(0, 0, 3, 0))
  margin_bottom <- if (isTRUE(show_labels)) 5.5 else 2
  margin_left <- if (isTRUE(show_labels)) 5.5 else 2

  for (state in seq_len(panel_count)) {
    if (state <= n_states) {
      graphics::par(mar = c(margin_bottom, margin_left, 2.7, 1))
      covhsmm_plot_matrix_panel(
        matrix_value = correlations[[state]],
        palette = palette,
        zlim = c(-1, 1),
        title = paste("State", state),
        labels = labels,
        show_labels = show_labels,
        show_values = FALSE
      )
    } else {
      graphics::plot.new()
    }
  }
  covhsmm_draw_continuous_key(c(-1, 1), palette, "Correlation")
  graphics::mtext(main, side = 3, outer = TRUE, line = 0.7, cex = 1.2, font = 2)
  invisible(correlations)
}

covhsmm_mode_value <- function(x) {
  tab <- table(x, useNA = "no")
  names(tab)[which.max(tab)]
}

covhsmm_reference_value <- function(x) {
  if (is.factor(x)) {
    return(factor(covhsmm_mode_value(x), levels = levels(x)))
  }
  if (is.character(x)) return(covhsmm_mode_value(x))
  if (is.logical(x)) return(as.logical(covhsmm_mode_value(x)))
  if (is.numeric(x)) {
    values <- sort(unique(x))
    if (length(values) <= 4L) return(values[which.max(tabulate(match(x, values)))])
    return(stats::median(x))
  }
  x[1L]
}

covhsmm_profile_value_label <- function(x) {
  if (is.numeric(x)) return(format(signif(x, 5), trim = TRUE))
  as.character(x)
}

covhsmm_default_dwell_profiles <- function(fit, max_profiles = 8L) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) {
    stop("The fitted object was saved without covariate data.", call. = FALSE)
  }

  variables <- all.vars(fit$formula)
  missing_variables <- setdiff(variables, names(fit$data$covariates))
  if (length(missing_variables) > 0L) {
    stop(
      "Automatic profiles are unavailable for transformed terms. Supply newdata manually.",
      call. = FALSE
    )
  }

  observed <- fit$data$covariates[, variables, drop = FALSE]
  reference <- observed[1L, , drop = FALSE]
  for (variable in variables) {
    reference[[variable]] <- covhsmm_reference_value(observed[[variable]])
  }

  profiles <- list(reference)
  labels <- "Reference profile"

  for (variable in variables) {
    x <- observed[[variable]]
    reference_value <- reference[[variable]][1L]

    if (is.factor(x)) {
      candidates <- levels(x)
    } else if (is.logical(x)) {
      candidates <- sort(unique(x))
    } else if (is.character(x)) {
      candidates <- sort(unique(x))
    } else if (is.numeric(x)) {
      unique_values <- sort(unique(x))
      if (length(unique_values) <= 4L) {
        candidates <- unique_values
      } else {
        candidates <- unique(c(min(x), max(x)))
      }
    } else {
      next
    }

    for (candidate in candidates) {
      same_as_reference <- identical(as.character(candidate), as.character(reference_value))
      if (same_as_reference) next

      profile <- reference
      if (is.factor(x)) {
        profile[[variable]] <- factor(candidate, levels = levels(x))
      } else {
        profile[[variable]] <- candidate
      }
      profiles[[length(profiles) + 1L]] <- profile
      labels <- c(
        labels,
        paste0(variable, " = ", covhsmm_profile_value_label(candidate))
      )
    }
  }

  out <- do.call(rbind, profiles)
  rownames(out) <- NULL
  duplicated_rows <- duplicated(as.data.frame(lapply(out, as.character), stringsAsFactors = FALSE))
  out <- out[!duplicated_rows, , drop = FALSE]
  labels <- labels[!duplicated_rows]

  if (nrow(out) > max_profiles) {
    keep <- unique(round(seq(1, nrow(out), length.out = max_profiles)))
    out <- out[keep, , drop = FALSE]
    labels <- labels[keep]
  }

  attr(out, "profile_labels") <- labels
  out
}

covhsmm_newdata_design <- function(fit, newdata) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  if (is.null(fit$data)) {
    stop("The fitted object was saved without data.", call. = FALSE)
  }
  newdata <- as.data.frame(newdata, stringsAsFactors = FALSE)
  terms_object <- stats::terms(fit$formula)
  factor_columns <- names(fit$data$model_frame)[
    vapply(fit$data$model_frame, is.factor, logical(1))
  ]
  for (variable in intersect(factor_columns, names(newdata))) {
    newdata[[variable]] <- factor(
      newdata[[variable]],
      levels = levels(fit$data$model_frame[[variable]])
    )
    if (anyNA(newdata[[variable]])) {
      stop("A plotting profile contains an unseen factor level for ", variable, ".", call. = FALSE)
    }
  }
  xlev <- lapply(fit$data$model_frame[factor_columns], levels)
  model_frame <- stats::model.frame(
    terms_object,
    data = newdata,
    na.action = stats::na.fail,
    xlev = xlev
  )
  design <- stats::model.matrix(
    terms_object,
    data = model_frame,
    contrasts.arg = attr(fit$data$X, "contrasts")
  )

  missing_columns <- setdiff(fit$design_names, colnames(design))
  extra_columns <- setdiff(colnames(design), fit$design_names)
  if (length(missing_columns) > 0L || length(extra_columns) > 0L) {
    stop(
      "The plotting profiles do not reproduce the fitted design matrix columns. ",
      "Check factor levels and transformed terms.",
      call. = FALSE
    )
  }
  design[, fit$design_names, drop = FALSE]
}

dwell_distribution_data <- function(fit,
                                    newdata = NULL,
                                    profile_labels = NULL,
                                    states = NULL,
                                    max_duration = NULL) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))

  if (is.null(newdata)) newdata <- covhsmm_default_dwell_profiles(fit)
  if (is.null(profile_labels)) profile_labels <- attr(newdata, "profile_labels")
  if (is.null(profile_labels)) {
    profile_labels <- rownames(newdata)
    default_rownames <- identical(profile_labels, as.character(seq_len(nrow(newdata))))
    if (is.null(profile_labels) || any(!nzchar(profile_labels)) || default_rownames) {
      profile_labels <- paste("Profile", seq_len(nrow(newdata)))
    }
  }
  if (length(profile_labels) != nrow(newdata)) {
    stop("profile_labels must have one entry per row of newdata.", call. = FALSE)
  }

  if (is.null(states)) states <- seq_len(fit$n_states)
  states <- as.integer(states)
  if (anyNA(states) || any(states < 1L) || any(states > fit$n_states)) {
    stop("Invalid state selection.", call. = FALSE)
  }

  if (is.null(max_duration)) max_duration <- fit$max_dwell
  max_duration <- as.integer(max_duration)
  if (!is.finite(max_duration) || max_duration < 2L) {
    stop("max_duration must be at least 2.", call. = FALSE)
  }

  design <- covhsmm_newdata_design(fit, newdata)
  linear_predictor <- design %*% t(fit$model$dwell_beta)
  base_mean <- covhsmm_safe_exp(linear_predictor)
  duration <- seq_len(max_duration)

  rows <- vector("list", nrow(newdata) * length(states))
  counter <- 0L
  for (profile in seq_len(nrow(newdata))) {
    for (state in states) {
      counter <- counter + 1L
      if (fit$dwell == "gamma") {
        expected_dwell <- base_mean[profile, state]
        density <- stats::dgamma(
          duration,
          shape = fit$model$dwell_shape[state],
          scale = expected_dwell / fit$model$dwell_shape[state]
        )
      } else {
        lambda <- base_mean[profile, state]
        expected_dwell <- 1 + lambda
        density <- stats::dpois(duration - 1L, lambda = lambda)
      }

      rows[[counter]] <- data.frame(
        profile = unname(profile_labels[profile]),
        profile_index = unname(profile),
        state = unname(state),
        duration = unname(duration),
        density = unname(density),
        expected_dwell = unname(expected_dwell),
        row.names = NULL,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

plot_sojourn_distributions <- function(fit,
                                       newdata = NULL,
                                       profile_labels = NULL,
                                       states = NULL,
                                       max_duration = NULL,
                                       file = NULL,
                                       width = 1400,
                                       height = 1000,
                                       res = 120,
                                       main = "Fitted sojourn distributions",
                                       show_expected_dwell = FALSE) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  distribution <- dwell_distribution_data(
    fit = fit,
    newdata = newdata,
    profile_labels = profile_labels,
    states = states,
    max_duration = max_duration
  )

  states <- sort(unique(distribution$state))
  profile_names <- unique(distribution$profile)
  n_profiles <- length(profile_names)
  colors <- covhsmm_profile_colors(n_profiles)
  line_types <- rep(c(1, 2, 3, 4, 5, 6), length.out = n_profiles)

  n_rows <- ceiling(sqrt(length(states)))
  n_columns <- ceiling(length(states) / n_rows)
  panel_count <- n_rows * n_columns
  legend_panel <- panel_count + 1L
  panel_layout <- matrix(seq_len(panel_count), nrow = n_rows, ncol = n_columns, byrow = TRUE)
  layout_matrix <- rbind(panel_layout, rep(legend_panel, n_columns))

  opened_device <- covhsmm_plot_device(file, width, height, res)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(covhsmm_restore_plot_device(old_par, opened_device), add = TRUE)

  graphics::layout(
    layout_matrix,
    heights = c(rep(1, n_rows), 0.42)
  )
  graphics::par(oma = c(2.5, 3, 4, 1))

  for (panel_index in seq_len(panel_count)) {
    if (panel_index > length(states)) {
      graphics::par(mar = rep(0, 4))
      graphics::plot.new()
      next
    }
    state <- states[panel_index]
    graphics::par(mar = c(4, 4, 3, 1))
    state_data <- distribution[distribution$state == state, , drop = FALSE]
    y_max <- max(state_data$density, na.rm = TRUE)
    if (!is.finite(y_max) || y_max <= 0) y_max <- 1
    x_max <- max(state_data$duration)
    graphics::plot(
      c(1, x_max),
      c(0, y_max * 1.06),
      type = "n",
      xlab = "Dwell duration",
      ylab = if (fit$dwell == "gamma") "Density" else "Probability",
      main = paste("State", state),
      las = 1
    )

    for (profile in seq_along(profile_names)) {
      curve <- state_data[state_data$profile == profile_names[profile], , drop = FALSE]
      graphics::lines(
        curve$duration,
        curve$density,
        col = colors[profile],
        lty = line_types[profile],
        lwd = 2.2
      )
      if (isTRUE(show_expected_dwell)) {
        graphics::abline(
          v = curve$expected_dwell[1L],
          col = grDevices::adjustcolor(colors[profile], alpha.f = 0.45),
          lty = 3,
          lwd = 1
        )
      }
    }
    graphics::box()
  }

  graphics::mtext(main, side = 3, outer = TRUE, line = 1.2, cex = 1.25, font = 2)
  note <- if (fit$dwell == "gamma") {
    "Gamma curves show fitted densities; covariates change the expected dwell time."
  } else {
    "Shifted-Poisson curves begin at duration 1; covariates change lambda = E(dwell) - 1."
  }
  graphics::mtext(note, side = 1, outer = TRUE, line = 0.7, cex = 0.82)

  # Dedicated legend panel is more reliable than overlaying a new full-device
  # figure after mfrow/layout, especially in RStudio's small plot pane.
  graphics::par(mar = c(0.2, 0.2, 0.2, 0.2))
  graphics::plot.new()
  graphics::legend(
    "center",
    legend = profile_names,
    col = colors,
    lty = line_types,
    lwd = 2.2,
    bty = "n",
    ncol = min(4L, n_profiles),
    cex = 0.82,
    xpd = NA
  )
  invisible(distribution)
}

save_covariate_hsmm_figures <- function(fit,
                                        output_dir,
                                        prefix = NULL,
                                        sequence_subjects = NULL,
                                        posterior_subjects = 1L,
                                        dwell_profiles = NULL,
                                        dwell_profile_labels = NULL,
                                        dwell_max_duration = NULL,
                                        region_labels = NULL,
                                        save_individual_correlations = TRUE,
                                        sequence_method = c("viterbi", "marginal")) {
  stopifnot(inherits(fit, "covariate_hsmm_fit"))
  sequence_method <- match.arg(sequence_method)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(prefix)) prefix <- fit$dwell

  sequence_file_label <- if (sequence_method == "viterbi") {
    "viterbi_state_sequences"
  } else {
    "marginal_map_state_sequences"
  }

  files <- list()
  files$transition_matrix <- file.path(output_dir, paste0(prefix, "_transition_matrix.png"))
  files$state_sequences <- file.path(
    output_dir,
    paste0(prefix, "_", sequence_file_label, ".png")
  )
  files$state_correlations <- file.path(output_dir, paste0(prefix, "_state_correlations.png"))
  files$sojourn_distributions <- file.path(output_dir, paste0(prefix, "_sojourn_distributions.png"))

  plot_transition_matrix(fit, file = files$transition_matrix)
  plot_state_sequences(
    fit,
    subjects = sequence_subjects,
    file = files$state_sequences,
    sequence_method = sequence_method
  )
  plot_all_state_correlations(
    fit,
    region_labels = region_labels,
    file = files$state_correlations
  )

  sojourn_data <- plot_sojourn_distributions(
    fit,
    newdata = dwell_profiles,
    profile_labels = dwell_profile_labels,
    max_duration = dwell_max_duration,
    file = files$sojourn_distributions
  )
  files$sojourn_plot_data <- file.path(output_dir, paste0(prefix, "_sojourn_plot_data.csv"))
  utils::write.csv(sojourn_data, files$sojourn_plot_data, row.names = FALSE)

  files$individual_correlations <- character(0)
  if (isTRUE(save_individual_correlations)) {
    for (state in seq_len(fit$n_states)) {
      state_file <- file.path(
        output_dir,
        paste0(prefix, "_state", state, "_correlation.png")
      )
      plot_state_correlation_matrix(
        fit,
        state = state,
        region_labels = region_labels,
        file = state_file
      )
      files$individual_correlations <- c(files$individual_correlations, state_file)
    }
  }

  files$posterior_probabilities <- character(0)
  if (!is.null(posterior_subjects)) {
    subject_index <- covhsmm_resolve_subjects(fit, posterior_subjects, default_n = 1L)
    for (index in subject_index) {
      subject_name <- fit$data$subject_names[index]
      posterior_file <- file.path(
        output_dir,
        paste0(
          prefix,
          "_posterior_",
          covhsmm_filename_safe(subject_name),
          ".png"
        )
      )
      plot_subject_posterior(
        fit,
        subject = index,
        file = posterior_file,
        sequence_method = sequence_method
      )
      files$posterior_probabilities <- c(files$posterior_probabilities, posterior_file)
    }
  }

  invisible(files)
}
