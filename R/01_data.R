read_covariates_csv <- function(file, subject_id_col = NULL, ...) {
  out <- utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE, ...)
  unnamed <- which(names(out) == "" | grepl("^X(\\.\\d+)?$", names(out)))
  if (length(unnamed) > 0L) {
    candidate <- out[[unnamed[1L]]]
    if (length(candidate) == nrow(out) && all(candidate == seq_len(nrow(out)))) {
      out[[unnamed[1L]]] <- NULL
    }
  }
  if (!is.null(subject_id_col) && !subject_id_col %in% names(out)) {
    stop("subject_id_col was not found in the covariate file.", call. = FALSE)
  }
  out
}

read_subject_excel_folder <- function(folder,
                                      pattern = "\\.xlsx$",
                                      sheet = 1,
                                      col_names = FALSE,
                                      recursive = TRUE) {
  covhsmm_check_packages(require_excel = TRUE)
  files <- list.files(folder, pattern = pattern, full.names = TRUE, recursive = recursive)
  files <- files[!startsWith(basename(files), "~$")]
  if (length(files) == 0L) stop("No Excel subject files were found.", call. = FALSE)
  files <- files[covhsmm_natural_order(files)]
  subject_names <- tools::file_path_sans_ext(basename(files))
  if (anyDuplicated(subject_names)) {
    stop("Subject filenames are not unique after removing extensions.", call. = FALSE)
  }

  subjects <- lapply(files, function(path) {
    x <- readxl::read_excel(path, sheet = sheet, col_names = col_names)
    covhsmm_numeric_matrix(x, basename(path))
  })
  names(subjects) <- subject_names
  subjects
}

read_subject_excel_zip <- function(zip_file,
                                   pattern = "\\.xlsx$",
                                   sheet = 1,
                                   col_names = FALSE) {
  covhsmm_check_packages(require_excel = TRUE)
  if (!file.exists(zip_file)) stop("ZIP file was not found: ", zip_file, call. = FALSE)
  destination <- tempfile("covhsmm_excel_")
  dir.create(destination, recursive = TRUE)
  on.exit(unlink(destination, recursive = TRUE, force = TRUE), add = TRUE)
  utils::unzip(zip_file, exdir = destination)
  read_subject_excel_folder(
    destination,
    pattern = pattern,
    sheet = sheet,
    col_names = col_names,
    recursive = TRUE
  )
}

as_subject_list <- function(data, lengths = NULL) {
  if (is.list(data) && !is.data.frame(data)) {
    if (length(data) < 2L) stop("At least two subject sequences are required.", call. = FALSE)
    subjects <- lapply(seq_along(data), function(i) {
      covhsmm_numeric_matrix(data[[i]], paste0("data[[", i, "]]"))
    })
    supplied_names <- names(data)
    if (is.null(supplied_names) || any(!nzchar(supplied_names))) {
      supplied_names <- paste0("subject", seq_along(subjects))
    }
    names(subjects) <- supplied_names
  } else {
    stacked <- covhsmm_numeric_matrix(data, "data")
    if (is.null(lengths)) {
      stop("lengths must be supplied when data is a stacked matrix.", call. = FALSE)
    }
    lengths <- as.integer(lengths)
    if (any(lengths <= 0L) || sum(lengths) != nrow(stacked)) {
      stop("lengths must be positive and sum to nrow(data).", call. = FALSE)
    }
    ranges <- covhsmm_row_ranges(lengths)
    subjects <- lapply(seq_along(lengths), function(i) {
      stacked[ranges$starts[i]:ranges$ends[i], , drop = FALSE]
    })
    names(subjects) <- paste0("subject", seq_along(subjects))
  }

  p <- unique(vapply(subjects, ncol, integer(1)))
  if (length(p) != 1L) stop("All subjects must have the same number of regions.", call. = FALSE)
  subjects
}

covhsmm_standardize_subject <- function(x) {
  center <- colMeans(x)
  spread <- apply(x, 2, stats::sd)
  bad <- !is.finite(spread) | spread <= 0
  if (any(bad)) {
    stop(
      "At least one brain-region time series has zero or undefined variance within a subject.",
      call. = FALSE
    )
  }
  sweep(sweep(x, 2, center, "-"), 2, spread, "/")
}

covhsmm_group_design_rows <- function(X) {
  keys <- apply(X, 1, function(row) paste(sprintf("%.17g", row), collapse = "|"))
  match(keys, unique(keys))
}

covhsmm_assemble_prepared <- function(subjects,
                                      covariates,
                                      formula,
                                      model_frame,
                                      X,
                                      standardized) {
  n_subjects <- length(subjects)
  subject_lengths <- vapply(subjects, nrow, integer(1))
  if (any(subject_lengths < 2L)) stop("Every subject needs at least two time points.", call. = FALSE)
  n_regions <- unique(vapply(subjects, ncol, integer(1)))
  if (length(n_regions) != 1L) stop("All subjects must have the same number of regions.", call. = FALSE)
  ranges <- covhsmm_row_ranges(subject_lengths)
  stacked <- do.call(rbind, subjects)
  group_id <- covhsmm_group_design_rows(X)

  groups <- lapply(sort(unique(group_id)), function(g) {
    subject_index <- which(group_id == g)
    global_rows <- unlist(lapply(subject_index, function(i) {
      ranges$starts[i]:ranges$ends[i]
    }), use.names = FALSE)
    list(
      id = g,
      subject_index = subject_index,
      design = X[subject_index[1L], , drop = TRUE],
      lengths = subject_lengths[subject_index],
      global_rows = global_rows
    )
  })

  out <- list(
    stacked = stacked,
    lengths = subject_lengths,
    n_subjects = n_subjects,
    n_regions = as.integer(n_regions),
    covariates = covariates,
    formula = formula,
    model_frame = model_frame,
    X = X,
    design_names = colnames(X),
    group_id = group_id,
    groups = groups,
    standardized = isTRUE(standardized),
    subject_names = names(subjects),
    row_starts = ranges$starts,
    row_ends = ranges$ends
  )
  class(out) <- "covariate_hsmm_data"
  out
}

prepare_covariate_hsmm_data <- function(data,
                                        covariates,
                                        formula,
                                        lengths = NULL,
                                        subject_id_col = NULL,
                                        standardize = TRUE) {
  subjects <- as_subject_list(data, lengths = lengths)
  n_subjects <- length(subjects)
  covariates <- as.data.frame(covariates, stringsAsFactors = FALSE)

  if (nrow(covariates) != n_subjects) {
    stop(
      "The covariate table has ", nrow(covariates), " rows but there are ",
      n_subjects, " subject sequences.",
      call. = FALSE
    )
  }

  if (!is.null(subject_id_col)) {
    if (!subject_id_col %in% names(covariates)) {
      stop("subject_id_col was not found in covariates.", call. = FALSE)
    }
    ids <- as.character(covariates[[subject_id_col]])
    if (anyDuplicated(ids)) stop("Subject IDs in covariates must be unique.", call. = FALSE)
    match_index <- match(names(subjects), ids)
    if (anyNA(match_index)) stop("Not all subject matrices match an ID in covariates.", call. = FALSE)
    covariates <- covariates[match_index, , drop = FALSE]
  }

  if (isTRUE(standardize)) {
    subjects <- lapply(subjects, covhsmm_standardize_subject)
  }

  formula <- stats::as.formula(formula)
  if (attr(stats::terms(formula), "response") != 0L) {
    stop("Use a right-hand-side formula with no response, for example ~ sex + age.", call. = FALSE)
  }
  model_frame <- stats::model.frame(formula, data = covariates, na.action = stats::na.fail)
  X <- stats::model.matrix(formula, data = model_frame)
  storage.mode(X) <- "double"
  if (!"(Intercept)" %in% colnames(X)) {
    stop("The first release requires an intercept in the dwell-time formula.", call. = FALSE)
  }
  if (qr(X)$rank < ncol(X)) {
    stop("The covariate design matrix is rank deficient.", call. = FALSE)
  }

  covhsmm_assemble_prepared(
    subjects = subjects,
    covariates = covariates,
    formula = formula,
    model_frame = model_frame,
    X = X,
    standardized = isTRUE(standardize)
  )
}
