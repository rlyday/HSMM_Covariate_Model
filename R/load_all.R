# Source every implementation file in the required order.
#
# This loader deliberately searches the active source stack for *this*
# load_all.R file. Using sys.frame(1)$ofile is unreliable when load_all.R is
# sourced from another sourced script, because it can point to the parent
# script instead.
.covhsmm_source_files <- unlist(
  lapply(sys.frames(), function(frame) {
    value <- frame$ofile
    if (is.null(value) || length(value) == 0L || is.na(value[1L]) || !nzchar(value[1L])) {
      character(0)
    } else {
      as.character(value[1L])
    }
  }),
  use.names = FALSE
)

.covhsmm_loader_matches <- .covhsmm_source_files[
  basename(.covhsmm_source_files) == "load_all.R"
]

if (length(.covhsmm_loader_matches) > 0L) {
  .covhsmm_loader_path <- normalizePath(
    tail(.covhsmm_loader_matches, 1L),
    mustWork = TRUE
  )
  .covhsmm_r_dir <- dirname(.covhsmm_loader_path)
} else {
  # Interactive fallback when the file was pasted or evaluated rather than
  # sourced normally.
  .covhsmm_candidates <- unique(c(
    file.path(getwd(), "R"),
    getwd(),
    file.path(dirname(getwd()), "R")
  ))
  .covhsmm_candidates <- .covhsmm_candidates[
    file.exists(file.path(.covhsmm_candidates, "00_utils.R"))
  ]
  if (length(.covhsmm_candidates) == 0L) {
    stop(
      "Could not locate the CovariateHSMM R directory. Source R/load_all.R ",
      "from the project folder, or set the working directory to that folder.",
      call. = FALSE
    )
  }
  .covhsmm_r_dir <- normalizePath(.covhsmm_candidates[1L], mustWork = TRUE)
}

.covhsmm_files <- c(
  "00_utils.R",
  "01_data.R",
  "02_initialize.R",
  "03_dwell.R",
  "04_estep.R",
  "05_mstep.R",
  "06_fit.R",
  "07_methods.R",
  "08_bootstrap.R",
  "09_plots.R"
)

for (.covhsmm_file in .covhsmm_files) {
  source(file.path(.covhsmm_r_dir, .covhsmm_file), local = .GlobalEnv)
}

rm(
  .covhsmm_file,
  .covhsmm_files,
  .covhsmm_r_dir,
  .covhsmm_source_files,
  .covhsmm_loader_matches
)
if (exists(".covhsmm_loader_path", inherits = FALSE)) rm(.covhsmm_loader_path)
if (exists(".covhsmm_candidates", inherits = FALSE)) rm(.covhsmm_candidates)
