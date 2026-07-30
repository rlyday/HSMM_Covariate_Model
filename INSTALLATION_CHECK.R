required <- c("mhsmm", "mvtnorm")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0L) {
  stop(
    "Install the following package(s) before continuing: ",
    paste(missing, collapse = ", "),
    call. = FALSE
  )
}

cat("R version:\n")
print(R.version.string)
cat("\nmhsmm version:\n")
print(utils::packageVersion("mhsmm"))
cat("\nmvtnorm version:\n")
print(utils::packageVersion("mvtnorm"))

cat("\nCompiled mhsmm backward routine:\n")
print(getNativeSymbolInfo("backward", PACKAGE = "mhsmm"))

cat("\nCompiled mhsmm Viterbi routine:\n")
print(getNativeSymbolInfo("viterbi", PACKAGE = "mhsmm"))

source("R/load_all.R")
cat("\nCovariateHSMM functions loaded successfully.\n")
