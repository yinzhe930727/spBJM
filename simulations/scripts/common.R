# Child processes inherit these one-thread limits. A numerical library already
# loaded in the current session may ignore changes to its thread settings.
if (!file.exists("modules/risk/load.R")) {
  stop("Run this from the extracted folder containing README.md.")
}
Sys.setenv(
  OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", MKL_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
  RCPP_PARALLEL_NUM_THREADS = "1", BLIS_NUM_THREADS = "1"
)
options(stringsAsFactors = FALSE)
.libPaths(c("libraries/shared", .libPaths()))

# Each version has its own installation. Never switch versions inside a fit.
use_library <- function(which) {
  expected <- switch(which,
    historical = "0.1.15",
    full_support = "0.1.16.9001",
    current = "0.1.16.9002",
    stop("Unknown library")
  )
  lib <- file.path("libraries", which)
  .libPaths(c(lib, .libPaths()))
  package <- if (which == "current") "spBJM" else "splineBJM"
  if (!dir.exists(lib) || !requireNamespace(package, quietly = TRUE) ||
      as.character(getNamespaceVersion(package)) != expected) {
    stop("Expected ", package, " ", expected, ". Run Rscript setup.R ", which, " first.")
  }
  # JMbayes2 starts independent R workers. Give them the same local library
  # search order as the parent process, including the pinned dependency versions.
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  suppressPackageStartupMessages(library(package, character.only = TRUE))
}

# A new R session keeps simulation seeds and package namespaces separate.
run_script <- function(script, args = character()) {
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(script), shQuote(as.character(args)))
  )
  if (status != 0L) stop("Failed to run ", script, ". See the message above.")
}

# Keep the fitting environment in the checkpoint. The session that later
# summarizes these results can have different package versions.
fit_environment <- function() {
  packages <- sort(loadedNamespaces())
  list(R = R.version.string, platform = R.version$platform,
       BLAS = basename(unname(extSoftVersion()["BLAS"])),
       packages = setNames(vapply(packages, function(p) {
         as.character(getNamespaceVersion(p))
       }, character(1)), packages))
}
