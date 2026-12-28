# Install missing dependencies locally. No argument selects the archive workflow.
source("scripts/common.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "archive"
choices <- c("archive", "current", "historical", "full_support", "screening", "all")
if (!mode %in% choices) stop("Choose one of ", paste(choices, collapse = ", "))
if (getRversion() < "4.2.2") stop("Use R 4.2.2 or later for the simulation bundle.")

shared <- "libraries/shared"
dir.create(shared, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(shared, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
# Subprocesses also need to find locally installed dependencies.
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
needs <- c("data.table", "ggplot2", "cowplot", "ragg", "R.utils", "statmod", "digest")
if (mode %in% c("screening", "all")) {
  needs <- c(needs, "survival", "lme4", "numDeriv", "jsonlite")
}
if (mode %in% c("all", "current", "historical", "full_support")) {
  needs <- c(needs, "lme4", "Rcpp", "RcppEigen", "survival", "magrittr", "jsonlite")
}
if (mode %in% c("all", "historical")) {
  needs <- c(
    needs, "nlme", "GLMMadaptive", "coda", "parallelly", "RcppArmadillo",
    "matrixStats", "gridExtra", "abind", "survC1", "MASS", "mvtnorm",
    "withr", "glmmTMB", "pracma", "cubature", "SurvRegCensCov"
  )
}
# Figure 2 extracts the bottom legend by name, which needs ggplot2 >= 3.5.
# Also check requirements of the bundled tdROC source before compiling it.
minimum <- c(ggplot2 = "3.5.0", Rcpp = "1.0.10", survival = "3.4.0",
             magrittr = "2.0.3")
missing_packages <- function() {
  wanted <- unique(needs)
  need_update <- vapply(wanted, function(pkg) {
    if (!nzchar(system.file(package = pkg))) return(TRUE)
    pkg %in% names(minimum) && packageVersion(pkg) < package_version(minimum[[pkg]])
  }, logical(1))
  wanted[need_update]
}
if (length(missing_packages())) {
  install.packages(missing_packages(), lib = shared)
}
if (length(missing_packages())) {
  stop("Missing dependencies: ", paste(missing_packages(), collapse = ", "))
}

# Install exactly the archived source builds, even when another copy is global.
install_local <- function(name, version, destination) {
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path("packages", paste0(name, "_", version, ".tar.gz"))
  installed <- function() {
    file.exists(file.path(destination, name, "DESCRIPTION")) &&
      packageVersion(name, lib.loc = destination) == package_version(version)
  }
  if (!installed()) {
    install.packages(archive, repos = NULL, lib = destination, type = "source")
  }
  if (!installed()) stop("Installation failed for ", archive)
  message(name, " ", version, " ready in ", destination)
}
versions <- c(current = "0.1.16.9002", historical = "0.1.15", full_support = "0.1.16.9001")
selected <- if (mode == "all") names(versions) else intersect(mode, names(versions))
if (length(selected)) install_local("tdROC", "2.0", shared)
for (id in selected) {
  package <- if (id == "current") "spBJM" else "splineBJM"
  install_local(package, versions[[id]], file.path("libraries", id))
}
if ("historical" %in% selected) install_local("JMbayes2", "0.6-0", "libraries/historical")
message("Setup complete for ", mode, ".")
