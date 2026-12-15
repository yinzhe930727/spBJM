# Load the historical estimators in dependency order. The adapter scripts
# below apply the study settings shared by all four methods.
source("scripts/common.R")
use_library("historical")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
base <- "modules/risk"
files <- c(
  "R/prediction_dgp.R", "R/baseline_standardization.R",
  "R/prediction_package_workflow.R", "R/prediction_comparators.R",
  "R/prediction_workflow.R", "vendor/slbjm_shen_li_tp_em.R",
  "R/four_method_workflow.R", "R/slbjm_univariate_adapter.R",
  "R/shared_cohort_workflow.R"
)
for (f in files) sys.source(file.path(base, "source", f), envir = .GlobalEnv)
source(file.path(base, "adapters.R"))
source(file.path(base, "budget_workflow.R"))
# These override the earlier development defaults in the archived source.
for (nm in c("r38_protocol", "r43_protocol", "r49_protocol")) {
  p <- get(nm)
  p$slbjm_tau <- 12
  p$slbjm_maxit <- 200L
  p$package_version <- "0.1.15"
  p$primary_evaluator <- "tdROC"
  assign(nm, p)
}
r49_sha256_file <- function(path) digest::digest(file = path, algo = "sha256")
r38_fit_diagnostics <- budget_preserved_diagnostics(r38_fit_diagnostics)
r49_set_rng_contract()
