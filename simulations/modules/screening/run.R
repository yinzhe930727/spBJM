# One simulated cohort supplies the complete-case and censoring-adjusted tests.
source("scripts/common.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
kind <- match.arg(args[1], c("null", "power"))
scenario <- as.integer(args[2])
repetition <- as.integer(args[3])
manifest <- paste0("modules/screening/", kind, "_manifest.csv")
allowed <- if (kind == "null") 2001:2500 else 1:500
stopifnot(repetition %in% allowed, scenario %in% seq_len(nrow(read.csv(manifest))))
dir.create("results/screening", recursive = TRUE, showWarnings = FALSE)
run_script(
  "modules/screening/source/simulation/run_one_parametric_replication.R",
  c(
    "--root=modules/screening/source", paste0("--manifest=", manifest),
    "--output-root=results/screening", paste0("--run-tag=", kind),
    paste0("--scenario-index=", scenario), paste0("--replication=", repetition)
  )
)
