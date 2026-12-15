# Generate new data and fit exactly the jobs requested. Using an inclusive
# index range makes a small pilot and a cluster array use the same code.
# Examples: Rscript refit.R risk 1 4    or    Rscript refit.R future 1
source("scripts/common.R")
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Use Rscript refit.R {risk|future|screening} first [last]",
  "or Rscript refit.R {risk|future|screening} all"
)
limits <- c(risk = 800L, future = 800L, screening = 26000L)
if (!length(args) %in% 2:3 || !args[1] %in% names(limits)) stop(usage)
study <- args[1]
limit <- limits[[study]]
if (length(args) == 2 && args[2] == "all") {
  jobs <- seq_len(limit)
} else {
  if (!all(grepl("^[0-9]+$", args[-1]))) stop(usage)
  bounds <- as.numeric(args[-1])
  if (any(bounds < 1 | bounds > limit) || any(diff(bounds) < 0)) stop(usage)
  jobs <- seq.int(bounds[1], tail(bounds, 1))
}

# For Figure 1 the job list fixes the seed at each sample size and repetition.
# Each sample size and repetition shares one seed across all four strengths.
if (study == "future") {
  run_script("modules/future/scripts/freeze_protocol.R")
}
methods <- c("landmark_cox", "splineBJM", "SLBJM", "JMbayes2")
for (i in jobs) {
  message(study, " job ", i, " of ", limit)
  if (study == "risk") {
    # Four methods share each training/test cohort. The first 400 jobs use M=1.
    M <- if (i <= 400) 1 else 5
    repetition <- ((i - 1) %% 400) %/% 4 + 1
    method <- methods[(i - 1) %% 4 + 1]
    run_script("modules/risk/run.R", c(M, repetition, method))
  } else if (study == "future") {
    run_script("modules/future/scripts/worker.R", i)
  } else {
    # Each scenario has 500 datasets. Null settings use indices 2001-2500 (see GUIDE.md).
    is_null <- i <= 1000
    kind <- if (is_null) "null" else "power"
    index <- if (is_null) i else i - 1000
    scenario <- (index - 1) %/% 500 + 1
    repetition <- (index - 1) %% 500 + 1
    if (is_null) repetition <- repetition + 2000
    run_script("modules/screening/run.R", c(kind, scenario, repetition))
  }
}
