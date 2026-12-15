# Run after both reproduce.R and reproduce.R fresh. The signs of the
# differences are always fresh minus archived. The comparison leaves both inputs unchanged.
source("scripts/common.R")
library(data.table)
setDTthreads(1L)
out <- "results/comparison"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Verify that we compare the same cells before subtracting any quantities.
pair <- function(filename, keys, values) {
  read_one <- function(folder) {
    path <- file.path("results", folder, filename)
    if (!file.exists(path)) stop("Missing ", path, ". See README.md.")
    d <- fread(path, select = c(keys, values))
    if (anyDuplicated(d, by = keys)) stop("Duplicate rows in ", path)
    d
  }
  archive <- read_one("archive")
  fresh <- read_one("fresh")
  both <- merge(archive, fresh, by = keys, suffixes = c("_archive", "_fresh"))
  if (nrow(both) != nrow(archive) || nrow(both) != nrow(fresh)) {
    stop("Different sets of simulation settings in ", filename)
  }
  both
}

# Eligible sample sizes can change, so report both counts beside each estimate.
risk <- pair("table2_estimates.csv", c("M", "s", "h", "method", "metric"), c("n", "mean", "mcse"))
risk[, change := mean_fresh - mean_archive]
# Scale shifts by the archived Monte Carlo standard error for orientation only.
# The two runs share seeds, so this ratio is not a test statistic.
risk[, change_in_mcse := fifelse(mcse_archive > 0, change / mcse_archive, NA_real_)]
message("Table 2: ", sum(risk$n_archive != risk$n_fresh), " cells changed denominator.")
fwrite(risk, file.path(out, "table2.csv"))
message("Table 2: largest absolute change in a mean")
print(risk[, .(maximum = max(abs(change))), by = metric])

# Compare fitted densities at the same grid points, matching each seed by
# its sample size, association strength and repetition. No new fits here.
read_curves <- function(root) {
  x <- fread(file.path(root, "future/fitted_densities.csv.gz"),
             select = c("a", "n", "replicate", "y", "density"))
  setorder(x, a, n, replicate, y)
  x
}
first <- read_curves("reference_results")
second <- read_curves("results/collected")
stopifnot(nrow(first) == nrow(second), all(first$a == second$a), all(first$n == second$n),
          all(first$replicate == second$replicate), max(abs(first$y - second$y)) < 1e-10)
first[, change := abs(second$density - density)]
curves <- first[, .(maximum = max(change)), by = .(a, n, replicate)]
fwrite(curves, file.path(out, "figure1.csv"))
message("Figure 1: largest absolute change in a density = ", signif(max(curves$maximum), 5))

rates <- pair("figure2_rates.csv", "scenario_id", c("rate", "rejections", "unresolved"))
rates[, change := rate_fresh - rate_archive]
fwrite(rates, file.path(out, "figure2.csv"))
message("Figure 2: largest absolute change in a rejection rate = ", max(abs(rates$change)))
