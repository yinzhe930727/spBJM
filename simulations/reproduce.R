# From the extracted folder, run Rscript setup.R once, then Rscript reproduce.R.
# The default reads simulation records and never fits a model.
source("scripts/common.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1 || (length(args) && !args[1] %in% c("archive", "fresh"))) {
  stop("Use Rscript reproduce.R [archive|fresh]. To refit, see README.md.")
}
archived <- !length(args) || args[1] == "archive"
input <- if (archived) "reference_results" else "results/collected"
dest <- if (archived) "results/archive" else "results/fresh"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("data.table", quietly = TRUE)) stop("Run Rscript setup.R first.")
library(data.table)
setDTthreads(1L)
source("scripts/table2.R")
source("scripts/figure1.R")
source("scripts/screening.R")
source("scripts/figure_style.R")
source("scripts/figure2.R")

read_result <- function(name) {
  path <- file.path(input, name)
  if (!file.exists(path)) stop("Missing ", path, ". See README.md for collection steps.")
  fread(path)
}
message("Input: ", input, "   Output: ", dest)
message("Section 4.1 | Mean AUC / Brier score")
risk_table(read_result("risk/prediction_metrics.csv"), dest, archived)
message("Section 4.2 | Computing target densities and plotting 800 fits")
biomarker_figure(read_result("future/fitted_densities.csv.gz"), dest)

# A stable prediction integral and a qualified fit are distinct diagnostics.
# Neither flag is used to select the curves shown in Figure 1.
diagnostics <- read_result("future/diagnostics.csv")
jobs <- fread("reference_results/future/jobs.csv")
key <- c("a", "n", "replicate", "seed")
stopifnot(nrow(diagnostics) == 800, !anyDuplicated(diagnostics, by = key),
          nrow(merge(diagnostics, jobs, by = key)) == 800)
quality <- diagnostics[, .(fits = .N, qualified = sum(qualified %in% TRUE),
                           stable = sum(prediction_stable %in% TRUE)), keyby = .(a, n)]
print(quality)
fwrite(quality, file.path(dest, "figure1_diagnostics.csv"))
message("Section 4.3 | Recalculating size and power for 52 settings")
tests <- rbindlist(list(
  read_result("screening/null_replications.csv.gz"),
  read_result("screening/power_replications.csv.gz")
))
rates <- screening_rates(tests, dest, archived)
screening_figure(rates, dest)
writeLines(c(paste("Input:", input), capture.output(sessionInfo())), file.path(dest, "session.txt"))
message("Finished Table 2 and Figures 1 and 2 in ", dest)
