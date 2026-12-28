# Reproducing the spBJM simulations

This folder accompanies *Flexible semiparametric backward joint model for dynamic prediction with multiple longitudinal variables*. It covers Sections 4.1–4.3. It contains no AASK records. You can reproduce the simulation displays without access to the clinical data.

## Start here

Extract the ZIP and open a terminal in the folder containing this README. Use R 4.2.2 or later. In RStudio you can use the Terminal tab.

```sh
Rscript verify.R
Rscript setup.R
Rscript reproduce.R
```

The first command checks the extracted files using base R. Setup installs missing dependencies under `libraries/shared` using CRAN. Reproduction reads the supplied simulation records, calculates the estimates and draws the figures. It requires no model fits. Open `results/archive` after the message “Finished Table 2 and Figures 1 and 2”.

| Manuscript | Output | What to look for |
|---|---|---|
| §4.1, Table 2 | `table2.csv` and `table2_estimates.csv` | Mean AUC / mean Brier score, plus the count and Monte Carlo standard error for each estimate |
| §4.2, Figure 1 | `figure1_density.pdf` and `figure1_targets.csv` | Two target densities and 100 fitted curves per sample size in each panel |
| §4.3, Figure 2 | `figure2_screening.pdf` and `figure2_rates.csv` | 52 settings, including null rejection rates of 25/500 and 26/500 |

### What the archive run verifies

The starting files contain per-repetition AUC and Brier estimates, eligibility flags, fitted densities and bootstrap p-values. The script recomputes 96 means and Monte Carlo standard errors, checks the rounded Table 2 entries and recalculates screening rejection counts and exact 95% binomial intervals. It recomputes the Figure 1 targets independently by quadrature, checks all 800 stored curves and reports the fit diagnostics by setting in `figure1_diagnostics.csv`.

The archive run does not fit models, decide which fits qualify, score predictions or run bootstraps. To repeat those steps, use the refit commands below.

### Installation notes

Sections 4.1 and 4.2 use the original `splineBJM` 0.1.15 and 0.1.16.9001, respectively. The synthetic example uses `spBJM` 0.1.16.9002. The original `splineBJM` 0.1.16.9002 source is retained for comparison. The bundle also includes JMbayes2 0.6-0 and tdROC 2.0. Setup gives each version its own library. Other dependencies come from your R library or CRAN. Their versions may differ from [the test environment](environment/pilot_versions.csv).

The plots use ggplot2 3.5 or later. If R builds ragg from source on Linux, install the development libraries for FreeType, fontconfig, HarfBuzz, FriBidi, PNG, TIFF, JPEG and WebP. For the archive workflow in a fresh R console, set this folder as the working directory and run `source("verify.R")`, `source("setup.R")` and `source("reproduce.R")` in order.

## Try the current R package

The method and the R package are both named **spBJM**. Run the following commands to install version 0.1.16.9002 locally and fit a small synthetic example.

```sh
Rscript setup.R current
Rscript example.R
```

To use the package interactively from this folder, start a fresh R session and run:

```r
source("scripts/common.R")
use_library("current")
help("sbjm_fit", package = "spBJM")
```

The package source includes tests, function documentation and a worked vignette. Source installations require a C++ toolchain. Full simulations also need Fortran and the development libraries required by the dependencies. Use Rtools on Windows or the command line tools and a compatible Fortran installation on macOS.

## Generate new data and refit models

To install just one study, use `Rscript setup.R historical` for risk prediction, `Rscript setup.R full_support` for biomarker prediction or `Rscript setup.R screening` for the screening study. The commands below install all three.

Each command below runs one full-size job. Even one bootstrap or multivariate fit can take minutes or hours. The screening study has its own implementation.

```sh
Rscript setup.R all
Rscript refit.R risk 1
Rscript refit.R future 1
Rscript refit.R screening 1
```

Job numbers are one-based. A second number selects the last job, inclusive. For example, `Rscript refit.R risk 1 4` runs all four methods on the first one-marker cohort. The same commands resume from the saved records. Use a fresh extraction if you change the model or simulation code.

| Study | Job numbers | How to identify a job |
|---|---|---|
| risk | 1–800 | 1–400 use one marker, 401–800 use five. Each block of four uses lmCox, spBJM, slBJM and SJM in that order. |
| future | 1–800 | Row of `reference_results/future/jobs.csv`, excluding the header |
| screening | 1–26,000 | First 1,000 jobs cover the two null settings. The next 25,000 follow `modules/screening/power_manifest.csv` in blocks of 500. |

### Full rerun

These commands perform **27,600 jobs**. Plan for a computing cluster. The serial commands also work for resuming unfinished jobs. For parallel work, assign disjoint ranges to workers, keeping each four-method risk block together. Run setup once before starting workers. Allocate three cores for each SJM fit. Run each job number once at a time.

```sh
Rscript refit.R risk all
Rscript refit.R future all
Rscript refit.R screening all
Rscript collect.R all
Rscript reproduce.R fresh
Rscript compare.R
```

Run the archive workflow before using `compare.R`. It writes side-by-side comparisons of the risk estimates, fitted curves and screening rates to `results/comparison`. See [tested results and limits](validation/README.md) for the pilot refits.

The collector checks for every scheduled job. A missing file stops collection. A recorded fit failure is retained in the diagnostics. A missing density stops Figure 1 collection after the diagnostic file is written. To collect one study separately, use e.g. `Rscript collect.R risk`. New results go to `results/collected` and `results/fresh`, separate from the archived results. Random seeds are fixed, but R versions, numerical libraries and optimization can affect the refits. See [Simulation guide](GUIDE.md) for eligibility rules, seeds and code locations.

For example, the following shell commands run one block in a 200-task LSF array. Each task owns a distinct training/test cohort file. Use the same working directory on all workers. Run setup before submitting the array.

```sh
first=$(( (LSB_JOBINDEX - 1) * 4 + 1 ))
Rscript refit.R risk "$first" "$((first + 3))"
```

Each checkpoint records the fitting environment in its `software` field. The file `session.txt` records the session that generated the table and plots. When a fresh run finishes, use `compare.R` to assess numerical agreement. A successful run alone establishes that the required results were present.
