# Simulation guide

## 4.1 Dynamic event risk

The script `modules/risk/run.R` generates a common training set of 2,000 and test set of 1,000 per repetition. Each one-marker cohort is the first marker of the corresponding five-marker cohort. The code uses K for the manuscript's M. Seeds are set in `r38_seed()` in `modules/risk/source/R/prediction_dgp.R`. The numeric prefixes identify historical functions retained to preserve the study implementation. The adapter in `modules/risk/adapters.R` replaces the original generator’s x2 coefficient 2g(u) for marker 1 with 3.608 + 2.392u. It applies the same change to the true mean and response and removes latent variables before fitting.

The risk comparison uses splineBJM 0.1.15, the supplied Shen–Li simple linear BJM implementation, JMbayes2 0.6-0 and landmark Cox regression. Predictions are evaluated with tdROC 2.0 at landmarks 3 and 5 and horizons 1, 2 and 3. Table 1 in the current manuscript describes the estimation algorithm. The simulation comparison is Table 2.

| Fits used out of 100 | spBJM | slBJM | SJM | lmCox |
|---|---:|---:|---:|---:|
| One marker | 100 | 59 | 100 | 100 |
| Five markers | 100 | 59 | 95 | 100 |

Table 2 averages the eligible results for each method separately. The four methods can therefore contribute different repetitions. The Monte Carlo standard error is the sample standard deviation of the eligible estimates divided by the square root of their count.

- **spBJM.** The original checks require a converged fit, no variance trend at the boundary, no fallback to an eigensolver and no excessive numerical stabilization. The smoothing update must converge or satisfy the checked stopping rules in `prediction_package_workflow.R` for the outer iteration limit or no accepted update. The driver also checks preprocessing, prediction validity and finite metrics. The stricter reciprocal condition number threshold of 2⁻¹³ and the package's qualification flag are recorded separately.
- **slBJM.** The study retained usable predictions after at most 200 iterations. Only 5 of 59 retained one-marker fits and 0 of 59 five-marker fits passed the full convergence and qualification checks. The remaining predictions are included in the reported means.
- **SJM and lmCox.** The original code uses each method’s qualification flag. Five of the 100 five-marker SJM fits failed the study’s qualification checks.

See `reference_results/risk/prediction_records.csv` for per-fit statuses and `modules/risk/source/R/four_method_workflow.R` for the fitting controls. In the archive, the method labels splineBJM, SLBJM, JMbayes2 and landmark_cox correspond to spBJM, slBJM, SJM and lmCox.

## 4.2 Future biomarker prediction

The marker history runs through year 2. At year 6 the future-survivor target conditions on survival through 6. The landmark comparison conditions on survival through 2 and extrapolates measurements for earlier events. In `scripts/figure1.R` the only change to the integral is its lower endpoint.

Section 4.2 uses splineBJM 0.1.16.9001, the full event-time support, a fitted Weibull survival model, nine cubic basis functions and linear continuation. See `modules/future/scripts/core.R`. The same seed is reused across the four association strengths for each sample size and repetition. Quadrature starts with 256 nodes and may increase to 512 or 1,024. Every returned density is shown, regardless of the numerical qualification flag. All 800 archived predictions passed the numerical integration refinement check. Of these, 683 passed the broader model qualification criteria. An unqualified fit can still have a stable prediction integral. The per-fit flags are in `reference_results/future/diagnostics.csv`. After refitting, inspect `results/collected/future/diagnostics.csv`.

## 4.3 Screening

Each row of the null or power manifest specifies one setting. The standalone code in `modules/screening/source/R` generates a cohort and refits the null model in each of 199 valid parametric bootstrap samples, allowing up to 219 attempts. The September 1 validation report identifies 2001–2500 as the completed block of 500 replications per null setting. The larger requested count in the original manifest is not the denominator in Figure 2. Keeping those indices reproduces the archived seeds. The report gives no further reason for that starting index. The alternatives use 1–500. The generator and bootstrap seeds are recorded in the archived replication files.

At each event-time threshold, the test orders the scores using an indicator of whether the event has occurred by then. When censoring hides this indicator, the test substitutes its estimated conditional probability given the survival record and baseline covariates. The worker also computes a complete-case comparison. Use the rows with analysis equal to “full” for Figure 2. A valid test rejects when p ≤ 0.05. The denominator stays at 500 even when a test fails. The archive contains 12 unresolved tests. See the unresolved column in `figure2_rates.csv`. The moderate settings at n = 200 appear in both panels B and C.

## Where the files go

- Risk cohorts and fits are in `results/risk/`.
- Biomarker job settings and checkpoints are in `modules/future/protocol.rds` and `modules/future/results/`.
- Screening checkpoints are in `results/screening/`.
- `scripts/table2.R`, `scripts/figure1.R` and `scripts/screening.R` perform the numerical summaries. `scripts/figure2.R` plots the screening rates.
- `packages/` contains source distributions. Each version uses its own library. Current and archived versions must run in separate R sessions.
