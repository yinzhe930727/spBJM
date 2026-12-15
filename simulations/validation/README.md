# Validation on 14 December 2026

We ran the checks below on macOS arm64, using R 4.3.3. The original risk jobs ran on Linux with R 4.3.1. See the two files in `environment/` for the package versions used on each system. The local installation used R's bundled Fortran runtime to link JMbayes2, along with previously installed dependencies. A clean installation of every third-party dependency from CRAN was not tested.

## Package

The source of splineBJM 0.1.16.9002 comes from the spBJM repository at commit `42cd4b695945e506feb2eabde294138e0b8cf7ca`. We built it with its vignette and ran `R CMD check --no-manual` with `NOT_CRAN=true`. The check returned OK, including 1,258 test assertions with zero failures, warnings or skips. The synthetic example also returned three finite probabilities and passed the package's numerical checks. See [package-check.txt](package-check.txt).

## Reproduction from the archive

- Table 2. All 96 means and their Monte Carlo standard errors matched the numerical summary within 1e-12. All counts agreed. The 48 printed AUC / Brier score pairs matched exactly at three decimals.
- Figure 1. All 800 fitted densities had 1,201 ordered grid points. The maximum absolute difference between the eight recomputed target densities and their archived counterparts was below 1.4e-12. The archive route uses stored fitted curves. The prediction refinement flags passed for all 800 curves. The broader package qualification flag passed for 683.
- Figure 2. All 52 rejection counts and the exact binomial interval endpoints agreed with the archived summary within 1e-12. The null counts were 25 and 26 out of 500 under standard and heavy censoring.
- The two figures were inspected visually. The full collection path was tested separately by reshaping the archived simulation results into the expected job file formats. The resulting table, target density and screening rate CSVs matched those from the archive route. This tests data handling without refitting all of the models. An incomplete set of risk jobs correctly stopped collection.

## Independent pilot refits

| Job | Result |
|---|---|
| Risk 1, one-marker landmark Cox | Maximum absolute difference across 12 AUC and Brier estimates was 0.00546. |
| Risk 2, one-marker spBJM | Maximum absolute difference was 0.00222. |
| Risk 5, one-marker landmark Cox, second cohort | Maximum absolute difference was 0.01102. |
| Risk 401, five-marker landmark Cox | Maximum absolute difference was 0.01386. |
| Future 1, n = 500 and a = 0 | The fitted year-6 density matched within 5e-16. EM, smoothing and integration checks passed. The overall package qualification flag was false. The minimum reciprocal condition number was about 0.0001014. All returned curves are included in the figure. |
| Screening 1, standard null | The conditional-expectation test gave p = 0.835, matching the archive with 199 valid bootstrap refits. |
| Screening 1001, mild combined alternative | The same test gave p = 0.625, matching the archive with 199 valid bootstrap refits. |

See [pilot_risk.csv](pilot_risk.csv) for every checked risk estimate. The simulation seeds are fixed, but the pilot risk estimates differed across environments. The reason for the differences has not been isolated. For example, the generator uses an eigendecomposition in MASS::mvrnorm, and numerical libraries can differ between systems. Use the archived records to reproduce the reported numbers.

The 27,600-job study was not repeated. We did not run full-budget slBJM or JMbayes2 simulations for this release. No AASK records or clinical analysis outputs are needed to run these scripts.

## Distribution checks

The archive workflow and current-package example were tested after extraction to a folder with spaces in its name. Three local socket workers each resolved JMbayes2 0.6-0, tdROC 2.0 and splineBJM 0.1.15 under the historical configuration. The pilot checks covered restarting saved jobs. The screening worker now also records its software environment when it writes the checkpoint. This metadata addition was made after the two bootstrap runs.
