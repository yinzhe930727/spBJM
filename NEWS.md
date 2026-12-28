# spBJM 0.1.16.9002

* The package name is now `spBJM`, for semiparametric backward joint models.
  Load it with `library(spBJM)`. Function names, model objects, and numerical
  methods are unchanged. The simulation studies still use the original
  package versions listed in `PROVENANCE.md`.

# splineBJM 0.1.16.9002

- Add `sbjm_predict_states()` for event risk and event-free ranges of any
  fitted continuous marker, with marker-specific cutoffs and scales.
- Add `as.data.frame()` and `plot()` methods for inspecting the probabilities
  and displaying individual landmark predictions.

# splineBJM 0.1.16.9000

- Add explicit full-support `lts = FALSE` estimation with fitted Weibull survival,
  analytic linear spline continuation, and no LTS coefficient block.
- Preserve the default Cox/two-part LTS fit and old saved-object prediction.
- Add no-LTS event and future-biomarker prediction, extrapolation diagnostics,
  quadrature qualification, and conservative predictive-moment checks.
- Retain the compiled batch engine, covariance families, and RI/RIS designs.
- This development release does not restart or validate an inferential campaign.

# splineBJM 0.1.15

- Add sbjm_predict_biomarker() for pointwise future-survivor-conditioned
  biomarker densities, using all marker history through the landmark.
  Reusable mixtures support means, medians, numerical modes, quantiles and
  density/CDF tables; distinguish noisy measurement and latent-process targets.
- Support identity/log/log1p response-scale summaries with the correct density
  transformation. Retain model-scale output for other preprocessing transforms.
- Share the Gaussian prediction kernel with event-risk prediction; preserve
  its covariance families, variance trends and separate tail specification.
- Fix output labels for fits with no baseline covariates. This does not change
  numerical fitting or screening.

# splineBJM 0.1.14

- Add direct raw-data inputs to sbjm_test_marker(): target, ID, measurement
  time, follow-up time, event indicator, layout and preparation settings.
  Raw inputs reuse sbjm_prepare(); prepared multi-marker inputs accept target
  while retaining their existing preprocessing. One-marker calls are unchanged.
- Preserve CE/CCA statistics, lme4 fits and bootstrap calibration. Event status
  remains 1 for an event and 0 for censoring.

# splineBJM 0.1.13

- Failed same-data bootstrap retries are now marked in the attempt ledger;
  incomplete-result printing reports actual accepted draws and unevaluable status.

- The public CE/CCA hypothesis test now uses lme4 ML for the observed and all
  bootstrap null fits, with tight controls and no custom LMM optimization or
  refinement. CE remains the default; CCA is optional.
- Replace bootstrap_lme4_control/bootstrap_score_tol with lme4_control/score_tol;
  both now apply to observed and bootstrap fits. Remove maxit, bootstrap_engine,
  bootstrap_refine and trim from screening calls. lme4 is now a required import.
- Retain the analytic score/information, full-refit parametric bootstrap,
  qualification and attempt-specific RNG ledger. Remove unused penalized,
  likelihood-ratio and weighted-chi-square test implementations and the
  uncalibrated secondary maxLM output. Joint-model fitting/prediction is unchanged.

# splineBJM 0.1.12

- Cache and contract the log-linear random-effect variance objective by marker
  pair, and provide its analytic slope gradient for RI and RIS models.
- Retain the original full-objective acceptance check, bounds, residual
  updates, EM/HFS stopping rules and qualification diagnostics.
- Add objective, gradient, cache and zero-score regression checks.

# splineBJM 0.1.10

- Remove unused information calculations from screening likelihood evaluations
  and reuse identical matrix products without changing arithmetic order.
- Initialize fixed bootstrap inputs once per owned worker and dispatch only
  attempt IDs; return only the statistics and diagnostics used by the parent.
- Preserve full null refitting, RNG streams, qualification, retries, acceptance
  order, and bootstrap calibration; verify socket-worker parity as well as forks.

# splineBJM 0.1.9

- Reuse transformed normal equations within each frozen HFS update, preserving
  lambda-dependent factorizations, posterior refreshes and stopping rules.
- Avoid computing unused finite and tail means during mean-only batch passes;
  preserve the original node-wise accumulation order.
- Preserve exact zero survival probability in prediction instead of assigning
  artificial positive mass to impossible components.
- Add batch-oracle and zero-support prediction regression coverage, and document
  optimized production builds separately from development builds.

# splineBJM 0.1.8

- Added within-marker parallel parametric bootstrapping to `sbjm_test_marker()`
  through `workers`, with attempt-specific RNG streams and deterministic
  acceptance order across worker counts.
- Added an explicit observed-event CCA option through `analysis = "event"`;
  the default `analysis = "full"` retains CE-CvM.
- Added optional bootstrap progress and saved RNG/qualification diagnostics.
  Stop unresolved when the accepted-draw target is impossible within the
  attempt budget; preserve the existing statistic and same-dataset retries.

# splineBJM 0.1.7

- Added a full-grid Cramer--von Mises statistic for jointly stacked
  Gaussian-LMM scores and a conditional-expected-process extension for
  censored event times.
- Made one post-jump process value and the full Stieltjes mass mandatory at
  each distinct event time, including grouped failures and a terminal atom.
- Calibrated the null law only by a conditional Gaussian parametric bootstrap:
  the longitudinal null is refitted in every draw, while the realized design
  and fitted event-order probabilities are held fixed.
- Preserved the sealed simulation statistic based on raw fitted ML scores after
  expected-information score refinement and a strict score-root gate.
- Labeled the reported p-value as an approximate plug-in conditional
  parametric-bootstrap result and exposed refit failures and Monte Carlo
  uncertainty separately.
- Added mean/covariance decomposition and descriptive `sqrt(Q_n / n)` and
  `Q_n / n` magnitudes. The test estimates no event-time spline or smoothing
  parameter.

# splineBJM 0.1.6

- Added a secondary conditional plug-in weighted-chi-square reference for the
  marker constancy statistic, using subject-level expected Fisher information,
  parameter-estimation correction, PSD low-rank assembly, and independent
  Davies and Imhof tail calculations.
- Added subject-information leverage diagnostics and richer visit-design
  summaries while retaining the refitted conditional parametric bootstrap as
  the primary calibration.
- Analytical tails below Davies/Imhof numerical resolution are labeled
  explicitly and are never reported as exact zero probabilities.

# splineBJM 0.1.5

- Replaced the public marker-screening interface with a main-model-only
  cumulative score instability test that requires no event-time spline or
  smoothing parameter.
- Added full-sample survival-imputed and observed-event analyses, a proper
  terminal event-time atom, conditional refitted parametric-bootstrap
  calibration, and integrated score-drift effect magnitudes.
- Added log-Cholesky RIS fitting, exact Woodbury likelihood algebra,
  deterministic bootstrap retries, and strict boundary and conditioning gates.

# splineBJM 0.1.4

- Added the prespecified one-sided Clopper--Pearson upper bound for bootstrap
  tail-probability precision and an optional frozen spline boundary for
  sensitivity analyses.

# splineBJM 0.1.3

- Added a main-model-only, EM-based one-marker omnibus test with conditional
  refitted parametric-bootstrap calibration.
- Added observed-data and joint-data KL separation in nats per subject,
  including Monte Carlo error and the joint Gaussian mean/covariance split.

# splineBJM 0.1.2

- Added pooled or marker-specific smoothing for both fixed and HFS fits.
- Added a marker-by-three lambda interface and `lambda_by_marker` diagnostics.
- Required continuous baseline covariates to be standardized from training
  subjects before data preparation; binary and factor covariates are exempt.
# splineBJM 0.1.11

- Adds explicit bootstrap engine, refinement and score-tolerance controls while
  retaining the original strict defaults and strict observed fit.
- Offers an optional lme4 ML refit engine with one reusable model template per
  worker, common score/information qualification and same-data package retries.
- Records the selected numerical regime and package controls in saved settings.
