# spBJM / splineBJM

`splineBJM` is a pre-release R package for spline backward joint models and
dynamic event-risk prediction from multivariate longitudinal biomarkers.

The user-facing workflow includes:

1. `sbjm_prepare()` converts one training data set and learns its preprocessing
   recipe.
2. `sbjm_fit()` fits a chosen model specification.
3. `predict()` applies the saved recipe and produces risks at one or more
   landmark/horizon combinations.
4. `sbjm_evaluate()` returns time-dependent AUC and Brier score.
5. `sbjm_test_marker()` screens a selected biomarker using CE/CCA bootstrap tests.
6. `sbjm_predict_biomarker()` predicts a future biomarker density conditional on
   remaining event-free through the future time.
7. `sbjm_predict_states()` combines event risk with the probabilities of remaining
   event-free in user-defined biomarker ranges.

Data splitting is deliberately outside the package so that cross-validation
and external validation relearn preprocessing correctly within each training
sample.

## Installation

The GitHub repository is named `spBJM`; the R package and namespace remain
`splineBJM`. This repository is private during manuscript preparation, with
public access planned after publication. Installation from GitHub currently
requires repository access.

```r
install.packages("remotes")
remotes::install_github("yinzhe930727/spBJM", build_vignettes = FALSE)
library(splineBJM)
```

For a local checkout, run `R CMD INSTALL .` from the repository directory after
installing the dependencies listed in `DESCRIPTION`. Compilation requires R
>= 4.2, Rcpp, RcppEigen, and a working C++ toolchain (Rtools on Windows or the
command-line developer tools on macOS). To build the HTML vignette, also install
knitr, rmarkdown, and Pandoc.

The package uses synthetic fixtures in its tests and contains no AASK patient
data, fitted patient objects, or individual-level prediction results. See
[PROVENANCE.md](PROVENANCE.md) for the source snapshot and manuscript version
information. The existing GPL (>= 3) package license is retained.

## Reproduce the manuscript simulations

From a clone or an extracted GitHub ZIP, run the following commands in a
terminal at the repository root. You need R 4.2.2 or later.

```sh
cd simulations
Rscript verify.R
Rscript setup.R
Rscript reproduce.R
```

Open `simulations/results/archive/` from the repository root to find Table 2
and Figures 1 and 2. This quick run uses the archived simulation records.
The [simulation guide](simulations/README.md) also explains how to regenerate
the synthetic cohorts, refit each model and compare the results. The
[validation report](simulations/validation/README.md) describes the pilot runs
and numerical differences.

The scripts use the package versions from the original studies. The
[current source archive](simulations/packages/splineBJM_0.1.16.9002.tar.gz)
is included for the [synthetic example](simulations/example.R).
The simulations are separate from the R package installation. No AASK
records or fitted clinical models are included.

## Optional LTS component (0.1.16.9001 development version)

The fast native engine supports both modes. Existing calls keep the separate
LTS component and Cox survival model; use this default for AASK:

```r
with_lts <- sbjm_fit(train, tau = 12)  # lts = TRUE
```

A single longitudinal model over the full event-time support is opt-in:

```r
without_lts <- sbjm_fit(
  train, lts = FALSE, tau = NULL, survival_model = "weibull",
  quad_order = 64L
)
without_lts$fit$quadrature
without_lts$fit$qualified
risk <- predict(without_lts, newdata = test, landmark = 3,
                horizon = c(0, 1, 2, 3), quad_order = 128L)
risk$panels[[1]]$integration
```

Without LTS, the survival distribution is estimated by Weibull regression from
observed records, and the existing penalized spline curves continue linearly
beyond their boundary. The default boundary is zero to maximum observed
follow-up, independent of quadrature order. This mode removes the free LTS
coefficient block and integrates censored event times to infinity. It relies
on survival-tail and longitudinal extrapolation assumptions. It does not imply
that a cubic DGP remains correctly specified outside the spline boundary.

`quad_order` replaces `n_int`/prediction `step` only in the new mode. Exact event
times are retained even beyond the old threshold. An automatic Q-versus-2Q
comparison records accuracy separately from optimizer convergence; failed
accuracy checks prevent numerical qualification. Refinement agreement is not
an error guarantee for a narrow posterior peak. Increase order explicitly and
use independent integration checks before an inferential campaign.

Subject bootstrap must resample whole subjects, give duplicates new IDs, and
repeat covariate standardization, `sbjm_prepare()`, Weibull fitting, boundary
construction, and longitudinal fitting. No-LTS support weights are conditional;
`support$log_mass` preserves the censoring survival factor. `fit$loglik_joint`
adds all survival constants exactly once. No variance-component coverage claim
or fixed-effect coverage guarantee is made by this implementation.

Future biomarker densities use the same model and condition on survival to the
future time. Their diagnostics concern conditioning integrals; verify density
and summary refinement separately. A conservative tail-moment check returns
`NA` for uncertified means, rather than treating a finite quadrature sum as proof
that the underlying moment exists.

## Minimal own-data workflow

```r
library(splineBJM)

# Split subjects before preprocessing.
train_id <- sample(unique(raw$id), 0.7 * length(unique(raw$id)))
train_raw <- raw[raw$id %in% train_id, ]
test_raw  <- raw[!raw$id %in% train_id, ]

# Standardize continuous baseline covariates from training subjects only.
train_subject <- train_raw[!duplicated(train_raw$id), ]
age_center <- mean(train_subject$age)
age_scale <- sd(train_subject$age)
train_raw$age_z <- (train_raw$age - age_center) / age_scale
test_raw$age_z <- (test_raw$age - age_center) / age_scale

train <- sbjm_prepare(
  train_raw,
  id = "id",
  time = "visit_time",
  event_time = "follow_up",
  event = "event",
  marker = "biomarker",
  value = "value",
  markers = c("egfr", "albumin", "upcr"),
  baseline = ~ age_z + sex + treatment,
  transform = c(upcr = "log")
)

fit <- sbjm_fit(
  train,
  tau = 12,
  random = "RI",
  covariance = "HCS",
  sharing = "shared",
  covariance_time = "log-linear"
)

prediction <- predict(
  fit,
  newdata = test_raw,
  landmark = c(3, 6),
  horizon = c(1, 2, 3)
)

# tdROC is the default and supplies both AUC and Brier score.
performance <- sbjm_evaluate(prediction)

# Optional alternatives:
performance_ipcw <- sbjm_evaluate(prediction, backend = "ipcw")
performance_timeROC <- sbjm_evaluate(prediction, backend = "timeROC")
```

For wide biomarker data, set `format = "wide"` and pass the marker column names
through `markers`. Follow-up times must be positive. Measurement times need only
be finite and may be negative, which supports pre-origin visits. Each
subject/time/marker key must be unique.

Baseline formulas deliberately support only column names, interactions, and
intercept controls. Continuous baseline covariates must be standardized to
training-subject mean zero and sample standard deviation one before
`sbjm_prepare()`; binary and factor covariates remain on their natural coding.
Apply the saved training centers and scales to `newdata`. Marker transformations
and standardization are learned by `sbjm_prepare()` and replayed unchanged.

## Predict event risk and biomarker ranges

For a model fitted with eGFR and log-transformed UPCR (named `ratio`), the
following call uses five eGFR boundaries and three log(UPCR) boundaries.
Each marker's prediction uses the available history of all fitted markers.

```r
states <- sbjm_predict_states(
  fit, newdata = patient_data, landmark = c(3, 6), horizon = seq(0.1, 3, 0.1),
  cutoffs = list(eGFR = c(15, 30, 45, 60, 90), ratio = c(-1, 0, 1)),
  scale = c(eGFR = "response", ratio = "transformed")
)
as.data.frame(states)
plot(states)  # patient_data contains one subject
```

At each prediction time, the event probability and the event-free range
probabilities sum to one separately for each marker. Supply any number of
strictly increasing boundaries per marker. An empty vector gives one
event-free band. With cutoffs omitted, the function uses training-measurement
quartiles for each selected marker and selects all fitted markers by default.
When predicting multiple subjects, select one with `plot(states, subject_id = ...)`.

## Production builds

Use an installed source package for production fitting:

```r
install.packages("splineBJM_0.1.16.9002.tar.gz", repos = NULL, type = "source")
library(splineBJM)
```

Development loading through `pkgload::load_all()` can compile without compiler
optimization. When developing from source, use
`options(pkg.build_extra_flags = FALSE)` before loading. Rebuild an existing
debug binary once with `pkgbuild::compile_dll("splineBJM", force = TRUE)` after
setting that option. Setting the option alone does not replace a cached binary.
These build settings do not change the statistical model or its diagnostics.
See the [pkgbuild compilation documentation](https://pkgbuild.r-lib.org/reference/compile_dll.html).

## Smoothing scope

The default `smoothing_scope = "pooled"` estimates three smoothing parameters:
one each for intercept, measurement-time, and baseline coefficient curves.
`smoothing_scope = "marker"` instead uses three parameters per outcome. The
baseline parameter for a marker remains common across its standardized baseline
covariates.

```r
lambda_start <- matrix(
  10,
  nrow = length(train$markers), ncol = 3,
  dimnames = list(train$markers, c("intercept", "time", "baseline"))
)

fit_marker_hfs <- sbjm_fit(
  train, tau = 12,
  smoothing_scope = "marker",
  lambda = lambda_start,
  smoothing = "hfs"
)

# Set smoothing = "fixed" to hold all 3K supplied values fixed.
fit_marker_hfs$fit$lambda_by_marker
```

A common three-value vector can initialize all markers equally. Alternatively,
a marker-by-3 matrix can contain estimates from separate univariate fits. Under
HFS these are starting values and are updated jointly; under fixed smoothing
they remain plug-in values.

## Main-model biomarker screening

The observed null and every bootstrap null use **lme4 maximum likelihood**
with tight controls and no custom LMM optimization or refinement. CE is the
default (`analysis = "full"`); use `analysis = "event"` for CCA.

Select a target marker directly from raw data, then test whether its mean,
random-effect variance, or residual variance depends on event time:

```r
screen <- sbjm_test_marker(
  train_raw, target = "egfr", format = "long",
  id = "id", time = "visit_time", event_time = "follow_up", event = "event",
  marker = "biomarker", value = "value",
  baseline = ~ age_z + sex + treatment,
  random = "RIS", B = 999
)

screen$test       # omnibus statistic and parametric-bootstrap p-value
screen$effect     # overall, mean, and covariance score-drift magnitudes
screen$bootstrap  # component p-values and Monte Carlo intervals
```

For raw wide data (the default), `target` names the biomarker column; for long
data it identifies a value in the `marker` column. `event` names a column coded
1 for an event and 0 for censoring. Optional `transform` and `standardize`
arguments are passed to `sbjm_prepare()`. Preparation uses the supplied cohort
before `analysis = "event"` selects event subjects; subset raw records first
if event-only preprocessing is intended.

Existing `sbjm_test_marker(one_marker, B = 999)` calls remain supported. Use
`sbjm_test_marker(prepared_multi, target = "egfr", B = 999)` to select from a
prepared multi-marker object; its mappings and preprocessing are retained and
cannot be overridden in the test call. Every subject must have usable target
observations, as in one-marker preparation. Workers still parallelize bootstrap
replicates within the selected marker. Reported fit/bootstrap timings exclude
data preparation.

This is a **main-model-only** constancy test: it estimates no LTS model,
event-time spline, or smoothing parameter. Under the null, one constant
Gaussian linear mixed model describes the marker conditional on the realized
baseline, visit, survival, and censoring information. The omnibus
Cramer--von Mises statistic measures instability in its fixed-mean and
covariance scores along event time. The full grid uses one right-continuous
post-jump value and the complete aggregated Stieltjes mass at every distinct
event time; subjects are never ordered within a tie. Censored subjects enter
through conditional event-time probabilities from a Cox working model. The
unresolved tail mass is retained at infinity and finite masses are not
renormalized.

The null law is estimated only by a **conditional full-refit parametric
bootstrap**. Each draw simulates new Gaussian random effects and residuals under
the fitted constant null and refits every longitudinal null parameter.
Baseline covariates, visits, survival/censoring data, the Cox model, and the
conditional event-order probabilities remain fixed. The plus-one p-value is an
approximate plug-in conditional parametric-bootstrap p-value, not an exact
finite-sample test. The Clopper--Pearson interval reports Monte Carlo
uncertainty only. Failed refits are retried on the same simulated data; if
discarding bootstrap data is non-negligible, the sampled reference law is also
conditional on numerical qualification. The default `B = 199` is suitable for
development; use more draws when a final result is near a decision threshold.

The mean and covariance component p-values are calibrated under the fully
constant null. They are descriptive decompositions of the omnibus test, not
tests of a partial null that permits the other component to vary freely.

`sqrt(Q_n / n)` and `Q_n / n` are descriptive model-departure magnitudes. They
are not standardized clinical effects, prediction gains, causal effects, or KL
divergences. Even within one dataset, their values across biomarkers depend on
marker-specific visit designs, eligibility, noise, and information. See
[`MARKER_CONSTANCY_TEST.md`](MARKER_CONSTANCY_TEST.md) for the estimand,
derivation, assumptions, and the boundary between direct literature support and
the project-specific censored-data extension.

## Future biomarker prediction

```r
future <- sbjm_predict_biomarker(
  fit, newdata = test_raw, landmark = 4, horizon = c(1, 2, 3),
  markers = "egfr"
)
summary(future, type = "mean")
summary(future, type = "mode")
summary(future, type = "quantile", probs = c(.1, .5, .9))
as.data.frame(future, values = seq(0, 120, by = .5))  # Density and CDF
```

The target is `p(Y(t) | history through s, baseline, T > t)`, for `t = s + horizon`.
This implements the future-survival-conditioned density in Li et al. (2026),
equation (3), for the fitted spline BJM:
https://doi.org/10.1007/s10985-026-09725-x.

All fitted markers contribute their histories, even when `markers` selects one
output. Each component uses Gaussian conditioning; event-time weights retain
only events after the future time and the pooled tail, then renormalize.
Forecasts are pointwise marginal densities, not a joint future trajectory law.
The default includes future measurement noise; `target = "latent"` excludes it
on the model scale. Predictive intervals do not include parameter uncertainty.

Original-scale output supports identity/log/log1p preprocessing, undoing
standardization and applying the density Jacobian. In particular, the original
mean is not obtained by exponentiating the log mean. Use `scale = "model"` for
other transformations. Mode searches are numerical and modes may be nonunique.
The default density table spans the 0.001--0.999 quantiles; its finite grid is
not the entire support. The underlying mixture retains its full support.

`conditioning = "landmark"` is an explicit extrapolation comparator that mixes
over events after the landmark, including those before the forecast time. For
biomarkers unavailable after an event, those post-event values are model-defined
extensions, not observed or causally identified outcomes. Compare the two
conditioning choices on identical future survivors and under the same fitted
model. Mean predictions are evaluated with squared loss; density forecasts
can be evaluated with log scores.

## Covariance-time specification

`covariance_time = "constant"` fixes both random-effect and residual variance
components over event time. `covariance_time = "log-linear"` fits both

```text
D(Ttilde)           = blockdiag_m{exp(gamma_m * Ttilde / 2) I_qm}
Omega(Ttilde)       = D(Ttilde) Omega0 D(Ttilde)
sigma_k^2(Ttilde)   = sigma_k0^2 exp(delta_k * Ttilde).
```

There is one `gamma_m` per biomarker. Here `q_m = 1` for RI and `q_m = 2`
for RIS, so a marker's random intercept and random slope share its variance
trend. This congruence transformation applies to `HCS`, `IND`, `UN`, and
`RR_DIAG`, preserves positive definiteness, and leaves every random-effect
correlation fixed. In `RR_DIAG`, the base loadings and uniqueness parameters
remain fixed while the complete marker block is scaled.

`Ttilde` is always in its original analysis unit. It is **never centered or
rescaled**. The `standardize` argument of `sbjm_prepare()` applies only to
biomarker values.

For numerical safety, log-linear slopes are searched within
`+/-600 / max(abs(Ttilde, tau))`, expressed in the inverse of the supplied
event-time unit. This bound does not transform `Ttilde`.

Under `sharing = "shared"`, covariance at the long-term-survivor threshold is
evaluated at `tau`; under `sharing = "separate"`, the tail regime has separate
covariance parameters.

The fit fields `Omega_lts_evaluated`, `sb_lts_evaluated`, and
`residual_variance_lts_evaluated` expose the covariance actually used at the
tail threshold. Fields without `_evaluated` retain the base parameters.

The initial package API exposes `HCS`, `IND`, `UN`, and `RR_DIAG` random-effect
covariance families. More specialized block families remain internal until
their user-level parameterization and diagnostics are finalized.

## Fit diagnostics

`fit$loglik_path` and `fit$iterations` describe committed, synchronized
fixed-smoothing cycles. `fit$attempted_iterations` also counts a terminal
candidate cycle if it was rolled back. `fit$lambda_trace` records all HFS
proposal evaluations, so it can contain one terminal uncommitted proposal when
`fit$hfs_stop_reason == "candidate_fixed_cycle_failed"`.

## Evaluation contract

The evaluation cohort is the set still at risk at each landmark. The local IPCW
AUC/Brier implementation estimates its censoring model from the evaluation
cohort by default; set `ipcw_source = "training"` for training-cohort weights.
`timeROC` always
estimates its AUC weights from evaluation outcomes but uses the selected local
IPCW source for Brier score. `tdROC` uses its native estimator for both metrics.
There is no automatic Cox-to-Kaplan--Meier or backend fallback.

The primary `AUC` column from `tdROC` is its empirical estimator; its integral
estimator is retained in `AUC_integral`. The `timeROC` backend uses `timeROC` for
AUC and the package's IPCW Brier score. Result rows include estimator and weight
provenance, IPCW diagnostics, cell counts, and a `status` field; undefined AUC
cells are returned as `NA` rather than aborting the full evaluation.

## Numerical rule and diagnostic interpretation

No-LTS fits record `gauss_legendre_survival_power` with fixed power 4. If `r,w`
are ordinary Legendre nodes and weights, the conditional-probability map is
`q = 1 - (1-r)^4`, with weights `4*w*(1-r)^3`. The Jacobian is integrated exactly
in exact arithmetic; the likelihood integral is still approximate. This rule
was selected after development comparisons with independent event-time
integration. It adds no density evaluations per order and is not chosen from
coverage results. Weight-sum correction and roundoff endpoint evaluations are
recorded. Extremely short unresolvable intervals fail explicitly.

Older no-LTS fitted development objects without a stored power retain power 1
when predicting. LTS calculations retain their original integration. The
`max_relative_refinement_difference` field compares Q and 2Q; it is not an
estimate with a guaranteed bound on the true integration error.

`first_moment_exists_certified` is only a sufficient-condition check for the
first moment. Under constant covariance, the conditional mean grows at most
linearly with event time. For finite log-linear variance slopes, relevant
Gaussian posterior quantities can be bounded by polynomial/exponential terms;
a Weibull shape greater than 1 dominates any fixed exponential growth. With
constant covariance and affine mean continuation, an inverse-log response has
finite exponential moments when shape exceeds 1. These arguments require
positive-definite component covariances, finite fixed inputs and the supported
transformations. Failure of these sufficient conditions does not prove divergence.

No-LTS biomarker components preserve normalized log weights. Transformed means
use log-sum-exp to avoid `0 * Inf`; unrepresentable final means carry an explicit
`numerical_overflow` status. First-moment existence, conditioning-integral
refinement, and `summary_accuracy` are distinct. Mean/density/quantile accuracy
must be checked separately. Extrapolation diagnostics report prior and posterior
event-time mass below and above the basis interval, including when the requested
measurement time lies inside that interval. Joint likelihoods refer to prepared
responses and observed survival records, excluding the censoring law and response
transformation Jacobians.

Old development **predictive mixtures** that did not store log weights must be
regenerated from their fitted model for stable summaries. Old no-LTS **fitted
models** remain usable and retain their recorded power-1 quadrature semantics.
To extract coefficient curves in either mode, use `fit$Bfun(grid) %*%
matrix(fit$theta[seq_len(fit$nD)], nrow = fit$df)`: the varying-function count is
`fit$nD / fit$df`, while `fit$nE` now specifically counts LTS coefficients.
