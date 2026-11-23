# Conditional-expected score-process CvM marker screen

## lme4-only fitting and parametric bootstrap

Version 0.1.13 (validated with lme4 1.1-35.5) uses lme4 maximum likelihood for the observed null and every
bootstrap null, without a custom LMM optimizer or refinement. CE is the default;
set `analysis = "event"` for CCA. The same analytic scores, expected information,
grouped ties and terminal atom define the test statistic.

```r
screen <- sbjm_test_marker(
  prepared_marker, B = 999L, seed = existing_seed,
  random = "RIS", max_attempts = 1019L,
  workers = 10L, progress = TRUE
)
```

The default `lme4_control` is `lme4::lmerControl(optimizer = "bobyqa",
optCtrl = list(rhoend = 1e-10, maxfun = 100000L))`. Fits use `REML = FALSE`.
`score_tol = 1e-4` applies to both observed and bootstrap fits, alongside the
existing covariance, information and interior qualification gates. Analytic score evaluation uses lme4 fixed-effect and covariance estimates
directly; there is no custom LMM optimization. Altering controls can change the fitted
null and bootstrap numerical results; reproducibility must be assessed for
the intended data.

Each worker builds an independent reusable lme4 template. Templates are never
updated from earlier draws. Failed refits are retried on the same data with
fresh lmer setup. Attempt-specific random streams, ordered acceptance and the
failure cap preserve results across worker counts. An incomplete bootstrap
returns no p-value. Worker setup and fit warnings are recorded. Use one
numerical-library thread per worker and avoid nested parallelism.

Migration: remove `maxit`, `bootstrap_engine`, `bootstrap_refine` and `trim`
from older calls; arguments after `random` must be named. Rename `bootstrap_lme4_control` to `lme4_control` and
`bootstrap_score_tol` to `score_tol`; these now apply to the observed fit too.
The unused penalized/LRT/weighted-chi-square testing machinery and uncalibrated
maxLM output have been removed. Historical package archives remain available
for historical algorithm reproduction.

## Statistical target

For subject \(i\), let \(Y_i\) be the longitudinal measurements of one
biomarker, \(U_i\) the latent event time, \(T_i=\min(U_i,C_i)\),
\(\delta_i=I(U_i\le C_i)\), \(V_i\) the baseline covariates, and \(D_i\) the
realized longitudinal design. The released test conditions on

\[
\mathcal C_n=\{V_i,D_i,T_i,\delta_i:i=1,\ldots,n\}.
\]

Its working null is the conditional factorization

\[
H_0:\quad
f_{\theta_0}(Y_1,\ldots,Y_n\mid\mathcal C_n)
=\prod_{i=1}^n
\phi\{Y_i;X_i\beta_0,\Sigma_i(\psi_0)\},
\]

where

\[
\Sigma_i(\psi)=Z_iG(\psi)Z_i^\mathsf T+\sigma^2(\psi)I.
\]

The fixed mean contains an intercept, measurement time, and the selected
baseline covariates. \(G\) is either random-intercept (RI) or correlated
random-intercept/random-slope (RIS). Under \(H_0\), every mean and covariance
parameter is constant in \(U_i\). The omnibus alternative is that at least one
parameter varies with event time. This is a **main-model-only** screen: it fits
no event-time spline, LTS model, or smoothing parameter.

## Scores and information scaling

Fit the constant marginal Gaussian mixed model by ML. Let
\(s_i(\widehat\theta)\) be subject \(i\)'s stacked score for the fixed-mean and
covariance parameters, \(A_i(\widehat\theta)\) its expected Fisher information,
and

\[
S=\sum_i s_i(\widehat\theta),\qquad A=\sum_i A_i(\widehat\theta).
\]

The lme4 ML fit must satisfy
\(r_{\rm score}=\{S^\mathsf T A^{-1}S\}^{1/2}<10^{-4}\) by default. The statistic then uses the **raw fitted ML
scores**. This matches the fitted-score convention in the M-fluctuation and LMM
score-test literature; an explicit post-fit score correction is not needed once
the likelihood root is adequately solved.

Let \(W\) satisfy \(W^\mathsf TW=A^{-1}\). With R's upper-triangular
\(R=\operatorname{chol}(A)\), the implementation obtains \(Wc\) by solving
\(R^\mathsf Tz=c\). Because \(A\) is total information, this whitening already
contains the usual \(n^{-1/2}\) order. There is no additional
\(n^{-1/2}\) multiplier.

## Conditional-expected ordering process

For an observed event,

\[
q_i(u)=I(T_i\le u).
\]

For a censored subject, a baseline-covariate Cox working model gives

\[
q_i(u)=I(u>T_i)
\left\{1-
\frac{\widehat S_U(u\mid V_i)}{\widehat S_U(T_i\mid V_i)}
\right\}.
\]

Thus \(q_i(u)\) is intended to estimate
\(P(U_i\le u\mid T_i,\delta_i,V_i,D_i)\). This posterior interpretation
requires the design not to contain omitted information about event-time order
and requires an adequate event-time model. Conditional calibration of a
statistic using a fixed \(q\)-grid is a separate, weaker statement.

Define

\[
\widehat F(u)=n^{-1}\sum_iq_i(u),\qquad
B_n(u)=W\sum_iq_i(u)s_i(\widehat\theta).
\]

For the right-continuous Cox step function, let
\(v_1<\cdots<v_K\) be all distinct observed event times and

\[
\Delta\widehat F_k=
\frac1n\sum_i\{q_i(v_k)-q_i(v_k^-)\}.
\]

The **full-grid grouped Stieltjes statistic** is

\[
Q_n=\sum_{k=1}^K\Delta\widehat F_k
\left\|W\sum_iq_i(v_k)s_i(\widehat\theta)\right\|^2
+m_\infty\left\|WS\right\|^2,
\]

where \(m_\infty=1-\widehat F(v_K)\) and \(q_i(\infty)=1\).

There is **one post-jump process value per distinct event time**. All observed
event jumps and censored-probability jumps at a tied time are applied before
the process is evaluated, and their complete mass is used. Creating arbitrary
within-tie pseudo-ranks computes a different statistic and can manufacture
positive instability when the ordering variable does not distinguish tied
subjects.

The terminal atom completes the probability measure; finite masses are not
renormalized. With raw fitted scores its contribution is
\(m_\infty r_{\rm score}^2\), below \(10^{-8}\) under the qualification gate
at the default score tolerance. It is exactly zero only at
an exact likelihood root.

For Gaussian mixed models, the expected mean--covariance cross-information is
zero. Using the same fit, grid, and weights therefore gives

\[
Q_{\rm omnibus}=Q_{\rm mean}+Q_{\rm covariance}.
\]

The two components are not asserted to be independent. Their bootstrap
p-values are calibrated under the fully constant null and are descriptive
decompositions, not tests of partial nulls that allow the other component to
vary freely.

## Why the conditional expected score is reasonable

For a local threshold alternative
\(\theta(U)=\theta+\eta I(U\le u)\), the conditional working density at a
censored ordering value is

\[
f_{i,\eta,u}(y)=q_i(u)f_i(y;\theta+\eta)
+\{1-q_i(u)\}f_i(y;\theta).
\]

Differentiating at \(\eta=0\) yields

\[
\left.\frac{\partial\log f_{i,\eta,u}(Y_i)}{\partial\eta}
\right|_{\eta=0}=q_i(u)s_i(\theta).
\]

This is an application of the Fisher/Louis observed-score identity and gives
the weighted score an exact interpretation for that specified working local
alternative. It does **not** prove the null distribution, bootstrap
consistency, or omnibus consistency of the integrated CE-CvM statistic.

## Conditional full-refit parametric bootstrap

The package uses no multiplier or weighted-chi-square calibration. Conditional
on \(\mathcal C_n\), the fitted Cox model, and the complete \(q\)-grid, each
bootstrap attempt:

1. draws new subject random effects and residuals from the fitted constant
   Gaussian mixed model;
2. repeats the one pooled affine marker standardization used by data
   preparation;
3. refits every longitudinal null parameter by ML;
4. applies the same qualification gate; and
5. recomputes \(Q_n\) on the unchanged full \(q\)-grid.

The pooled affine restandardization is theoretically statistic-invariant when
the mean space contains an intercept, scale parameters are unrestricted, the
same ML solution is reached, and \(q\) is unchanged. It is retained for exact
pipeline parity and checked numerically.

The ideal fitted-null target is

\[
p_\infty^{\rm PB}=
P_{\widehat\theta}\{Q(Y^*;\mathcal C_n)\ge
Q(Y;\mathcal C_n)\mid\mathcal C_n\}.
\]

For \(B\) accepted draws and \(K\) exceedances, the reported value is

\[
\widehat p_{\rm PB}=\frac{K+1}{B+1}.
\]

This is an **approximate plug-in conditional full-refit parametric-bootstrap
p-value**, not an exact finite-sample p-value. A Clopper--Pearson interval using
\(K\) successes in \(B\) trials describes only Monte Carlo uncertainty in the
fitted-bootstrap tail probability.

A failed refit is retried with default starting values on the same simulated
dataset. The first \(B\) qualified draws are retained subject to a prespecified
attempt cap, and no p-value is returned when fewer than \(B\) qualify. If
discarded-draw rates are non-negligible, the sampled law is conditional on
numerical qualification; failure counts and reasons must therefore be reported.
Boundary covariance fits require particular caution.

The survival/censoring data and Cox model are not resimulated or refitted for
this conditional target. Doing so would target a different, unconditional
procedure.

## Descriptive magnitude

The package reports

\[
Q_n/n\quad\text{and}\quad\sqrt{Q_n/n}.
\]

These are descriptive integrated score-process magnitudes, not standardized
clinical effect sizes, prediction gains, causal effects, or divergences. Under
the null \(Q_n=O_p(1)\), so both have sample-size-dependent shrinking null
floors. Even within one dataset, numerical comparisons across biomarkers depend
on their eligibility sets, visit designs, noise, and information matrices.

## Assumptions and unresolved theory

The conditional procedure requires:

- independent subjects;
- the constant conditional Gaussian longitudinal factorization under the null;
- suitable independent censoring;
- non-informative visit timing, or inclusion of all visit-derived ordering
  information in the conditioning/event-time model;
- correct Cox specification and adequate support for the posterior-probability
  interpretation of \(q_i(u)\);
- identifiable interior covariance parameters, nonsingular limiting
  information, no dominating subject, and suitable score moments/smoothness.

The released construction remains a **project-specific censored-data
extension**. A theorem establishing conditional parametric-bootstrap
consistency for this precise heterogeneous-design CE-CvM statistic is not
supplied by the cited literature. Finite-sample size, power, Cox
misspecification, informative visits, near-boundary fits, ties, tail mass, and
qualification conditioning require direct simulation assessment.

## Literature boundary

**Directly supported building blocks**

- Zeileis A, Hornik K (2007), generalized M-fluctuation tests for fitted scores:
  <https://doi.org/10.1111/j.1467-9574.2007.00371.x>.
- Wang T, Merkle EC (2018), Gaussian LMM scores and information:
  <https://doi.org/10.18637/jss.v087.c01>.
- Wang T, Merkle EC, Anguera JA, Turner BM (2021), score-based heterogeneity
  tests for LMMs: <https://doi.org/10.3758/s13428-020-01375-7>.
- Cox DR (1972), proportional-hazards event-time model:
  <https://doi.org/10.1111/j.2517-6161.1972.tb00899.x>.
- Louis TA (1982), observed-score and missing-information identities:
  <https://doi.org/10.1111/j.2517-6161.1982.tb01203.x>.
- Dufour J-M (2006), exact Monte Carlo tests versus plug-in simulation tests
  with nuisance parameters: <https://doi.org/10.1016/j.jeconom.2005.06.007>.
- Genest C, Remillard B (2008), parametric-bootstrap validity under explicit
  regularity conditions: <https://doi.org/10.1214/07-AIHP148>.
- Clopper CJ, Pearson ES (1934), exact binomial intervals:
  <https://doi.org/10.1093/biomet/26.4.404>.
- Andrews DWK (2000), bootstrap failure at parameter boundaries:
  <https://doi.org/10.1111/1468-0262.00114>.

**Defensible project-specific adaptations** are the Cox conditional-probability
substitution, integration against the averaged conditional CDF, terminal atom,
common total-information metric, and conditioning the longitudinal bootstrap
on the observed survival/design information.

**Not established by those references** are a null-limit theorem or bootstrap
consistency theorem for the complete CE-CvM construction, universal power
against all event-time-varying alternatives, or validity under informative
visits or covariance boundaries.
