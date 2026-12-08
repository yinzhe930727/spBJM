# Building and checking

From the repository directory, with package dependencies installed:

```sh
R CMD build .
R CMD check --no-manual splineBJM_0.1.16.9002.tar.gz
```

The build regenerates the HTML vignette and requires Pandoc. For environments
without Pandoc, use `R CMD build --no-build-vignettes .` followed by
`R CMD check --no-manual --ignore-vignettes splineBJM_0.1.16.9002.tar.gz`.

The package check runs the examples and the testthat suite, including synthetic
fixtures for two-part and full-support estimation, prediction, screening,
quadrature, and compiled-versus-R calculations. It does not run the full
manuscript simulation campaign or require AASK data.

## Initial snapshot validation (23 November 2026)

Validated on macOS with R 4.3.3:

- `R CMD build`: successful, including regenerated vignette HTML.
- `R CMD check --no-manual`: **Status: OK**; examples and vignette checks passed.
- Default package check: 1,233 passing testthat assertions, no failures or
  warnings; two socket-worker tests skipped by `skip_on_cran()`.
- A separate screening-test run with `NOT_CRAN=true` passed, including those
  socket-worker tests, with no skips or warnings.

No full manuscript simulation or AASK analysis was rerun for this snapshot.
