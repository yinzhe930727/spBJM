# Manuscript simulations and package source

The R package is now called `spBJM`. The new source package and the
synthetic example use that name. The archived `splineBJM` versions retain
their original namespaces, checksums and study assignments. The package
rename preserves the 0.1.16.9002 numerical implementation and function names.

## Original simulation sources

The [simulation directory](simulations/README.md) contains the 14 December
2026 reproducibility bundle. The bundled splineBJM 0.1.16.9002 source was
built from commit `42cd4b695945e506feb2eabde294138e0b8cf7ca`. Section 4.1
uses version 0.1.15 and Section 4.2 uses version 0.1.16.9001. Section 4.3
uses the screening scripts in `simulations/modules/screening/`.
The [source and license notes](simulations/LICENSES.md) identify the bundled
dependencies. The package build excludes the entire simulation directory.

## Initial repository source (November 2026)

Prepared 23 November 2026 from splineBJM 0.1.16.9001, the development source
used for the manuscript's full-support future-biomarker prediction work.
The R and C++ implementation, NAMESPACE, and tests are unchanged from the
reviewer source archive `splineBJM_0.1.16.9001.tar.gz` (SHA-256
`f3d10db4cc0f89dfb13be2d971d409df810c82b0e480ae290dfc7f6735e27ea0`).

Repository preparation adds installation instructions and ignore rules, sets
the maintainer email and repository URLs, removes generated DESCRIPTION
fields, updates the obsolete installation example, and corrects the vignette's
covariance formula to match the existing marker-specific implementation.
The package version and GPL (>= 3) license are retained.
