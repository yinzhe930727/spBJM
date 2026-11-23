# Initial repository source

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

The manuscript's risk-prediction results used splineBJM 0.1.15; the future
biomarker experiment used 0.1.16.9001. This repository is the package development
source, not a replacement for the frozen, version-specific manuscript
reproduction bundle. No simulation or AASK result files are included.

Generated vignette HTML, binaries, package archives, local environments, and
patient data are excluded. The vignette is rebuilt from its R Markdown source.
