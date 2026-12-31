## First submission of easyLipidomics 1.9.1

This is the first CRAN submission under this name. Version numbers follow
the public GitHub releases. The package is an independently maintained MIT
derivative of lipidr 2.28.0 (Bioconductor commit 5be389e). See inst/PROVENANCE
and inst/MIT-LICENSE.txt for attribution and the origin of the example data.

The package adds explicit handling of overlapping lipid annotations and
ether linkages, subject-blocked validation with training-only preprocessing,
and competitive and self-contained lipid set tests using the fitted model.
Workbench downloads are initiated by the user. The examples, tests and
vignettes run offline. The two packages define a class with the same name,
so the documentation recommends using separate R sessions.

## Checks

The numerical regression checks cover 12 simulated datasets and compare
normalization, differential analysis and set testing with direct calculations.
An independent round trip with easyOmicsCorrect 0.3.3 checks assay identity,
sample metadata and protection of missing QC measurements. These external
checks are not needed to build or use the package.

## Pre-submission results

* Debian 13, R 4.5.0, R CMD check --as-cran on the source archive finished
  with 0 errors, 0 warnings and 0 notes. Both vignettes rebuilt and the PDF
  and HTML manuals passed. This host could not access the CRAN index.
  Remote incoming checks were disabled and two tests requiring the optional
  rgoslin parser were skipped. The other 621 expectations passed.
* GitHub Actions, R 4.6.2 on Linux, Windows and macOS, checked without the
  PDF manual. All three passed 636 expectations with no skips or warnings.
  Linux resolved BiocParallel 1.48.1 and BH 1.93.0-1 from current releases.
* Linux, R 4.5.3, passed all 636 expectations with no errors, warnings
  or notes. Only this older CI environment uses BH 1.90.0-1 to build
  BiocParallel 1.44.0. The package has no BH version constraint.
* Linux, R-devel r91195, R CMD check --as-cran --no-manual with remote
  incoming checks enabled passed all 636 expectations with 0 errors,
  0 warnings and 1 NOTE. The incoming check identifies a new submission
  and flags a possible license restriction in MultiDataSet.
  We import ropls 1.46.0, which imports MultiDataSet 1.42.0 in this
  environment. MultiDataSet declares "file LICENSE" and the file contains
  the MIT license. We do not redistribute MultiDataSet.
  https://github.com/bioc/MultiDataSet/blob/RELEASE_3_24/LICENSE
* On a fixed example, comparisons with 1.9.0 preserved the exported API,
  annotations, 268 differential results, three set analyses and 64 held-out
  predictions. Workbench checks include synthetic text and JSON responses
  with deliberately mismatched identifiers.

GitHub Actions checked commit a7c1f37. The final documentation revision
wraps long usage lines and shortens a QC plotting example. The Debian
check above covers the resulting source archive. The R implementations
are identical across these two revisions.
