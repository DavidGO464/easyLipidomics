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
