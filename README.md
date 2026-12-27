# easyLipidomics

<img src="man/figures/logo.png" align="right" height="146" alt="easyLipidomics logo" />

**Lipidomics in R, from intensity tables to lipid set enrichment**

Import Skyline exports or intensity matrices, review lipid annotations, run quality checks and compare groups. Explore individual molecules and lipid classes with reproducible figures.

**Version 1.6.1 · R package `easyLipidomics` · MIT**

An independent derivative of [lipidr](https://www.lipidr.org/) 2.28.0 by Ahmed Mohamed and Jeffrey Molendijk. Maintained by [David Guardamino Ojeda](https://orcid.org/0000-0002-3122-2218).

## What changed across sphingomyelins?

In the bundled Skyline example, 10 of 27 sphingomyelin signals were higher in HighFat_water than in NormalDiet_water at adjusted P < 0.05 and log₂ fold change > 1. The median log₂ fold change across all 27 signals was +0.68.

<table>
<tr><td width="50%"><img src="man/figures/SM.png" alt="Volcano highlighting all sphingomyelin signals"></td><td width="50%"><img src="man/figures/enrichment.png" alt="Fold changes by lipid class with LSEA results"></td></tr>
<tr><td>Individual signals · filled points meet both thresholds</td><td>Lipid classes · red outlines indicate significant sets</td></tr>
</table>

The LSEA example excludes unresolved assignments, potential overlaps and internal standards. The class median is descriptive. Enrichment is tested separately using ranked molecules.

## Install from GitHub

Use a fresh R session with a compatible Bioconductor release. For a published release, append `@v1.6.1` to the repository name once that tag exists.

~~~r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
BiocManager::install("DavidGO464/easyLipidomics", update = FALSE, ask = FALSE)
~~~

## Install from a local source archive

Run the following in the folder containing the archive. Install dependencies first with BiocManager.

~~~r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SummarizedExperiment", "jsonlite", "data.table", "S4Vectors",
  "rlang", "dplyr", "tidyr", "forcats", "ggplot2", "limma", "fgsea", "ropls",
  "imputeLCMD", "magrittr", "ggrepel", "plotly"), update = FALSE)
install.packages("easyLipidomics_1.6.1.tar.gz", repos = NULL, type = "source")
~~~

## Try it in R

After installing, start a fresh R session. Loading both lipidr and easyLipidomics can cause S4 class conflicts.

~~~r
library(easyLipidomics)
set_lipid_theme("publication")
path <- system.file("extdata", package = "easyLipidomics")
x <- read_skyline(list.files(path, "data.csv$", full.names = TRUE))
x <- add_sample_annotation(x, file.path(path, "clin.csv"))
x <- standardize_lipids(summarize_transitions(x, "average"))
d <- normalize_pqn(x, exclude = x$group %in% c("blank", "QC"))
de <- de_analysis(d, HighFat_water - NormalDiet_water, group_col = "group")
plot_results_volcano(de, highlight = "SM")
volcano_summary(de, highlight = "SM")

a <- lipid_report(d)
keep <- a$status == "parsed" & !a$possible_overlap & !a$istd
set.seed(2601)
en <- lsea(de[keep, ])
plot_enrichment(attr(en, "ranked_data"), significant_lipidsets(en))
~~~

## Explore the workflow

- Check input quality and unresolved lipid names with `check_lipid_data()` and `lipid_report()`.
- Compare groups with `de_analysis()` and test lipid sets with `lsea()`.
- Inspect PCA, PLS-DA and OPLS-DA with `mva()`. Use `validate_mva()` on raw summarized intensities for supported held-out evaluations.
- Save results, plots and session details with `export_results()`.

For a dedicated structure-aware enrichment workflow, see [easyLSEA](https://github.com/DavidGO464/easyLSEA).


## Provenance

Based on [lipidr 2.28.0](https://bioconductor.org/packages/lipidr/) (5be389e), copyright 2019 Ahmed Mohamed, MIT license. Please cite the original package alongside this derivative.

For citation details use `citation("easyLipidomics")` and cite the [original lipidr article](https://doi.org/10.1021/acs.jproteome.0c00082). Original authors are credited for upstream work. This project is independently maintained.

## Limitations and migration

* Check sample totals before multivariate analysis. The automatic blank rule in mva excludes samples with zero total signal or less than 1/50 of the median total after conversion to linear scale. This can exclude biological samples. Check retained sample IDs and replication per group.
* The original lipidr tests have different expectations for input validation and enrichment. This fork does not guarantee identical outputs. Review tied ranks, uncertain annotations and duplicate handling before interpreting LSEA.
* validate_mva covers training-fold mean imputation and optional PQN and log transformation. It does not validate preprocessing performed before splitting, missForest or ISTD. Repeated samples need a design accounting for dependence.
* For optional functionality, install missForest (>= 1.6.1), withr, plotly and ggrepel via BiocManager.


* Use numeric assays, unique identifiers, consistent Skyline transition order
  and complete sample annotation. For duplicate molecular assignments retain
  the original annotation and resolve analytical identity before enrichment.
* For Workbench use read_mwTab on local text or JSON, or fetch_mw_study on
  a public ST or AN identifier. Use combine=FALSE to inspect analyses separately.
  Check original units and processing. Explicitly set logged (log2 only)
  and normalized using set_logged and set_normalized on Area.
  These setters record facts and never transform the assay.
* Normalize linear measurements only. NA is retained with a warning.
  Negative values and infinities are rejected. Logging requires positive
  values. ISTD requires complete positive standards. Unmatched classes
  use the average relative standard profile with a warning.
  Inspect metadata(result)$processing. CV uses an inclusive upper bound.
* Use log2 input for differential analysis. Name design rows in sample order.
  For a design without intercept give explicit contrasts or coefficients.
  Only arithmetic contrast expressions and literal strings are supported.
* LSEA excludes standards, requires unique molecules per contrast and forwards
  nperm to fgsea. The default is multilevel. Unsigned p values have no direction.
  A minimum set size is inclusive. OPLS and OPLS-DA are exploratory.
* See tests/testthat for reproducible controls. Validate independently before
  scientific use. No automated chemical identity or predictive validation is implied.

## Optional random forest imputation

Use impute_na(d, method="missForest", seed=42) with missForest 1.6.1
or later and withr installed. The default method remains knn.
The selected assay is transposed internally so the forest learns from
samples. No sample annotations enter the model. Inspect the last entry
of metadata(result)$processing for parameters and OOB diagnostics.
Select your analysis samples first and keep held-out samples separate.

## Offline LIPID MAPS crosswalk
See annotate_lipids(x, detailed=TRUE). The LM_ fields use the local mapping
version local-1.0. Only supported names are classified. A main class does
not imply a specific structure. Unresolved levels are NA. No network needed.

## Discriminant models
Use mva with method="PLS-DA" (default predI=2, orthoI=0) or "OPLS-DA"
(one predictive and one orthogonal component by default). Select biological
groups explicitly. See help("da_diagnostics") for VIP, heatmaps, S-plots,
permutations and exportable tables. Results are internal model diagnostics.

## Diagnostics and exports

Use lipid_report() to review annotations and check_lipid_data() for assay and sample diagnostics.
processing_history() lists recorded steps. export_results() saves a named list to a new
directory, including a complete RDS, CSV tables, static figures, session and manifest.

For supervised prediction, call validate_mva() on summarized raw intensities from
independent biological samples, before normalization, imputation or feature selection.
It uses repeated holdout folds and fits preprocessing on each training subset.
The metrics in mva() retain the original exploratory interpretation.

## Publication preset (1.6.1)

Call set_lipid_theme("publication") once before generating figures.
Use set_lipid_theme("default") to return to the original preset.
Use highlight="TG" or highlight="SM" in plot_results_volcano() to focus a
class without filtering or recalculating P values. Set metrics=TRUE or FALSE
in plot_mva() to control the cumulative internal metrics for supervised fits.
