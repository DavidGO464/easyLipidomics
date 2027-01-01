# easyLipidomics

<img src="man/figures/logo.png" align="right" height="146" alt="easyLipidomics hex sticker" />

[![R package checks](https://github.com/DavidGO464/easyLipidomics/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/DavidGO464/easyLipidomics/actions/workflows/R-CMD-check.yaml) · [MIT license](LICENSE.md) · [Release 1.9.0](https://github.com/DavidGO464/easyLipidomics/releases/tag/v1.9.0)

**We built easyLipidomics to make the decisions behind a lipidomics result visible and reproducible.** Two names can describe the same lipid. A class may lack a matching internal standard. A model can separate groups in a plot yet perform poorly on new samples. We wanted researchers to see these issues early, choose how to handle them and keep a record of what changed.

**Version 1.9.2** checks assay provenance before predictive validation, estimates PQN factors without flagged standards by default and uses sample labels to identify blanks. See [changes affecting previous analyses](NEWS.md). Follow the [annotation guide](vignettes/annotation.Rmd) or [quality and enrichment workflow](vignettes/quality-and-enrichment.Rmd). Both run offline after installation.

**New in 1.9.0.** Test lipid sets with CAMERA or FRY, rank by moderated t, or compare carbon and double-bond groups within each class. Use pooled QC samples for normalization and keep repeated visits together during model validation. [Run the statistical example](inst/robustness-demo.R) or [read the manual](inst/USER-GUIDE.md).

**Upgrading from 1.8.0?** Differential testing now excludes internal standards before fitting. Use `exclude_istd = FALSE` to reproduce the earlier testing population. For enrichment, replace unsigned p-value rankings with `rank.by = "t"` or the default signed logFC. Earlier Spanish diagnostic calls remain supported. [See all changes](NEWS.md).

**Composition in 1.8.0.** Compare lipid richness and relative MS signal across classes and experimental groups. In the bundled Skyline example, LPC accounts for 8.4% of retained annotations and 48.6% of measured signal. Signal shares depend on ionization efficiency and do not establish molar fractions.

[Run the four-figure example](inst/composition-demo.R) · [Review calculations and exclusions](inst/USER-GUIDE.md#comparing-richness-and-relative-signal-in-180) · [Install from GitHub](#install-from-github)

![Richness and relative MS signal for 261 annotations across 44 biological samples](gallery/figures/composition.png)

**Double-bond conventions.** A plasmalogen such as `PC P-16:0/14:0` has zero double bonds in the shorthand count and one chain C=C including the vinyl ether. Keep the native default, or compare it with optional rgoslin. [Inspect differences and choose an analysis convention](inst/USER-GUIDE.md#choosing-an-annotation-engine-and-double-bond-convention).

We extended [lipidr 2.28.0](https://bioconductor.org/packages/lipidr/) by Ahmed Mohamed and Jeffrey Molendijk in five areas.

- **Annotation and QC.** Review original and proposed names, possible overlaps, LIPID MAPS classifications, sample alignment and technical variation.
- **Normalization and missing values.** Track unmatched standards, check intensity scales and use optional missForest imputation.
- **Differential analysis and enrichment.** Highlight a lipid class, choose how repeated names enter a ranking and control the permutation setting passed to fgsea.
- **Multivariate analysis.** Explore PLS-DA and OPLS-DA with VIP plots, S-plots and permutation diagnostics. Evaluate predictions with preprocessing fitted inside training folds.
- **Figures and reproducibility.** Apply a shared publication theme and export plots, tables, processing history, fitted objects and session details.

[Install](#install-from-github) · [Explore all 48 figures](gallery/README.md) · [Run the gallery script](gallery/all-plots.R) · [Read the manual](inst/USER-GUIDE.md) · [Compare with lipidr](#what-changed-from-lipidr)

<table>
<tr>
<td width="50%" valign="top"><strong>Which sphingomyelins changed?</strong><br><a href="gallery/figures/34_volcano_SM.png"><img src="gallery/figures/34_volcano_SM.png" width="100%" alt="Volcano | sphingomyelins — HighFat_water versus NormalDiet_water | Adjusted P &lt; 0.05 and |log2 FC| &gt; 1"></a></td>
<td width="50%" valign="top"><strong>How do the two groups separate?</strong><br><a href="gallery/figures/23_opls_scores.png"><img src="gallery/figures/23_opls_scores.png" width="100%" alt="OPLS-DA | scores — HighFat_water versus NormalDiet_water | Internal model metrics."></a></td>
</tr>
</table>


In the bundled Skyline example, **8 of 25 sphingomyelin signals** passed both thresholds in the positive direction after QC. The OPLS-DA plot shows the same two diet groups across all retained analytes. These views answer different questions. The first tests individual signals. The second describes a supervised fit.

## Follow the analysis

The published figures use the earlier PQN convention. The [gallery script](gallery/all-plots.R) starts with **58 injections** across three Skyline files. It uses 12 pooled QC injections to assess precision, sets aside two blanks and retains 44 biological samples. The diet contrast compares 11 HighFat_water samples with 11 NormalDiet_water samples. Select any figure to enlarge it.

### 1. Inspect sample quality and lipid identities

<table>
<tr>
<td width="50%" valign="top"><strong>Total signal by method</strong><br><a href="gallery/figures/01_raw_tic.png"><img src="gallery/figures/01_raw_tic.png" width="100%" alt="Total signal before processing — All injections, including blanks and QC. Each panel is a Skyline method."></a></td>
<td width="50%" valign="top"><strong>Variation across pooled QC injections</strong><br><a href="gallery/figures/05_qc_all_cv.png"><img src="gallery/figures/05_qc_all_cv.png" width="100%" alt="Technical variation across all features — 260 of 278 pass the 20.0% cutoff. Undefined CVs fail."></a></td>
</tr>
</table>


The example retains **260 of 278 features** at a QC coefficient of variation of 20% or less. Choose a cutoff appropriate to your assay. The [QC plots](gallery/README.md#sample-quality-and-technical-variation) show how to check the effect of this decision.

<table>
<tr>
<td width="50%" valign="top"><strong>Features by lipid class</strong><br><a href="gallery/figures/13_counts_Class.png"><img src="gallery/figures/13_counts_Class.png" width="100%" alt="Measured features by Class — Counts describe the selected feature rows, including measured standards."></a></td>
<td width="50%" valign="top"><strong>LIPID MAPS main classes</strong><br><a href="gallery/figures/15_counts_Main_class.png"><img src="gallery/figures/15_counts_Main_class.png" width="100%" alt="Measured features by Main class — Counts describe the selected feature rows, including measured standards."></a></td>
</tr>
</table>


A name such as `PC 34:1` can overlap with `PC 16:0/18:1`. Equal totals alone cannot establish molecular identity. Inspect the original assignments with `lipid_report(x, "overlap")`. The local LIPID MAPS mapping leaves unsupported levels unassigned.

### 2. Check what preprocessing changes

<table>
<tr>
<td width="50%" valign="top"><strong>Before PQN</strong><br><a href="gallery/figures/10_before_boxplot.png"><img src="gallery/figures/10_before_boxplot.png" width="100%" alt="Biological samples before PQN | boxplot — Same features and 44 biological samples. Check axis scales across panels."></a></td>
<td width="50%" valign="top"><strong>After PQN</strong><br><a href="gallery/figures/12_after_boxplot.png"><img src="gallery/figures/12_after_boxplot.png" width="100%" alt="Biological samples after PQN | boxplot — Same features and 44 biological samples. Check axis scales across panels."></a></td>
</tr>
</table>


Compare the same 44 biological samples before and after probabilistic quotient normalization (PQN). The [paired plot](gallery/figures/45_paired_pqn.png) connects each sample’s two medians. A large change deserves a check against dilution, batch and study design.

<table>
<tr>
<td width="50%" valign="top"><strong>Internal standard fallback</strong><br><a href="gallery/figures/46_standard_example.png"><img src="gallery/figures/46_standard_example.png" width="100%" alt="Internal standard | unmatched class — Illustration only. With one PC standard the relative factors are 0.5, 1 and 1.5."></a></td>
<td width="50%" valign="top"><strong>Reconstructing masked measurements</strong><br><a href="gallery/figures/47_masked_knn.png"><img src="gallery/figures/47_masked_knn.png" width="100%" alt="KNN | reconstructing masked values — Random 1% mask, K = 5. This illustration does not compare methods or model detection limits."></a></td>
</tr>
</table>


The left panel is a three-sample illustration. With no PE standard, the available PC standard gives relative factors of 0.5, 1 and 1.5. The measured PE intensities of 30, 60 and 90 become 60, 60 and 60. Review whether that substitution is appropriate for your assay.

On the right, the script masks 1% of known values in a separate copy and uses KNN to estimate them. The diagonal marks exact recovery. These estimates are excluded from all subsequent analyses. The package also supports SVD, MLE, QRILC, minDet, minProb, zero and optional missForest.

### 3. Explore sample structure

<table>
<tr>
<td width="50%" valign="top"><strong>PCA by diet</strong><br><a href="gallery/figures/17_pca.png"><img src="gallery/figures/17_pca.png" width="100%" alt="PCA | diet — All four biological groups. Color shows diet."></a></td>
<td width="50%" valign="top"><strong>PCoA by experimental group</strong><br><a href="gallery/figures/18_pcoa.png"><img src="gallery/figures/18_pcoa.png" width="100%" alt="PCoA | experimental groups — Distances between the retained biological samples."></a></td>
</tr>
</table>


Both plots use all four biological groups. Examine sample outliers and batch structure before fitting a supervised model.

<table>
<tr>
<td width="50%" valign="top"><strong>PLS-DA scores</strong><br><a href="gallery/figures/19_pls_scores.png"><img src="gallery/figures/19_pls_scores.png" width="100%" alt="PLS-DA | scores — HighFat_water versus NormalDiet_water | Internal model metrics."></a></td>
<td width="50%" valign="top"><strong>PLS-DA loadings</strong><br><a href="gallery/figures/20_pls_loadings.png"><img src="gallery/figures/20_pls_loadings.png" width="100%" alt="PLS-DA | loadings — Colors indicate lipid class."></a></td>
</tr>
</table>


The supervised examples focus on the two water groups. Scores locate samples in the fitted model. Loadings identify features associated with its components.

### 4. Inspect OPLS-DA and test predictions

<table>
<tr>
<td width="50%" valign="top"><strong>VIP ranking</strong><br><a href="gallery/figures/25_opls_vip.png"><img src="gallery/figures/25_opls_vip.png" width="100%" alt="OPLS-DA | VIP ranking — VIP is a model importance measure, not a significance test."></a></td>
<td width="50%" valign="top"><strong>VIP heatmap</strong><br><a href="gallery/figures/26_opls_heatmap.png"><img src="gallery/figures/26_opls_heatmap.png" width="100%" alt="OPLS-DA | VIP heatmap — HighFat_water versus NormalDiet_water"></a></td>
</tr>
</table>


<table>
<tr>
<td width="50%" valign="top"><strong>Predictive and orthogonal VIP</strong><br><a href="gallery/figures/27_opls_orthogonal.png"><img src="gallery/figures/27_opls_orthogonal.png" width="100%" alt="OPLS-DA | predictive and orthogonal VIP — HighFat_water versus NormalDiet_water"></a></td>
<td width="50%" valign="top"><strong>S-plot</strong><br><a href="gallery/figures/28_opls_splot.png"><img src="gallery/figures/28_opls_splot.png" width="100%" alt="OPLS-DA | S-plot — Positive group: HighFat_water. Unit variance scaling can produce an almost straight line."></a></td>
</tr>
</table>


VIP ranks contributions to the model. The S-plot relates covariance and correlation with the predictive component. The near-linear pattern here is consistent with unit variance scaling. Confirm the positive group before interpreting the direction of an effect.

<table>
<tr>
<td width="50%" valign="top"><strong>Label permutations</strong><br><a href="gallery/figures/31_opls_simca.png"><img src="gallery/figures/31_opls_simca.png" width="100%" alt="OPLS-DA | SIMCA-style regression — 99 permutations. Assess exchangeability before interpreting these diagnostics."></a></td>
<td width="50%" valign="top"><strong>Held-out predictions</strong><br><a href="gallery/figures/48_held_out.png"><img src="gallery/figures/48_held_out.png" width="100%" alt="OPLS-DA | held-out predictions — First five-fold repeat, 22 samples. Internal validation on this dataset only."></a></td>
</tr>
</table>


The left plot compares the fitted model with 99 label permutations. On the right, each of the 22 samples was held out once in the first five-fold repeat. The script runs three repeats starting from summarized linear intensities before the global CV filter or PQN. It fits preprocessing on the training data for each split. This is an internal evaluation on a small example. Performance on an independent cohort remains unknown.

### 5. Examine differential abundance and lipid structure

<table>
<tr>
<td width="50%" valign="top"><strong>Changes passing both thresholds</strong><br><a href="gallery/figures/32_volcano.png"><img src="gallery/figures/32_volcano.png" width="100%" alt="Differential abundance | diet — HighFat_water versus NormalDiet_water | Adjusted P &lt; 0.05 and |log2 FC| &gt; 1"></a></td>
<td width="50%" valign="top"><strong>The same contrast by lipid class</strong><br><a href="gallery/figures/33_volcano_class.png"><img src="gallery/figures/33_volcano_class.png" width="100%" alt="Volcano | class colors — HighFat_water versus NormalDiet_water"></a></td>
</tr>
</table>


The default gallery settings use adjusted P below 0.05 and absolute log₂ fold change above 1. Positive values indicate higher abundance in HighFat_water. After removing internal standards, 259 features enter differential testing. Highlighting a class keeps the other signals visible and preserves the fitted statistics.

<table>
<tr>
<td width="50%" valign="top"><strong>Chain composition</strong><br><a href="gallery/figures/35_chain_grid.png"><img src="gallery/figures/35_chain_grid.png" width="100%" alt="Carbon count and unsaturation — Signed log2 fold changes for eligible features."></a></td>
<td width="50%" valign="top"><strong>Fold change by total carbon count</strong><br><a href="gallery/figures/36_trend_length.png"><img src="gallery/figures/36_trend_length.png" width="100%" alt="Trend by carbon count — Descriptive trends for the selected contrast."></a></td>
</tr>
</table>


Inspect patterns across carbon count and unsaturation before interpreting enrichment. A fitted trend describes the observed data. The [separate triglyceride example](gallery/figures/44_volcano_TG.png) uses the bundled BRCA matrix and a Cancer versus Benign contrast.

### 6. Test enrichment across lipid sets

<table>
<tr>
<td width="50%" valign="top"><strong>Enrichment by lipid class</strong><br><a href="gallery/figures/38_enrichment_class.png"><img src="gallery/figures/38_enrichment_class.png" width="100%" alt="Enrichment | class — Set-level adjusted P &lt; 0.05 across six collections. Boxes show individual log2 fold changes."></a></td>
<td width="50%" valign="top"><strong>Enrichment by chain length</strong><br><a href="gallery/figures/39_enrichment_length.png"><img src="gallery/figures/39_enrichment_length.png" width="100%" alt="Enrichment | length — Set-level adjusted P &lt; 0.05 across six collections. Boxes show individual log2 fold changes."></a></td>
</tr>
</table>


<table>
<tr>
<td width="50%" valign="top"><strong>Enrichment by unsaturation</strong><br><a href="gallery/figures/40_enrichment_unsat.png"><img src="gallery/figures/40_enrichment_unsat.png" width="100%" alt="Enrichment | unsat — Set-level adjusted P &lt; 0.05 across six collections. Boxes show individual log2 fold changes."></a></td>
<td width="50%" valign="top"><strong>Enrichment by LIPID MAPS main class</strong><br><a href="gallery/figures/42_enrichment_Main_class.png"><img src="gallery/figures/42_enrichment_Main_class.png" width="100%" alt="Enrichment | Main class — Set-level adjusted P &lt; 0.05 across six collections. Boxes show individual log2 fold changes."></a></td>
</tr>
</table>


After excluding unresolved annotations and potential overlaps, **254 signals** (including 23 of the 25 SM signals) entered the ranked background, including signals below the volcano thresholds. The analysis tested 45 sets across six collections. Red outlines identify sets with adjusted P below 0.05. Tied ranks can affect the estimates.

**Why do the manual and gallery show different counts?** The [manual](inst/USER-GUIDE.md) reports the QC screen but retains all non-standard rows for differential analysis and tests three set collections. This gallery applies the filter, excludes standards before differential testing and tests six collections together. Those choices affect the tested features and adjusted probabilities.

## Install from GitHub

Use a fresh R session with a compatible Bioconductor release. The example installs the main branch. Append `@v1.9.0` to the repository name to reproduce the previous release.

~~~r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
BiocManager::install("DavidGO464/easyLipidomics", update = FALSE, ask = FALSE)
# Additional packages for the statistical example
BiocManager::install(c("statmod", "BiocParallel"), update = FALSE, ask = FALSE)
~~~

For a GitHub installation, add `build_vignettes = TRUE` to the package installation call after installing knitr and rmarkdown. List built guides with `vignette(package = "easyLipidomics")`.

After installation, access the manual and script with `system.file("USER-GUIDE.md", package = "easyLipidomics")` and `system.file("walkthrough.R", package = "easyLipidomics")`. For Linux source builds, see the [troubleshooting section](inst/USER-GUIDE.md#11-troubleshooting-and-reporting).

## Install from a local source archive

Run the following in the folder containing the archive. Install dependencies first with BiocManager.

~~~r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SummarizedExperiment", "jsonlite", "data.table", "S4Vectors",
  "rlang", "dplyr", "tidyr", "forcats", "ggplot2", "limma", "fgsea", "ropls",
  "imputeLCMD", "magrittr", "withr", "ggrepel", "plotly", "statmod", "BiocParallel"), update = FALSE)
install.packages("easyLipidomics_1.9.2.tar.gz", repos = NULL, type = "source")
~~~

## Try it in R

Use a fresh session without lipidr loaded. Both packages define the LipidomicsExperiment class. The following quick example uses the preprocessed dataset, so its counts differ from the filtered gallery.

~~~r
library(easyLipidomics)
data(data_normalized)
set_lipid_theme("publication")
de <- de_analysis(data_normalized, HighFat_water - NormalDiet_water, group_col = "group")
plot_results_volcano(de, highlight = "SM", logFC.cutoff = 1, p.cutoff = 0.05)
volcano_summary(de, highlight = "SM")
~~~

For the complete sequence, download [all-plots.R](https://raw.githubusercontent.com/DavidGO464/easyLipidomics/main/gallery/all-plots.R), open it in RStudio and select **Source**. Adjust `cv_limit`, `apply_cv`, `logfc_cutoff`, `alpha` and `perm_n` at the top. The script creates a new folder in your working directory with a 48-page PDF, individual PNGs, CSV tables, analysis objects and session details.

- [User manual](inst/USER-GUIDE.md) · [Offline guide with 42 reference topics](https://github.com/DavidGO464/easyLipidomics/releases/download/v1.9.0/easyLipidomics-manual.html) · [Manual examples](inst/walkthrough.R)
- For Skyline, numeric matrices and Metabolomics Workbench, see [input options](inst/USER-GUIDE.md#2-choose-an-input-route). Inspect Workbench analyses separately with `combine = FALSE` before merging.
- For your own analysis, inspect `check_lipid_data()` and `processing_history()`. Use `export_results()` to save named objects and a manifest. See [saving and reproducing results](inst/USER-GUIDE.md#10-save-inspect-and-reproduce).

## What changed from lipidr?

David Guardamino Ojeda maintains easyLipidomics independently. The package retains the LipidomicsExperiment data model, core Skyline workflow and established methods including limma, ropls and fgsea. This comparison refers to lipidr 2.28.0.

| Research decision | Behavior in lipidr 2.28.0 | What easyLipidomics adds or changes |
|---|---|---|
| Can I trust this name? | Parses lipid classes and chain totals and reports unparsed names. | Keeps original and proposed names, flags partial assignments and possible overlaps, and maps supported structures to LIPID MAPS names and codes. |
| What if my class lacks a standard in this file? | The implementation uses a factor of 1 for unmatched rows. | Uses the mean of relative profiles across all standards, warns and records the fallback. This can change measured effects. |
| Which measurement enters the ranked list? | Selects the largest signed ranking statistic per repeated name and contrast. | Stops by default. For logFC, choose max, max_abs, mean or median after review. Inspect the duplicate report and resolved ranking. |
| Does my permutation setting reach fgsea? | The helper accepts nperm without forwarding it. | Passes explicit nperm to fgsea. Omitting it retains multilevel inference. |
| How do I handle missing values? | Offers seven imputation methods via imputeLCMD. | Adds optional missForest, input checks and recorded parameters. Imputation still requires a defensible missingness assumption. |
| Will a group separation generalize? | Fits exploratory multivariate models with ropls. | Adds a separate held-out workflow with training-fold preprocessing, prediction tables, VIP, S-plots and permutation diagnostics. |
| Can another researcher inspect my choices? | Provides analysis objects and plotting functions. | Adds input reports, recorded processing steps, class-focused plots and an export with data, figures, session details and checksums. |

These are implementation differences. Their value depends on your data and study design. The [original source](https://github.com/ahmohamed/lipidr), [user manual](inst/USER-GUIDE.md) and [regression tests](tests/testthat) provide context for evaluating the changes.

## Interpretation and limitations

- The default `exclude = "blank"` in `normalize_pqn()`, `normalize_istd()` and `mva()` checks the first nonempty label per sample in `sample_type`, `type`, then `group`. Only the label `blank` (ignoring case and surrounding spaces) excludes a sample. Other low totals trigger a warning. Review the run sheet before removing weak biological samples. Use an explicit logical mask for other labels.
- For `validate_mva()`, select the original raw assay. An easyOmicsCorrect output can contain global corrections even on the linear scale. The held-out workflow supports training-fold mean imputation and optional PQN and log transformation. It cannot validate earlier whole-dataset processing, missForest or ISTD. Related subjects and repeated samples require appropriate splitting.
- Review ambiguous assignments and verify standards before normalization. The logged flag means log2. State setters do not transform measurements. See the [migration and troubleshooting guidance](inst/USER-GUIDE.md#11-troubleshooting-and-reporting).

## Provenance

easyLipidomics is distributed under the [MIT License](LICENSE.md). It builds on [lipidr 2.28.0](https://bioconductor.org/packages/lipidr/) ([Bioconductor git](https://git.bioconductor.org/packages/lipidr), RELEASE_3_24, 5be389e).

- Original lipidr code © 2019 Ahmed Mohamed.
- Original contributions to easyLipidomics © 2026 David Guardamino Ojeda.

Please cite the original package alongside this derivative.

For citation details use `citation("easyLipidomics")` and cite the [original lipidr article](https://doi.org/10.1021/acs.jproteome.0c00082). Original authors are credited for upstream work. This project is independently maintained.

For structure-aware enrichment analyses, see [easyLSEA](https://github.com/DavidGO464/easyLSEA). For problems with this package, [open an issue](https://github.com/DavidGO464/easyLipidomics/issues) with a minimal example and session information.
