# easyLipidomics figure gallery

[Return to the package](../README.md) · [Download the R script](https://raw.githubusercontent.com/DavidGO464/easyLipidomics/main/gallery/all-plots.R) · [User manual](../inst/USER-GUIDE.md)

Run [all-plots.R](all-plots.R) in a fresh R session with easyLipidomics 1.8.0. Use **Source** in RStudio. The script uses bundled data and creates a new directory under `getwd()` with a PDF, individual PNGs, analysis objects, session details and CSV tables. Type `names(plots)` to see the available figures, then `print(plots$opls_scores)` to reopen one.

The numbers below match PDF pages. Figures are grouped by topic. Select a figure to see it at full resolution. Plots 5 and 45–48 use ggplot2 to show intermediate calculations or model outputs. The other plots use the package's plotting functions.

[Sample quality and technical variation](#sample-quality-and-technical-variation) · [Normalization and missing values](#normalization-and-missing-values) · [Lipid annotation](#lipid-annotation) · [PCA and PCoA](#pca-and-pcoa) · [PLS-DA](#pls-da) · [OPLS-DA and held-out predictions](#opls-da-and-held-out-predictions) · [Differential analysis](#differential-analysis) · [Chain composition and trends](#chain-composition-and-trends) · [Lipid set enrichment](#lipid-set-enrichment)

## Sample quality and technical variation

### 01 · Total signal before processing

All injections, including blanks and QC. Each panel is a Skyline method.

[![Total signal before processing](figures/01_raw_tic.png)](figures/01_raw_tic.png)

### 02 · Pooled QC injections

Compare medians and spread across replicate QC injections.

[![Pooled QC injections](figures/02_qc_samples.png)](figures/02_qc_samples.png)

### 03 · QC distributions by lipid class

Pooled QC samples only.

[![QC distributions by lipid class](figures/03_qc_classes.png)](figures/03_qc_classes.png)

### 04 · QC variability by class

Inspect variation within classes before filtering.

[![QC variability by class](figures/04_qc_class_sd.png)](figures/04_qc_class_sd.png)

### 05 · Technical variation across all features

260 of 278 pass the 20.0% cutoff. Undefined CVs fail.

[![Technical variation across all features](figures/05_qc_all_cv.png)](figures/05_qc_all_cv.png)

### 06 · QC features with the highest CV | cv

The same 15 features are shown in each view. CV is calculated on linear intensities.

[![QC features with the highest CV | cv](figures/06_qc_molecules_cv.png)](figures/06_qc_molecules_cv.png)

### 07 · QC features with the highest CV | sd

The same 15 features are shown in each view. CV is calculated on linear intensities.

[![QC features with the highest CV | sd](figures/07_qc_molecules_sd.png)](figures/07_qc_molecules_sd.png)

### 08 · QC features with the highest CV | boxplot

The same 15 features are shown in each view. CV is calculated on linear intensities.

[![QC features with the highest CV | boxplot](figures/08_qc_molecules_boxplot.png)](figures/08_qc_molecules_boxplot.png)


## Normalization and missing values

### 09 · Biological samples before PQN | tic

Same features and 44 biological samples. Check axis scales across panels.

[![Biological samples before PQN | tic](figures/09_before_tic.png)](figures/09_before_tic.png)

### 11 · Biological samples after PQN | tic

Same features and 44 biological samples. Check axis scales across panels.

[![Biological samples after PQN | tic](figures/11_after_tic.png)](figures/11_after_tic.png)

### 10 · Biological samples before PQN | boxplot

Same features and 44 biological samples. Check axis scales across panels.

[![Biological samples before PQN | boxplot](figures/10_before_boxplot.png)](figures/10_before_boxplot.png)

### 12 · Biological samples after PQN | boxplot

Same features and 44 biological samples. Check axis scales across panels.

[![Biological samples after PQN | boxplot](figures/12_after_boxplot.png)](figures/12_after_boxplot.png)

### 45 · PQN | paired sample medians

All biological samples. Changes in overall intensity need biological interpretation.

[![PQN | paired sample medians](figures/45_paired_pqn.png)](figures/45_paired_pqn.png)

### 46 · Internal standard | unmatched class

Illustration only. With one PC standard the relative factors are 0.5, 1 and 1.5.

[![Internal standard | unmatched class](figures/46_standard_example.png)](figures/46_standard_example.png)

### 47 · KNN | reconstructing masked values

Random 1% mask, K = 5. This illustration does not compare methods or model detection limits.

[![KNN | reconstructing masked values](figures/47_masked_knn.png)](figures/47_masked_knn.png)


## Lipid annotation

### 13 · Measured features by Class

Counts describe the selected feature rows, including measured standards.

[![Measured features by Class](figures/13_counts_Class.png)](figures/13_counts_Class.png)

### 14 · Measured features by Category

Counts describe the selected feature rows, including measured standards.

[![Measured features by Category](figures/14_counts_Category.png)](figures/14_counts_Category.png)

### 15 · Measured features by Main class

Counts describe the selected feature rows, including measured standards.

[![Measured features by Main class](figures/15_counts_Main_class.png)](figures/15_counts_Main_class.png)

### 16 · Measured features by Subclass

Counts describe the selected feature rows, including measured standards.

[![Measured features by Subclass](figures/16_counts_Subclass.png)](figures/16_counts_Subclass.png)


## PCA and PCoA

### 17 · PCA | diet

All four biological groups. Color shows diet.

[![PCA | diet](figures/17_pca.png)](figures/17_pca.png)

### 18 · PCoA | experimental groups

Distances between the retained biological samples.

[![PCoA | experimental groups](figures/18_pcoa.png)](figures/18_pcoa.png)


## PLS-DA

### 19 · PLS-DA | scores

HighFat_water versus NormalDiet_water | Internal model metrics.

[![PLS-DA | scores](figures/19_pls_scores.png)](figures/19_pls_scores.png)

### 20 · PLS-DA | loadings

Colors indicate lipid class.

[![PLS-DA | loadings](figures/20_pls_loadings.png)](figures/20_pls_loadings.png)

### 21 · PLS-DA | VIP ranking

VIP is a model importance measure, not a significance test.

[![PLS-DA | VIP ranking](figures/21_pls_vip.png)](figures/21_pls_vip.png)

### 22 · PLS-DA | VIP heatmap

HighFat_water versus NormalDiet_water

[![PLS-DA | VIP heatmap](figures/22_pls_heatmap.png)](figures/22_pls_heatmap.png)


## OPLS-DA and held-out predictions

### 23 · OPLS-DA | scores

HighFat_water versus NormalDiet_water | Internal model metrics.

[![OPLS-DA | scores](figures/23_opls_scores.png)](figures/23_opls_scores.png)

### 24 · OPLS-DA | loadings

Colors indicate lipid class.

[![OPLS-DA | loadings](figures/24_opls_loadings.png)](figures/24_opls_loadings.png)

### 25 · OPLS-DA | VIP ranking

VIP is a model importance measure, not a significance test.

[![OPLS-DA | VIP ranking](figures/25_opls_vip.png)](figures/25_opls_vip.png)

### 26 · OPLS-DA | VIP heatmap

HighFat_water versus NormalDiet_water

[![OPLS-DA | VIP heatmap](figures/26_opls_heatmap.png)](figures/26_opls_heatmap.png)

### 27 · OPLS-DA | predictive and orthogonal VIP

HighFat_water versus NormalDiet_water

[![OPLS-DA | predictive and orthogonal VIP](figures/27_opls_orthogonal.png)](figures/27_opls_orthogonal.png)

### 28 · OPLS-DA | S-plot

Positive group: HighFat_water. Unit variance scaling can produce an almost straight line.

[![OPLS-DA | S-plot](figures/28_opls_splot.png)](figures/28_opls_splot.png)

### 29 · OPLS-DA | null distributions

99 permutations. Assess exchangeability before interpreting these diagnostics.

[![OPLS-DA | null distributions](figures/29_opls_distribucion.png)](figures/29_opls_distribucion.png)

### 30 · OPLS-DA | label similarity

99 permutations. Assess exchangeability before interpreting these diagnostics.

[![OPLS-DA | label similarity](figures/30_opls_similitud.png)](figures/30_opls_similitud.png)

### 31 · OPLS-DA | SIMCA-style regression

99 permutations. Assess exchangeability before interpreting these diagnostics.

[![OPLS-DA | SIMCA-style regression](figures/31_opls_simca.png)](figures/31_opls_simca.png)

### 48 · OPLS-DA | held-out predictions

First five-fold repeat, 22 samples. Internal validation on this dataset only.

[![OPLS-DA | held-out predictions](figures/48_held_out.png)](figures/48_held_out.png)


## Differential analysis

### 32 · Differential abundance | diet

HighFat_water versus NormalDiet_water | Adjusted P < 0.05 and |log2 FC| > 1

[![Differential abundance | diet](figures/32_volcano.png)](figures/32_volcano.png)

### 33 · Volcano | class colors

HighFat_water versus NormalDiet_water

[![Volcano | class colors](figures/33_volcano_class.png)](figures/33_volcano_class.png)

### 34 · Volcano | sphingomyelins

HighFat_water versus NormalDiet_water | Adjusted P < 0.05 and |log2 FC| > 1

[![Volcano | sphingomyelins](figures/34_volcano_SM.png)](figures/34_volcano_SM.png)

### 44 · Separate example | triglycerides

BRCA dataset: Cancer versus Benign | Adjusted P < 0.05 and |log2 FC| > 1

[![Separate example | triglycerides](figures/44_volcano_TG.png)](figures/44_volcano_TG.png)


## Chain composition and trends

### 35 · Carbon count and unsaturation

Signed log2 fold changes for eligible features.

[![Carbon count and unsaturation](figures/35_chain_grid.png)](figures/35_chain_grid.png)

### 36 · Trend by carbon count

Descriptive trends for the selected contrast.

[![Trend by carbon count](figures/36_trend_length.png)](figures/36_trend_length.png)

### 37 · Trend by double bonds

Descriptive trends for the selected contrast.

[![Trend by double bonds](figures/37_trend_unsat.png)](figures/37_trend_unsat.png)


## Lipid set enrichment

### 38 · Enrichment | class

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | class](figures/38_enrichment_class.png)](figures/38_enrichment_class.png)

### 39 · Enrichment | length

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | length](figures/39_enrichment_length.png)](figures/39_enrichment_length.png)

### 40 · Enrichment | unsat

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | unsat](figures/40_enrichment_unsat.png)](figures/40_enrichment_unsat.png)

### 41 · Enrichment | Category

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | Category](figures/41_enrichment_Category.png)](figures/41_enrichment_Category.png)

### 42 · Enrichment | Main class

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | Main class](figures/42_enrichment_Main_class.png)](figures/42_enrichment_Main_class.png)

### 43 · Enrichment | Subclass

Set-level adjusted P < 0.05 across six collections. Boxes show individual log2 fold changes.

[![Enrichment | Subclass](figures/43_enrichment_Subclass.png)](figures/43_enrichment_Subclass.png)


## Richness and signal

Run [composition-demo.R](../inst/composition-demo.R) separately in an empty directory to generate these four figures and their CSV tables. The example uses 44 biological samples. Each sample contributes equally to mean signal shares.

![Composition by class](figures/composition.png)

![Intact lipid composition and signal within three classes](figures/bubbles.png)

![Class shares by group](figures/groups.png)

![Within-class signal across four groups](figures/group_bubbles.png)
