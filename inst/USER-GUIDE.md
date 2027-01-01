# easyLipidomics 1.9.2 | User manual

[Project](https://github.com/DavidGO464/easyLipidomics) · [Release files](https://github.com/DavidGO464/easyLipidomics/releases) · [Report a problem](https://github.com/DavidGO464/easyLipidomics/issues)

**What you will learn.** Starting from three Skyline files, identify measurements that need review, compare two diet groups, test lipid sets and export a reproducible analysis. Separate examples cover intensity matrices, standard normalization, missing values and supervised validation. The examples illustrate analysis decisions on bundled data. They do not establish that a method works best for other experiments.

**How to use this manual.** Install once, restart R and run the R blocks in sequence. The companion file [walkthrough.R](walkthrough.R) contains the executable examples. The Workbench section requires a network connection and is separate. For a fast check, stop after section 1. For a new analysis, start with the raw data in section 2. The preprocessed check dataset and the newly processed Skyline data differ slightly.

## 1. Installation and first plot

Use a current release of R with its matching Bioconductor release. Run the following in the R console. Installing from source may require Rtools on Windows, Xcode command line tools on macOS or development libraries on Linux.

~~~text
install.packages(c("BiocManager", "remotes"))
BiocManager::install("DavidGO464/easyLipidomics", ask = FALSE, update = FALSE)
BiocManager::install(c("ggrepel", "plotly", "withr", "missForest", "statmod", "BiocParallel"), update = FALSE)
~~~

The third line installs optional features. To use the downloaded R archive with dependencies in place, run `install.packages(file.choose(), repos = NULL, type = "source")` and select easyLipidomics_1.9.2.tar.gz. Use the README for the full dependency list. Start a fresh R session without lipidr or earlier development builds. They register the same S4 class.

~~~r
library(easyLipidomics)
library(SummarizedExperiment)
packageVersion("easyLipidomics")
data(data_normalized)
stopifnot(validObject(data_normalized))
print(dim(data_normalized))
previous_style <- set_lipid_theme("publication")
quick <- de_analysis(data_normalized, HighFat_water - NormalDiet_water,
                     group_col = "group")
print(plot_results_volcano(quick, highlight = "SM"))
print(volcano_summary(quick, highlight = "SM"))
~~~

Expect 278 rows and 56 samples in the bundled object. The contrast subtracts NormalDiet_water from HighFat_water. A positive coefficient corresponds to higher log2 abundance in HighFat_water. There are 26 non-standard sphingomyelin signals in this example. The plot uses the full differential table as context.

To find the files after installation, run `system.file("USER-GUIDE.md", package = "easyLipidomics")` and `system.file("walkthrough.R", package = "easyLipidomics")`. Use `help(package = "easyLipidomics")` for the function index and `?easyLipidomics::lsea` for individual arguments.

## 2. Choose an input route

### A. Skyline exports and sample metadata

Each file describes a method. Keep the exported transition identifiers and their order consistent within each method. The sample annotation table has one row per sample, identifiers in the first column and experimental variables in subsequent columns. Inspect the shipped files before adapting a new export.

~~~r
folder <- system.file("extdata", package = "easyLipidomics")
files <- list.files(folder, "data.csv$", full.names = TRUE)
clinical <- file.path(folder, "clin.csv")
print(basename(files))
print(head(read.csv(clinical)))
raw <- read_skyline(files)
raw <- add_sample_annotation(raw, clinical)
print(assayNames(raw))
print(table(raw$group))
stopifnot(identical(colnames(raw), rownames(colData(raw))))
print(plot_samples(raw, "tic"))
s <- summarize_transitions(raw, "average")
s <- standardize_lipids(s)
print(dim(s))
~~~

The total intensity chart has one panel per method. Inspect weak injections, blanks and atypical samples against the run sheet. The example uses an average over transitions. Confirm that averaging is appropriate for the transitions you quantified. Keep the original object if you need to revisit the decision.

Expect 278 feature rows and 58 samples after summarizing. There are four biological groups of 11 samples, 12 QC injections and two blanks. Feature counts can differ from the number of distinct molecular names.

### B. Numeric matrix already processed by another pipeline

Rows represent features and columns represent samples. Set unique row and column identifiers. Keep abundance columns numeric and metadata in a separate table. This independent example uses preprocessed data supplied with the package.

~~~r
m <- read.csv(file.path(folder, "brca_matrix.csv"), row.names = 1,
              check.names = FALSE)
stopifnot(all(vapply(m, is.numeric, logical(1))), !anyDuplicated(names(m)))
brca <- as_lipidomics_experiment(m, logged = TRUE, normalized = TRUE)
brca <- add_sample_annotation(brca, file.path(folder, "brca_clin.csv"))
print(table(brca$SampleType))
tg <- de_analysis(brca, Cancer - Benign, group_col = "SampleType")
print(volcano_summary(tg, highlight = "TG"))
~~~

Expect 155 TG signals in this contrast. Do not compare its effect sizes directly with the Skyline diet contrast. For unprocessed linear intensities, set both flags to FALSE. Inspect `is_logged()`, `is_normalized()` and `is_summarized()`. The corresponding setters only record a known state. They cannot transform data. Logged here means log2, not natural log.

### C. Metabolomics Workbench (optional and network dependent)

~~~text
studies <- list_mw_studies("lipid")
parts <- fetch_mw_study("ST001111", combine = FALSE, format = "txt")
lapply(parts, dim)
lapply(parts, function(z) head(as.data.frame(colData(z))))
json_parts <- fetch_mw_study("ST001111", combine = FALSE, format = "json")
local_parts <- read_mwTab(file.choose(), combine = FALSE)
~~~

Use a study ID (ST) or an analysis ID (AN). Keep analyses separate until you have checked sample identifiers, order, measured quantities, polarity, units, missing-value codes and transformations. To diagnose a failure, save a public response, inspect the returned ID and read the local file separately. A successful download can still contain an error page. Compare text and JSON identifiers, feature counts and matched values before considering them interchangeable. Use `read_mw_datamatrix()` for a data matrix export. Availability and format vary by study.

## 3. Review sample and feature quality

~~~r
audit <- check_lipid_data(s, group_col = "group")
print(audit$summary)
print(audit$checks)
print(lipid_report(s, "pending"))
print(lipid_report(s, "duplicates"))
print(lipid_report(s, "overlap"))
qc_pass <- filter_by_cv(s, cv.cutoff = 20, qc = s$group == "QC")
print(nrow(qc_pass))
~~~

In the bundled raw workflow expect 29 missing measurements, 24 zeros, 10 standard rows and one pending name. Inspect where missing values occur. Review failed flags individually. A passing ID check cannot establish that a tube was labeled correctly.

The example screens QC replicates on the linear scale and keeps 260 of 278 rows with finite CV at or below 20%. This cutoff is illustrative. The subsequent example keeps all rows to reproduce the displayed figures. To apply a prespecified QC rule, subset **features** of the full experiment using stable row IDs, for example `s[rownames(s) %in% rownames(qc_pass), ]`. Verify the identifiers and check whether standards needed for normalization remain. Avoid filtering by variation across biological groups as if they were technical replicates.

## 4. Interpreting names and chemical resolution

~~~r
ids <- c("PC 34:1", "PC 16:0/18:1", "TAG(16:0_18:1_18:2)",
         "PC P-16:0/14:0", "PC O-30:0", "PI 34:1p", "unknown")
ann <- annotate_lipids(ids, no_match = "ignore", detailed = TRUE)
print(ann[, c("Molecule", "Class", "total_carbons", "total_double_bonds",
              "Category", "Main_class", "Subclass_code")])
print(lipid_report(ids, "pending"))
~~~

| Label | Reading and limits |
|---|---|
| PC 34:1 | Sum composition only. It cannot establish which chains are present. |
| PC 16:0/18:1 | The annotated chains total 34 carbons and one double bond. Treat positional information as a claim of the input annotation. |
| TAG(16:0_18:1_18:2) | TG totals 52 carbons and three double bonds. The underscore leaves chain positions unspecified. |
| PC P-16:0/14:0 | The shorthand totals 30:0. The vinyl ether is represented by P- separately. The supported subclass is GP0103. |
| PC O-30:0 | The mapping leaves the specific subclass unresolved. |

Inspect original_name, proposed_name, reason and class_conflict before editing. For approved proposals, pass exact original names to `standardize_lipids(x, approve = ...)`. Use `non_parsed_molecules()` to inspect parsing failures and `update_molecule_names()` for curated corrections. Review before calling `remove_non_parsed_molecules()`. A name that parses can still be wrong. LIPID MAPS labels come from a partial local mapping. No spectrum or structural identity is confirmed by a name match.

### Choosing an annotation engine and double-bond convention

Native parsing is the default. For a second interpretation, install the optional Bioconductor package with `BiocManager::install("rgoslin")`. Choose `engine = "rgoslin"` to project the external normalized name into the supported easyLipidomics schema, or `engine = "consensus"` to compare both readings of the input. Neither setting changes stored experiment annotations. With an experiment, use `detailed = TRUE`. The current Molecule is parsed, while original_name and recorded standard flags are retained.

~~~r
panel <- c("PC P-16:0/14:0", "PE(P-34:1)", "PE O-36:5", "PC 34:1p")
ann <- annotate_lipids(panel, "ignore", detailed = TRUE)
ann[, c("Molecule", "linkage_type", "db_shorthand", "db_vinyl", "db_chain_cc")]
lipid_report(panel, "requires_review")
if (requireNamespace("rgoslin", quietly = TRUE)) {
  audit <- annotate_lipids(panel, "ignore", TRUE, engine = "consensus")
  print(audit[, c("Molecule", "comparison", "native_db", "goslin_name", "goslin_db")])
}
~~~

| Input | Shorthand | Vinyl | Chain C=C | Interpretation |
|---|---:|---:|---:|---|
| PC P-16:0/14:0 | 0 | 1 | 1 | P- encodes one vinyl bond separately. |
| PE(P-34:1) | 1 | 1 | 2 | A sum cannot identify the individual chains. |
| PE O-36:5 | 5 | NA | 5 | The sum includes any vinyl contribution. The ether type needs review. |
| PC 34:1p | 1 | NA | NA | Verify the vendor suffix before analysis. |

The legacy total_cs and total_double_bonds retain shorthand counts. Chain C=C includes reported sphingoid-base unsaturation. It excludes sterol and headgroup bonds and cannot isolate fatty acyl unsaturation. Unknown or modified structures can return NA. See the [shorthand recommendations](https://pmc.ncbi.nlm.nih.gov/articles/PMC7328668/).

Inspect comparison for agreement, convention_harmonized, native_only, rgoslin_only, conflict or unresolved. Agreement concerns composition, including comparable chain lists. It does not establish positional or stereochemical identity. A supported single-engine result is retained for review in consensus mode. Disagreements and unsupported projections leave analytical totals missing. Inspect goslin_name, goslin_db, goslin_mass, goslin_formula, goslin_level, goslin_version and goslin_message. External mass and formula are parser outputs. Do not substitute them for measured m/z. Review requires_review before using any result. Save the original labels and approval decisions.

## Comparing richness and relative signal in 1.8.0

Use `plot_lipid_composition()` to compare shares across classes. Use `plot_lipid_bubble()` to inspect intact lipid carbon and double-bond totals within a class. These plots use the selected assay and do not run a statistical test.

```r
library(easyLipidomics)
data(data_normalized)
lipid_report(data_normalized, "overlap")
plot_lipid_composition(data_normalized, metric = "both",
  duplicates = "exclude", backtransform = TRUE)
plot_lipid_bubble(data_normalized, metric = "both", classes = c("PC", "PE", "Cer"),
  duplicates = "exclude", backtransform = TRUE, db_convention = "shorthand")
```

- **Richness** counts distinct retained annotations with positive signal in at least one sample of each group. A class chart gives percentages. A bubble shows a count. Compare groups with similar sampling depth. Imputation can inflate apparent richness.
- **Relative signal** averages sample percentages. Class charts divide each class signal by all retained signal in each sample. Bubble charts divide each carbon and double-bond cell by its class total in that sample. Peak areas depend on instrument response. They do not establish molar composition.
- **Both** uses the same features for the two metrics. In the paired bubble legend the first number is the count and the second is the percentage corresponding to that circle area. The size scales are shared across groups within each metric.
- Use `group_col = "group"` for comparisons. The default excludes QC and blank labels in group or the selected column. Specify `exclude_groups` for other labels. Standards, partial annotations and class conflicts are removed. Audit ether assignments separately. The default requires manual resolution of repeated or overlapping labels. The example excludes every flagged row.
- Use linear intensities. Only set `backtransform = TRUE` for verified log2 values without offsets. For incomplete data, the explicit option `missing_values = "exclude"` removes affected features from every group. Undefined signal denominators stop the calculation.
- Class charts support `type = "donut"`, `"pie"`, `"bar"` and `"stacked"`. Choose `level = "Category"`, `"Main_class"` or `"Subclass"` for the local hierarchy. Set `top_n` to combine smaller classes into Other using the same selection in every panel. Bubble charts also accept `db_convention = "chain_cc"` for supported chain C=C counts.
- For a plot named p, export `p$data` or use `return_data = TRUE`. With both metrics, filter on metric before summing the repeated context columns. Inspect `attr(p, "audit")` for retained samples, row exclusions and review flags. These two functions return static ggplots even in interactive mode.

The installed `composition-demo.R` script uses the original linear Skyline areas. It writes four PNG files and their CSV tables into the working directory. Run it from an empty folder with `source(system.file("composition-demo.R", package="easyLipidomics"))`.

## 5. Normalize once and document the reference

### Review blank labels before normalization

The default `exclude = "blank"` in `normalize_pqn()`, `normalize_istd()` and `mva()` checks the first nonempty label per sample in `sample_type`, `type`, then `group`. Only the label `blank` (ignoring case and surrounding spaces) excludes a sample. Other low totals trigger a warning. Review the run sheet before removing weak biological samples. Use an explicit logical mask for other labels.

A retained column with no positive measured signal cannot be normalized.
Check missing values and instrument failures. To reproduce the old TIC rule
on a linear assay, pass this mask as `exclude` instead of the default.
For log2 assays convert to linear intensities first.

```r
tic <- colSums(assay(s, "Area"), na.rm = TRUE)
legacy_mask <- tic == 0 | tic < median(tic) / 50
colnames(s)[legacy_mask]
```

### PQN for the worked example

~~~r
exclude <- s$group %in% c("QC", "blank")
d <- normalize_pqn(s, exclude = exclude, log = TRUE)
print(dim(d))
print(processing_history(d))
stopifnot(ncol(d) == 44, all(is.finite(assay(d, "Area"))))
~~~

Here exclusion removes columns from the result. The remaining 44 biological samples define the reference. PQN computes each feature's mean across retained samples, uses positive finite references for nonstandard rows, divides each sample by those references and takes the median quotient as its dilution factor. The intensity is divided by this factor before logging. All rows, including standards, are scaled by the resulting factor. Set `exclude_istd = FALSE` to include flagged standards in the median as in 1.9.1. Inspect `rowData(s)$istd` first. Large coordinated biological shifts can influence the reference. Check the recorded factors and experimental design.

Missing entries are retained with a warning. Resolve negative or infinite values upstream. A positive intensity below 1 can yield a negative log2 value. A zero cannot be log transformed. Use `log = FALSE` if the intended output is linear and review zeros explicitly. Do not silently add a constant.

### Internal standards as an alternative

~~~r
signals <- rbind(c(10, 20, 30), c(20, 40, 60), c(30, 60, 90))
dimnames(signals) <- list(c("PC 31:1", "PC 34:1", "PE 36:2"), c("A","B","C"))
tiny <- as_lipidomics_experiment(signals)
rowData(tiny)$istd <- c(TRUE, FALSE, FALSE)
corrected <- normalize_istd(tiny, log = FALSE)
print(assay(corrected))
stopifnot(all(abs(assay(corrected)[3, ] - 60) < 1e-8))
~~~

The PE row intentionally lacks a matched standard. Expect a warning. Each standard is divided by its own mean. The matching rule uses class and file. With no match, the average relative profile across all standards is used. Here the single relative profile is 0.5, 1, 1.5. Dividing the PE intensities by that profile gives 60, 60, 60. Review `processing_history(corrected, detailed = TRUE)`. A substitute profile may be chemically inappropriate. Standards must be complete and positive.

## 6. Handle missing values explicitly

The main Skyline workflow has no missing biological intensities after exclusion. This separate illustration masks one value and checks that the observed measurements are retained.

~~~r
masked <- d
assay(masked, "Area")[1, 1] <- NA_real_
filled <- impute_na(masked, method = "knn", K = 5)
observed <- !is.na(assay(masked, "Area"))
stopifnot(is.finite(assay(filled, "Area")[1, 1]),
          all(assay(filled, "Area")[observed] == assay(d, "Area")[observed]))
print(c(observed = assay(d, "Area")[1, 1],
        estimated = assay(filled, "Area")[1, 1]))
~~~

This checks behavior on one entry. It cannot rank imputation methods. Choose based on the measurement process and evaluate sensitivity to assumptions.

| Method | What to check |
|---|---|
| knn, svd | Specify a positive integer K. For SVD it must be smaller than both dimensions. |
| mle | Requires more rows than columns and enough variation. Some missing patterns exceed the underlying integer representation. |
| QRILC, minDet, minProb | Consider whether low abundance and censoring plausibly explain missingness. Check scale and set a seed for stochastic methods. |
| zero | Inserts zero on the current scale. On log2 data zero corresponds to linear intensity one. |
| missForest | Optional. Install missForest >= 1.6.1 and withr. Use `impute_na(masked, method = "missForest", seed = 42)`. Samples are observations. Inspect processing history and out-of-bag diagnostics. |

Entirely missing rows or columns require explicit decisions. Do not impute all samples together before estimating held-out performance.

## 7. Estimate differences between groups

~~~r
de <- de_analysis(d, HighFat_water - NormalDiet_water, group_col = "group")
print(head(de[, c("Molecule","logFC","P.Value","adj.P.Val")]))
volcano <- plot_results_volcano(de, highlight = "SM",
                                logFC.cutoff = 1, p.cutoff = 0.05)
print(volcano)
sm <- volcano_summary(de, highlight = "SM", logFC.cutoff = 1, p.cutoff = 0.05)
print(sm)
stopifnot(nrow(de) == 268, sm$n == 26, sm$higher == 10, sm$lower == 0)
~~~

The example fits the group model to the retained samples and tests the named contrast. A logFC of +1 is a twofold increase, while −1 is a halving. The volcano uses strict thresholds of adjusted P below 0.05 and absolute logFC above 1. Highlighting colors the whole class. Filled symbols satisfy both criteria and hollow symbols show the rest of the class. Altering a display cutoff does not refit the model.

Here 10 of 26 SM signals meet the criteria in the positive direction. The median across all 26 is approximately +0.68. That median describes the class. It is not a class-level significance test. Both differential functions remove internal standards before model fitting and BH correction. Set `exclude_istd = FALSE` to reproduce the previous behavior. Check `attr(de, "fit_settings")` for excluded IDs.

### An explicit design

~~~r
design <- model.matrix(~ 0 + group, data = as.data.frame(colData(d)))
stopifnot(identical(rownames(design), colnames(d)),
          qr(design)$rank == ncol(design))
colnames(design) <- sub("^group", "", colnames(design))
explicit <- de_design(d, design, HighFat_water - NormalDiet_water)
stopifnot(isTRUE(all.equal(de$logFC, explicit$logFC, tolerance = 1e-7)))
~~~

Use covariates only when supported by your study design. Check rank, reference levels, residual degrees of freedom and sample order. A coefficient in a no-intercept model may be a group mean. Specify the desired contrast. If batch and disease groups are perfectly confounded, the data cannot separate their effects.

## 8. Test lipid sets with a declared background

See [the statistical workflow](robustness-demo.R) for an executable example. Prespecify the question and eligible background before examining the results.

| Choice | Interpretation |
|---|---|
| `method="fgsea"` | Exploratory preranked analysis. Random feature sets do not preserve dependence among co-regulated lipids. |
| `method="camera"` | Competitive test against other eligible lipids with residual correlation estimated per set. Estimates can be unstable for small sets. |
| `method="fry"` | Self-contained test of change in a set. The directional and mixed-direction hypotheses have separate BH families. |
| `within_class=TRUE` | Analyze intact carbon or unsaturation groups inside each class. For competitive methods the background becomes the other eligible lipids in that class. |

For CAMERA and FRY, fit a one-degree-of-freedom contrast with `keep_model=TRUE`. This retains sample-level measurements in the returned object, also reachable through enrichment results. Do not share the RDS without checking its contents. Preserve feature IDs and model attributes when subsetting. Missing intensities require review. Resolve duplicates before fitting. Both methods refit the selected matrix with the design and contrast. Differential `trend` and `robust` options affect moderated t statistics but do not transfer to these separate tests. Neither method reports an NES.

Use `min_size=5` for a common limit or, for example, `min_size=c(total_cl=4,total_cs=5)` with within-class sets. The compatibility default is two. Size is counted after exclusions. Adjustments span tested sets across classes and collections separately for each contrast. They do not cover repeated analysis choices.

For technical CV use `qc` on `filter_by_cv()` or `plot_molecules()`. Filtering retains all columns. For PQN choose `reference="mean"` (default), `"median"` or `"qc"` with the same sample mask. QC reference medians use retained QC samples. Exclude blanks during normalization and remove QC columns afterwards. Review reference sample IDs, factors and unusable features using `processing_history(x, TRUE)`.


~~~r
a <- lipid_report(d[!rowData(d)$istd, ])
stopifnot(identical(as.character(a$Molecule), as.character(de$Molecule)))
eligible <- a$status == "parsed" & !a$possible_overlap & !a$istd
print(table(eligible))
set.seed(2601)
en <- lsea(de[eligible, ], rank.by = "logFC", duplicates = "error",
           BPPARAM = BiocParallel::SerialParam())
print(head(en[, c("set", "size", "NES", "padj")]))
print(attr(en, "duplicate_report"))
sets_plot <- plot_enrichment(attr(en, "ranked_data"), significant_lipidsets(en))
print(sets_plot)
~~~

This example retains 261 rows and tests 30 sets in the reference run. The eligibility rule is specific to this example. It conservatively excludes flagged overlaps. An alternative is to curate the analytical features first. Include eligible nonsignificant lipids in the ranking. Filtering to significant hits before enrichment would change the background.

The default families are class, total carbon count and total unsaturation. Optional collections include Category, Main_class and Subclass. Unassigned labels do not form new sets. Positive normalized enrichment scores (NES) indicate concentration toward the positive end of a signed ranking. Inspect adjusted probabilities, set sizes and contributions together. A warning about tied ranks is expected here. Ordering ties can change results. Report seeds, input order, versions and any sensitivity analyses.

### What happens when names repeat?

For two identical names with logFC values −3 and +1 in one contrast, these are the options.

| duplicates | Result | Interpretation |
|---|---|---|
| error | Stop | Default. Review identity before continuing. |
| max | +1 | Largest signed value, matching the original selection rule. |
| max_abs | −3 | Largest magnitude, preserving sign. First input row wins a tie. |
| mean | −1 | Arithmetic mean on the log scale. |
| median | −1 | Median on the log scale. |

These strategies summarize signed rankings. They do not recompute adjusted probabilities or resolve conflicting annotations. Opposing signs deserve review. Exact repeats differ from possible overlap between a sum composition and a chain assignment. Use `allow_overlap = TRUE` only when distinct measurements have been verified. Record that decision.

Omitting nperm uses multilevel fgsea. Passing `nperm = 10000` explicitly selects the simple permutation algorithm. A method change can alter estimates. Choose it before inspecting results. Unsigned P value rankings are rejected. Use `rank.by = "t"` for the signed moderated statistic, or the default signed logFC for an effect-size ranking.

### Changing the grouping

The defaults pool linkage types within Class and use shorthand counts. To count vinyl bonds and split the class sets, use the following example. The eight log fold changes are artificial and illustrate membership only.

~~~r
ids <- c("PC P-16:0/14:0", "PC P-18:0/14:0", "PC 34:0", "PC 36:0",
         "PE 34:1", "PE 36:1", "PE 38:2", "PE 40:2")
demo_de <- as.data.frame(annotate_lipids(ids, detailed = TRUE))
demo_de$contrast <- "Demo"
demo_de$logFC <- c(4, 3, -3, -4, 1, -2, 2, -1)
set.seed(43)
demo_en <- lsea(demo_de, db_convention = "chain_cc", stratify_linkage = TRUE,
                BPPARAM = BiocParallel::SerialParam())
attr(demo_en, "sets")[c("Class_PC P-", "total_cs_1")]
plot_enrichment(attr(demo_en, "ranked_data"), significant_lipidsets(demo_en), "unsat")
plot_chain_distribution(demo_de, db_convention = "chain_cc", stratify_linkage = TRUE)
plot_trend(demo_de, "unsat", db_convention = "chain_cc", stratify_linkage = TRUE)
~~~

The first set has two members and the second has four. The same options work in gen_lipidsets. Class labels split into unmarked, P-, O- and unresolved ether groups where applicable. Length and unsaturation sets remain pooled. The selected count occupies total_cs in ranked_data only. Inspect db_shorthand and the untouched de.results attribute. Unknown counts omit a feature from unsaturation sets while retaining it in the ranking. Splitting can drop groups below min_size and change multiplicity adjustment. Specify the convention before testing. Use the corresponding ranked_data for plotting resolved duplicates. Trend groups with fewer than six distinct x values or unstable local fits display points only.

## 9. Explore variation and evaluate supervised models

~~~r
groups <- c("HighFat_water", "NormalDiet_water")
pca <- mva(d, method = "PCA")
print(plot_mva(pca))
set.seed(2601)
opls <- mva(d, method = "OPLS-DA", group_col = "group",
            groups = groups, permI = 99)
print(plot_mva(opls, metrics = TRUE))
print(plot_vip(opls))
print(plot_splot(opls, positive_class = groups[1]))
print(plot_permutation(opls, "simca"))
~~~

PCA describes variation in X. PCoA is available with `method = "PCoA"`. Inspect scores for batch effects and outliers before considering group separation. The exploratory fit excludes internal standards and automatically drops samples with total intensity zero or below 1/50 of the median total on the linear scale. Verify which samples remain. Very low-signal biological samples may be excluded.

For OPLS-DA, the predictive and orthogonal axes have different roles. R²X and R²Y summarize fitted variation. Q² is internal. A VIP ranking measures contribution to this model. An S-plot relates covariance to correlation with the predictive component. Confirm class orientation with the named positive group. Permutations compare the fit with shuffled labels under an exchangeability assumption. The 99 permutations here illustrate the display. A visually clean separation, a VIP threshold or a favorable permutation plot alone cannot establish generalization.

### Held-out assessment starts from linear data

~~~r
cv <- validate_mva(s, group_col = "group", method = "PLS-DA",
                   groups = groups, folds = 5, repeats = 3, seed = 2601)
print(cv$metrics)
stopifnot(nrow(cv$predictions) == 66,
          all(table(cv$predictions$iteration, cv$predictions$sample) == 1))
~~~

There are 22 samples in this pair of groups. Each is held out once per repeat, giving 66 predictions from 22 independent units if the samples are independent. Repeats are not additional subjects. Use the original assay before easyOmicsCorrect. The check rejects its returned assays, including linear outputs, while leaving the original assay available. Metadata cannot identify unrecorded processing. The function estimates preprocessing within each training split, including optional PQN, mean imputation and variance filtering. Scaling is fitted by the model. The workflow does not validate prior whole-dataset feature selection, ISTD normalization or missForest. For repeated visits use `block = "subject_id"` with a subject column in colData. Metrics weight samples equally. The outer folds hold subjects out together. Internal ropls diagnostics do not use these folds. Hyperparameter selection needs nested validation or independent data.

## 10. Save, inspect and reproduce

~~~r
out <- tempfile("easyLipidomics-results-")
export_results(list(DE = de, enrichment = en, volcano = volcano,
                    class_plot = sets_plot, validation = cv), out)
print(out)
print(list.files(out))
saved <- readRDS(file.path(out, "results.rds"))
stopifnot(identical(saved$DE, de))
manifest <- read.csv(file.path(out, "manifest.csv"))
stopifnot(all(manifest$md5 == unname(tools::md5sum(file.path(out, manifest$file)))))
options(previous_style)
~~~

The temporary directory can disappear when R closes. For a permanent export, set out to a new path inside your project before exporting. Keep the complete RDS alongside tables, figures, session details and the manifest. Record input file versions, exclusions, group coding and random seeds. Processing history covers only operations the package records. Inspect exports for sample identifiers before sharing.

The publication style affects subsequently created figures. Use `set_lipid_theme("default")` to return to the original style. Other options include `grid = FALSE` and `size = 12`. Use `use_interactive_graphics(TRUE)` with plotly installed for supported interactive views. Switch it off before exporting static plots.

## 11. Troubleshooting and reporting

| Observation | First checks |
|---|---|
| Installation fails while compiling BiocParallel on Linux | Review the first compiler error. Check that the R and Bioconductor releases match with `BiocManager::valid()`. Report the compiler error and installed versions of BiocParallel and BH. Use a clean library to reproduce the failure. |
| S4 class is ambiguous | Restart without restoring a workspace. Load only easyLipidomics and recreate objects from the inputs. |
| A name is partial or unresolved | Inspect the suffix, linkage and original vendor annotation. Record the rationale for any correction. |
| Sample numbers changed | Check exclusions, missing metadata, blank detection and group selection. Compare identifiers, not just dimensions. |
| An enrichment plot is empty | Inspect eligible rows, exact repeats, possible overlaps, set sizes and adjusted probabilities. Report a null result if no set passes. |
| Different simulated probabilities | Compare seeds, tied ranks, algorithms, parallel backends and package versions. |
| Supervised fit fails | Check group replication after filtering, missingness, zero variance and the number of requested components. |

For support, include a minimal simulated example, `sessionInfo()`, the exact command and full warning or error. Remove sensitive sample information. Use `citation("easyLipidomics")` and acknowledge the [original lipidr publication](https://doi.org/10.1021/acs.jproteome.0c00082). This MIT-licensed project derives from lipidr 2.28.0 and is maintained independently.
