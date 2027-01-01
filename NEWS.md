# easyLipidomics 1.9.2

- `validate_mva()` checks the selected assay's processing history and
  easyOmicsCorrect metadata. Select the original raw assay for validation.
  Recheck predictions made from globally processed inputs.
- `normalize_pqn()` excludes flagged internal standards when estimating
  factors and retains them in the scaled assay. Use `exclude_istd = FALSE`
  for the earlier calculation. Revisit analyses with standards in the input.
- The default blank filter in both normalization functions and `mva()`
  uses sample labels. Low signal alone prompts review. Check sample IDs
  and group sizes when repeating earlier analyses. The user guide shows
  how to reproduce the previous total-intensity filter.

# easyLipidomics 1.9.1

- `export_results()` now requires an explicit output directory. Existing files and directories remain protected.
- Reject Workbench downloads when any returned analysis has a different requested study or analysis ID. Both text and JSON are checked before combining measurements.
- Restore the caller's random number state during supervised validation with withr. Model settings and public function signatures are unchanged.
- Add offline guides on ether lipids and testing lipid classes, and record the source of the example data.
- Use the supported label border argument for each ggplot2 version in supervised score plots.
- Check optional plotting examples conditionally and run enrichment examples on one worker.
- Add cross-version, scientific regression and easyOmicsCorrect integration checks.

# easyLipidomics 1.9.0

- Exclude standards before differential fitting by default. Use exclude_istd=FALSE for the earlier universe. Optional trend and robust empirical Bayes moderation are available.
- Use signed logFC (default) or moderated t for fgsea. Unsigned raw and adjusted P rankings now fail with migration instructions.
- Add CAMERA with estimated within-set correlation and FRY with directional and mixed results. Request keep_model=TRUE for these tests.
- Allow collection-specific set sizes and within-class analyses. Adjust across tested sets per contrast.
- Support QC masks for feature plots and CV filtering and mean, median or QC-median PQN references.
- Hold subjects out together with validate_mva(block=...) and report imputed cells in each partition.

# easyLipidomics 1.8.1

- English diagnostics retain previous function, argument and option names as aliases.
- Report sample exclusions, standards, imputed cells and input scale. Inspect the preprocessing element of multivariate results.
- Label integrated peak-area shares and flag multiple acquisition files.
- Replace the inherited ellipse helper with a directly parameterized score contour.
- Update package attribution and test Skyline import and transition summaries.

# easyLipidomics 1.8.0

- Compare annotated richness and sample-level signal shares across classes or intact lipid compositions.
- Plot groups with shared scales, export numeric tables and inspect retained samples and feature exclusions.
- Require explicit handling of missing measurements, duplicate annotations and verified log2 inputs.

# easyLipidomics 1.7.0

- Expand native single-ether annotation and report shorthand, vinyl and inferred chain C=C counts separately.
- Compare unchanged names with optional rgoslin and retain review flags and provenance.
- Choose chain C=C counts and linkage-specific classes in enrichment and plots. Preserve shorthand and pooled classes by default.
- Show points for sparse trend groups and exclude internal standards from trends.

# easyLipidomics 1.6.1

Initial GitHub distribution under the easyLipidomics name. The version continues local development numbering. This project derives from lipidr 2.28.0 (5be389e).

* Review unresolved annotations, possible overlaps and supported LIPID MAPS mappings.
* Inspect inputs, preprocessing history and duplicate handling for lipid set enrichment.
* Use optional missForest imputation and supervised model diagnostics.
* Explore the publication theme and highlight individual classes in volcano plots.
* See README for validation scope, sample exclusions and migration guidance.
