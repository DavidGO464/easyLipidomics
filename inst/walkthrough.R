# easyLipidomics 1.9.0 | Run in a fresh R session after installation.

# 1. Installation and first plot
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

# 2. Choose an input route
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

# 2. Choose an input route
m <- read.csv(file.path(folder, "brca_matrix.csv"), row.names = 1,
              check.names = FALSE)
stopifnot(all(vapply(m, is.numeric, logical(1))), !anyDuplicated(names(m)))
brca <- as_lipidomics_experiment(m, logged = TRUE, normalized = TRUE)
brca <- add_sample_annotation(brca, file.path(folder, "brca_clin.csv"))
print(table(brca$SampleType))
tg <- de_analysis(brca, Cancer - Benign, group_col = "SampleType")
print(volcano_summary(tg, highlight = "TG"))

# 3. Review sample and feature quality
audit <- check_lipid_data(s, group_col = "group")
print(audit$summary)
print(audit$checks)
print(lipid_report(s, "pending"))
print(lipid_report(s, "duplicates"))
print(lipid_report(s, "overlap"))
qc_pass <- filter_by_cv(s, cv.cutoff = 20, qc = s$group == "QC")
print(nrow(qc_pass))

# 4. Interpreting names and chemical resolution
ids <- c("PC 34:1", "PC 16:0/18:1", "TAG(16:0_18:1_18:2)",
         "PC P-16:0/14:0", "PC O-30:0", "PI 34:1p", "unknown")
ann <- annotate_lipids(ids, no_match = "ignore", detailed = TRUE)
print(ann[, c("Molecule", "Class", "total_carbons", "total_double_bonds",
              "Category", "Main_class", "Subclass_code")])
print(lipid_report(ids, "pending"))

# 4. Interpreting names and chemical resolution
panel <- c("PC P-16:0/14:0", "PE(P-34:1)", "PE O-36:5", "PC 34:1p")
ann <- annotate_lipids(panel, "ignore", detailed = TRUE)
ann[, c("Molecule", "linkage_type", "db_shorthand", "db_vinyl", "db_chain_cc")]
lipid_report(panel, "requires_review")
if (requireNamespace("rgoslin", quietly = TRUE)) {
  audit <- annotate_lipids(panel, "ignore", TRUE, engine = "consensus")
  print(audit[, c("Molecule", "comparison", "native_db", "goslin_name", "goslin_db")])
}

# 5. Normalize once and document the reference
exclude <- s$group %in% c("QC", "blank")
d <- normalize_pqn(s, exclude = exclude, log = TRUE)
print(dim(d))
print(processing_history(d))
stopifnot(ncol(d) == 44, all(is.finite(assay(d, "Area"))))

# 5. Normalize once and document the reference
signals <- rbind(c(10, 20, 30), c(20, 40, 60), c(30, 60, 90))
dimnames(signals) <- list(c("PC 31:1", "PC 34:1", "PE 36:2"), c("A","B","C"))
tiny <- as_lipidomics_experiment(signals)
rowData(tiny)$istd <- c(TRUE, FALSE, FALSE)
corrected <- normalize_istd(tiny, log = FALSE)
print(assay(corrected))
stopifnot(all(abs(assay(corrected)[3, ] - 60) < 1e-8))

# 6. Handle missing values explicitly
masked <- d
assay(masked, "Area")[1, 1] <- NA_real_
filled <- impute_na(masked, method = "knn", K = 5)
observed <- !is.na(assay(masked, "Area"))
stopifnot(is.finite(assay(filled, "Area")[1, 1]),
          all(assay(filled, "Area")[observed] == assay(d, "Area")[observed]))
print(c(observed = assay(d, "Area")[1, 1],
        estimated = assay(filled, "Area")[1, 1]))

# 7. Estimate differences between groups
de <- de_analysis(d, HighFat_water - NormalDiet_water, group_col = "group")
print(head(de[, c("Molecule","logFC","P.Value","adj.P.Val")]))
volcano <- plot_results_volcano(de, highlight = "SM",
                                logFC.cutoff = 1, p.cutoff = 0.05)
print(volcano)
sm <- volcano_summary(de, highlight = "SM", logFC.cutoff = 1, p.cutoff = 0.05)
print(sm)
stopifnot(nrow(de) == 268, sm$n == 26, sm$higher == 10, sm$lower == 0)

# 7. Estimate differences between groups
design <- model.matrix(~ 0 + group, data = as.data.frame(colData(d)))
stopifnot(identical(rownames(design), colnames(d)),
          qr(design)$rank == ncol(design))
colnames(design) <- sub("^group", "", colnames(design))
explicit <- de_design(d, design, HighFat_water - NormalDiet_water)
stopifnot(isTRUE(all.equal(de$logFC, explicit$logFC, tolerance = 1e-7)))

# 8. Test lipid sets with a declared background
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

# 8. Test lipid sets with a declared background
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

# 9. Explore variation and evaluate supervised models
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

# 9. Explore variation and evaluate supervised models
cv <- validate_mva(s, group_col = "group", method = "PLS-DA",
                   groups = groups, folds = 5, repeats = 3, seed = 2601)
print(cv$metrics)
stopifnot(nrow(cv$predictions) == 66,
          all(table(cv$predictions$iteration, cv$predictions$sample) == 1))

# 10. Save, inspect and reproduce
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
