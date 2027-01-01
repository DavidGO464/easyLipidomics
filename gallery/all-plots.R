# easyLipidomics 1.9.0 | QC to OPLS-DA and enrichment
# In a fresh RStudio session choose File > Open File, then Source.
# No input files needed. The example datasets ship with easyLipidomics.
# Run sequentially. After sourcing, use names(plots), print(plots$opls_scores),
# print(plots$opls_splot), View(qc_table), View(vip), or View(de).
# Outputs go to a new directory under getwd() each time.

# 0. Settings -----------------------------------------------------------------
cv_limit <- 20           # percent, pooled QC injections only
apply_cv <- TRUE         # FALSE reports QC without filtering; DE here still removes standards
logfc_cutoff <- 1        # absolute log2 fold change, strict >
alpha <- 0.05            # adjusted P, strict <
perm_n <- 99L            # demonstration, not a final power calculation
seed <- 2601L
theme_name <- "publication"  # or "default"
show_plots <- interactive()  # RStudio Plots pane; use arrows for earlier plots
save_png <- TRUE
pause_after_plot <- FALSE    # TRUE to press Enter after each plot in RStudio
out_parent <- getwd()        # change if the working directory is read-only

if (any(c("lipidr", "lipidRPRO") %in% loadedNamespaces()))
  stop("Restart R without loading lipidr or lipidRPRO, then source this file.")
if (!requireNamespace("easyLipidomics", quietly = TRUE)) {
  # First run only. Internet access is required to install missing packages.
  options(repos = c(CRAN = "https://cloud.r-project.org"))
  for (pkg in c("BiocManager", "remotes"))
    if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  BiocManager::install("DavidGO464/easyLipidomics@v1.9.0",
                       update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(easyLipidomics)
  library(SummarizedExperiment)
  library(ggplot2)
})
if (packageVersion("easyLipidomics") < "1.9.0") stop("Install easyLipidomics 1.9.0 or later.")
stopifnot(is.finite(cv_limit), cv_limit > 0, logfc_cutoff >= 0, alpha > 0, alpha < 1,
          perm_n >= 1, dir.exists(out_parent))
set.seed(seed)
previous_theme <- set_lipid_theme(theme_name, size = 11)
use_interactive_graphics(FALSE)
out <- tempfile(paste0("easyLipidomics_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
                tmpdir = normalizePath(out_parent))
stopifnot(dir.create(out), dir.create(file.path(out, "plots")), dir.create(file.path(out, "tables")))
message("Writing to ", out)
write_table <- function(x, name) {
  x <- as.data.frame(x)
  for (j in which(vapply(x, is.list, logical(1))))
    x[[j]] <- vapply(x[[j]], paste, collapse = " | ", FUN.VALUE = character(1))
  write.csv(x, file.path(out, "tables", paste0(name, ".csv")), row.names = FALSE)
}
plots <- list()
index <- data.frame()
add_plot <- function(id, p, title, note) {
  stopifnot(inherits(p, "ggplot"), !id %in% names(plots))
  page <- length(plots) + 1L
  message(sprintf("%02d   %s", page, title))
  p <- p + labs(title = title, caption = note) +
    theme(plot.title = element_text(face = "bold", size = 14, hjust = 0),
          plot.caption = element_text(size = 9, colour = "#375260", hjust = 0),
          plot.margin = margin(12, 18, 12, 12))
  plots[[id]] <<- p
  index <<- rbind(index, data.frame(page, id, title, note))
  if (show_plots) {
    print(p)
    if (pause_after_plot && interactive()) invisible(readline("Enter for next plot "))
  }
  invisible(p)
}

# 1. Import and sample QC -----------------------------------------------------
folder <- system.file("extdata", package = "easyLipidomics", mustWork = TRUE)
files <- list.files(folder, "data.csv$", full.names = TRUE)
raw <- read_skyline(files)
raw <- add_sample_annotation(raw, file.path(folder, "clin.csv"))
stopifnot(identical(colnames(raw), rownames(colData(raw))))
print(table(raw$group))
add_plot("raw_tic", plot_samples(raw, "tic", color = "group"),
         "Total signal before processing", "All injections, including blanks and QC. Each panel is a Skyline method.")
s <- standardize_lipids(summarize_transitions(raw, "average"))
audit <- check_lipid_data(s, group_col = "group")
print(audit$summary)
print(audit$checks)
write_table(audit$summary, "input_summary")
write_table(audit$checks, "input_checks")
write_table(lipid_report(s), "all_annotations")
write_table(lipid_report(s, "pending"), "names_for_review")
write_table(lipid_report(s, "overlap"), "possible_overlaps")
write_table(lipid_report(s, "duplicates"), "repeated_names")
qc <- s[, s$group == "QC"]
stopifnot(ncol(qc) >= 2, !anyDuplicated(rownames(s)))
qc_area <- assay(qc, "Area")
qc_table <- data.frame(feature = rownames(qc), molecule = rowData(qc)$Molecule,
                       observed = rowSums(!is.na(qc_area)),
                       cv_percent = 100 * apply(qc_area, 1, sd, na.rm = TRUE) /
                         rowMeans(qc_area, na.rm = TRUE))
passed <- filter_by_cv(qc, cv.cutoff = cv_limit)
qc_table$pass <- rownames(qc) %in% rownames(passed)
stopifnot(all(qc_table$pass == (is.finite(qc_table$cv_percent) &
                                  qc_table$cv_percent <= cv_limit)))
write_table(qc_table, "QC_feature_CV")
print(table(qc_table$pass))
add_plot("qc_samples", plot_samples(qc, "boxplot"),
         "Pooled QC injections", "Compare medians and spread across replicate QC injections.")
add_plot("qc_classes", plot_lipidclass(qc, "boxplot"),
         "QC distributions by lipid class", "Pooled QC samples only.")
add_plot("qc_class_sd", plot_lipidclass(qc, "sd"),
         "QC variability by class", "Inspect variation within classes before filtering.")
add_plot("qc_all_cv", ggplot(qc_table, aes(cv_percent, fill = pass)) +
           geom_histogram(bins = 35, colour = "white") +
           geom_vline(xintercept = cv_limit, linetype = 2) +
           scale_fill_manual(values = c("TRUE" = "#00857D", "FALSE" = "#C34732")) +
           labs(x = "Coefficient of variation (%)", y = "Feature count", fill = "Pass") +
           theme_lipid(theme_name),
         "Technical variation across all features",
         sprintf("%d of %d pass the %.1f%% cutoff. Undefined CVs fail.", nrow(passed), nrow(qc), cv_limit))
# Select examples by technical variation only. The full table is saved.
example_rows <- head(order(qc_table$cv_percent, decreasing = TRUE, na.last = NA), 15)
for (kind in c("cv", "sd", "boxplot")) {
  add_plot(paste0("qc_molecules_", kind), plot_molecules(qc[example_rows, ], kind),
           paste("QC features with the highest CV |", kind),
           "The same 15 features are shown in each view. CV is calculated on linear intensities.")
}

# 2. Filter rows and normalize. Fit the predictive validation separately below. -
selected <- if (apply_cv) s[qc_table$pass, ] else s
exclude <- selected$group %in% c("blank", "QC")
bio <- selected[, !exclude]
stopifnot(ncol(bio) == 44, all(assay(bio, "Area") > 0))
# Reproduce the pre-1.9.2 gallery, including standards in factor estimation.
d <- normalize_pqn(selected, exclude = exclude, log = TRUE, exclude_istd = FALSE)
stopifnot(identical(colnames(bio), colnames(d)), all(is.finite(assay(d, "Area"))))
write_table(processing_history(d), "processing")
write_table(data.frame(sample = colnames(s), group = s$group,
                       retained = colnames(s) %in% colnames(d)), "samples")
for (stage in c("before","after")) {
  x <- if (stage == "before") bio else d
  for (kind in c("tic", "boxplot"))
    add_plot(paste(stage, kind, sep="_"), plot_samples(x, kind, color = "group"),
             paste("Biological samples", stage, "PQN |", kind),
             "Same features and 44 biological samples. Check axis scales across panels.")
}
for (level in c("Class", "Category", "Main_class", "Subclass"))
  add_plot(paste0("counts_", level), plot_lipid_counts(d, level),
           paste("Measured features by", gsub("_", " ", level)),
           "Counts describe the selected feature rows, including measured standards.")

# 3. Unsupervised and supervised models ----------------------------------------
groups <- c("HighFat_water", "NormalDiet_water")
contrast_note <- "HighFat_water versus NormalDiet_water"
pca <- mva(d, method = "PCA")
pcoa <- mva(d, method = "PCoA")
add_plot("pca", plot_mva(pca, color_by = "Diet"), "PCA | diet", "All four biological groups. Color shows diet.")
add_plot("pcoa", plot_mva(pcoa, color_by = "group"), "PCoA | experimental groups",
         "Distances between the retained biological samples.")
fit_da <- function(method) {
  set.seed(seed)
  fit <- mva(d, method = method, group_col = "group", groups = groups,
             scaleC = "standard", permI = perm_n)
  stopifnot(setequal(rownames(fit$scores), colnames(d)[d$group %in% groups]))
  fit
}
pls <- fit_da("PLS-DA")
opls <- fit_da("OPLS-DA")
for (key in c("pls","opls")) {
  model <- if (key == "pls") pls else opls
  name <- model$method
  add_plot(paste0(key,"_scores"), plot_mva(model, metrics = TRUE),
           paste(name, "| scores"), paste(contrast_note, "| Internal model metrics."))
  add_plot(paste0(key,"_loadings"), plot_mva_loadings(model, color_by="Class", top.n=5),
           paste(name, "| loadings"), "Colors indicate lipid class.")
  add_plot(paste0(key,"_vip"), plot_vip(model, positive_class=groups[1], top=15),
           paste(name, "| VIP ranking"), "VIP is a model importance measure, not a significance test.")
  add_plot(paste0(key,"_heatmap"), plot_vip(model, positive_class=groups[1], type="heatmap", top=12),
           paste(name, "| VIP heatmap"), contrast_note)
  write_table(vip_data(model, positive_class=groups[1]), paste0(key,"_VIP"))
  write_table(data.frame(sample=rownames(model$scores), model$scores),paste0(key,"_scores"))
  write_table(model$metrics,paste0(key,"_metrics"))
}
vip <- vip_data(opls, positive_class=groups[1])
add_plot("opls_orthogonal", plot_vip(opls, positive_class=groups[1], type="orthogonal", top=5),
         "OPLS-DA | predictive and orthogonal VIP", contrast_note)
add_plot("opls_splot", plot_splot(opls, positive_class=groups[1]),
         "OPLS-DA | S-plot", "Positive group: HighFat_water. Unit variance scaling can produce an almost straight line.")
write_table(splot_data(opls, positive_class=groups[1]), "opls_splot")
write_table(permutation_data(opls), "opls_permutations")
write_table(simca_data(opls), "opls_similarity")
for (kind in c("distribution","similarity","simca")) {
  p <- if (kind == "simca") plot_perm_simca(opls) else plot_permutation(opls, type=kind)
  label <- switch(kind, distribution="null distributions", similarity="label similarity", simca="SIMCA-style regression")
  add_plot(paste0("opls_",kind), p, paste("OPLS-DA |", label),
           sprintf("%d permutations. Assess exchangeability before interpreting these diagnostics.", perm_n))
}
# Start from summarized linear intensities, before global filtering or PQN.
# 22 biological samples x 3 repeats. No global imputation or feature selection.
cv_opls <- validate_mva(s, "group", method="OPLS-DA", groups=groups,
                        folds=5, repeats=3, seed=seed)
print(cv_opls$metrics)
stopifnot(nrow(cv_opls$predictions)==66,
          all(table(cv_opls$predictions$iteration, cv_opls$predictions$sample)==1))
write_table(cv_opls$predictions, "opls_held_out_predictions")
write_table(cv_opls$metrics, "opls_held_out_metrics")

# 4. Differential analysis and structural trends ------------------------------
# Retain non-standard analytes for differential testing. Positive = HighFat_water.
analytes <- d[!rowData(d)$istd, ]
de <- de_analysis(analytes, HighFat_water - NormalDiet_water, group_col="group")
write_table(de, "differential")
cut_note <- sprintf("Adjusted P < %g and |log2 FC| > %g", alpha, logfc_cutoff)
volcano_plot <- function(x, focus=NULL, by="direction")
  plot_results_volcano(x, logFC.cutoff=logfc_cutoff, p.cutoff=alpha,
                       highlight=focus, color_by=by, top.labels=4)
add_plot("volcano", volcano_plot(de), "Differential abundance | diet", paste(contrast_note, "|", cut_note))
add_plot("volcano_class", volcano_plot(de, by="Class"), "Volcano | class colors", contrast_note)
add_plot("volcano_SM", volcano_plot(de, "SM"), "Volcano | sphingomyelins", paste(contrast_note, "|", cut_note))
sm_summary <- volcano_summary(de, "SM", logFC.cutoff=logfc_cutoff, p.cutoff=alpha)
print(sm_summary)
a <- lipid_report(analytes)
stopifnot(identical(as.character(de$Molecule), as.character(a$Molecule)))
eligible <- a$status=="parsed" & !a$possible_overlap & !a$istd
write_table(data.frame(a, eligible=eligible), "enrichment_eligibility")
rank_input <- de[eligible, ]
add_plot("chain_grid", plot_chain_distribution(rank_input), "Carbon count and unsaturation",
         "Signed log2 fold changes for eligible features.")
for (var in c("length","unsat"))
  add_plot(paste0("trend_",var), plot_trend(rank_input, var),
           if (var=="length") "Trend by carbon count" else "Trend by double bonds",
           "Descriptive trends for the selected contrast.")

# 5. Enrichment. Use all eligible signals, regardless of individual P values. -
# Test the six collections together, so multiple testing differs from a
# three-collection default analysis. No manual choice based on significance.
set.seed(seed)
en <- lsea(rank_input, rank.by="logFC", duplicates="error",
           collections=c("Class","total_cl","total_cs","Category","Main_class","Subclass"),
           BPPARAM=BiocParallel::SerialParam())
sig <- significant_lipidsets(en, p.cutoff=alpha)
ranks <- attr(en, "ranked_data")
write_table(en, "enrichment")
write_table(ranks, "ranked_data")
for (label in c("class","length","unsat","Category","Main_class","Subclass")) {
  p <- plot_enrichment(ranks, sig, annotation=label)
  if (label %in% c("Main_class","Subclass"))
    p <- p + scale_x_discrete(labels=function(z) vapply(z, function(y)
      paste(strwrap(y, width=50), collapse="\n"), character(1))) +
      theme(axis.text.y=element_text(size=8))
  add_plot(paste0("enrichment_",label), p,
           paste("Enrichment |",gsub("_"," ",label)),
           sprintf("Set-level adjusted P < %g across six collections. Boxes show individual log2 fold changes.",alpha))
}
# Backward compatibility: the deprecated alias gives the same class plot.
legacy <- suppressWarnings(plot_class_enrichment(ranks, sig))
stopifnot(identical(legacy$data, plots$enrichment_class$data))

# 6. Extra example only. TG is absent from the diet data. ---------------------
# This separate dataset is already normalized and log2 transformed.
m <- read.csv(file.path(folder,"brca_matrix.csv"), row.names=1, check.names=FALSE)
brca <- as_lipidomics_experiment(m, logged=TRUE, normalized=TRUE)
brca <- add_sample_annotation(brca, file.path(folder,"brca_clin.csv"))
de_tg <- de_analysis(brca, Cancer - Benign, group_col="SampleType")
add_plot("volcano_TG", volcano_plot(de_tg, "TG"), "Separate example | triglycerides",
         paste("BRCA dataset: Cancer versus Benign |", cut_note))
write_table(rbind(sm_summary, volcano_summary(de_tg, "TG", logFC.cutoff=logfc_cutoff,
                                             p.cutoff=alpha)), "class_summaries")

# 7. Four companion plots using ggplot2 and easyLipidomics outputs. -----------
# These illustrate specific decisions. They are not additional package APIs.
# Pair samples explicitly so differences in normalization are easy to see.
stopifnot(identical(colnames(bio),colnames(d)))
paired <- data.frame(sample = colnames(d), group = d$group,
                     before = apply(log2(assay(bio,"Area")),2,median),
                     after = apply(assay(d,"Area"),2,median))
write_table(paired,"PQN_medians")
ordered <- paired[order(paired$before), ]
ordered$i <- seq_len(nrow(ordered))
add_plot("paired_pqn", ggplot(ordered, aes(i)) +
           geom_segment(aes(xend=i,y=before,yend=after), colour="#98ADB7") +
           geom_point(aes(y=before,colour="Before"),size=2.6) +
           geom_point(aes(y=after,colour="After"),size=2.6) +
           scale_colour_manual(values=c(Before="#315B98",After="#D65B33"), breaks=c("Before","After")) +
           labs(x="Samples ordered by original median", y="Median log2 intensity",colour=NULL) +
           theme_lipid(theme_name), "PQN | paired sample medians",
         "All biological samples. Changes in overall intensity need biological interpretation.")

# One toy PE signal lacks a matching standard. Reproduce the manual calculation.
signals <- rbind(c(10,20,30),c(20,40,60),c(30,60,90))
dimnames(signals) <- list(c("PC 31:1","PC 34:1","PE 36:2"),c("A","B","C"))
tiny <- as_lipidomics_experiment(signals)
rowData(tiny)$istd <- c(TRUE,FALSE,FALSE)
corrected <- normalize_istd(tiny,log=FALSE)
stopifnot(all(abs(assay(corrected)[3,]-60)<1e-8))
ist <- data.frame(sample=rep(colnames(tiny),2),profile=rep(c("Measured","Corrected"),each=3),
                  intensity=c(signals[3,],assay(corrected)[3,]))
add_plot("standard_example",ggplot(ist,aes(sample,intensity,colour=profile,group=profile))+
           geom_line(linewidth=1.1)+geom_point(size=3)+
           scale_colour_manual(values=c(Measured="#315B98",Corrected="#D65B33"))+
           labs(x="Sample",y="PE 36:2 intensity",colour=NULL)+theme_lipid(theme_name),
         "Internal standard | unmatched class",
         "Illustration only. With one PC standard the relative factors are 0.5, 1 and 1.5.")

# Mask 1% of known entries in an isolated COPY to illustrate imputation.
# No imputed data enter the differential, enrichment or supervised models.
set.seed(seed)
mask_data <- d
mat <- assay(d,"Area")
ix <- sample.int(length(mat), round(length(mat)*0.01))
assay(mask_data,"Area")[ix] <- NA_real_
imputed <- impute_na(mask_data,method="knn",K=5)
comparison <- data.frame(known=mat[ix],estimate=assay(imputed,"Area")[ix])
stopifnot(all(is.finite(comparison$estimate)))
write_table(comparison,"masked_values")
add_plot("masked_knn",ggplot(comparison,aes(known,estimate))+
           geom_abline(slope=1,intercept=0,linetype=2,colour="#476071")+
           geom_point(size=2.4,alpha=.7,colour="#007F79")+
           labs(x="Known log2 intensity",y="Imputed log2 intensity")+theme_lipid(theme_name),
         "KNN | reconstructing masked values",
         "Random 1% mask, K = 5. This illustration does not compare methods or model detection limits.")

# One complete round of held-out predictions. Never pool repeats as new subjects.
first <- subset(cv_opls$predictions,iteration==1)
cm <- as.data.frame(table(Observed=factor(first$observed,levels=groups),
                          Predicted=factor(first$predicted,levels=groups)))
add_plot("held_out",ggplot(cm,aes(Predicted,Observed,fill=Freq))+
           geom_tile(colour="white",linewidth=1.2)+
           geom_text(aes(label=Freq,colour=Freq>max(Freq)/2),size=6)+
           scale_colour_manual(values=c("FALSE"="#14354E","TRUE"="white"),guide="none")+
           scale_fill_gradient(low="#EBF5F5",high="#006962",guide="none")+
           theme_lipid(theme_name), "OPLS-DA | held-out predictions",
         "First five-fold repeat, 22 samples. Internal validation on this dataset only.")

# 8. Save in sequence. No RStudio clicks required. ----------------------------
write_table(index, "plot_index")
write_table(data.frame(cv_limit,apply_cv,logfc_cutoff,alpha,perm_n,seed,theme_name,
                       input_features=nrow(s), after_qc=nrow(selected),
                       de_features=nrow(de), eligible_for_lsea=sum(eligible)), "settings")
writeLines(capture.output(sessionInfo()), file.path(out,"session.txt"))
saveRDS(list(pca=pca, pcoa=pcoa, pls=pls, opls=opls, cv_opls=cv_opls, de=de, en=en,
             de_tg=de_tg, qc=qc_table), file.path(out,"analysis.rds"))
pdf_file <- file.path(out,"All_plots.pdf")
render_gallery <- function() {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(pdf_file, width=12, height=8.5, onefile=TRUE)
  } else {
    grDevices::pdf(pdf_file, width=12, height=8.5, onefile=TRUE, useDingbats=FALSE)
  }
  on.exit(grDevices::dev.off(), add=TRUE)
  for (i in seq_along(plots)) {
    message("Rendering ", i, "/", length(plots), "  ", index$id[i])
    print(plots[[i]])
    if (save_png) {
      target <- file.path(out,"plots",sprintf("%02d_%s.png",i,index$id[i]))
      ggsave(target, plot=plots[[i]], width=12, height=8.5, units="in",
             dpi=180, bg="white", device=if (requireNamespace("ragg",quietly=TRUE))
               ragg::agg_png else "png")
    }
  }
}
render_gallery()
options(previous_theme)
message("Done. ",length(plots)," plots saved in ",pdf_file)
message("Reopen individual figures with print(plots$opls_scores) or print(plots$volcano_SM).")
if (interactive()) utils::browseURL(pdf_file)
