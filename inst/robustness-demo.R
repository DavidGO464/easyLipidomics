# easyLipidomics 1.9.0 | Run offline with the bundled Skyline example.
library(easyLipidomics)
library(SummarizedExperiment)
stopifnot(packageVersion("easyLipidomics") >= "1.9.0")
folder <- system.file("extdata",package="easyLipidomics")
raw <- read_skyline(list.files(folder,"data.csv$",full.names=TRUE))
raw <- add_sample_annotation(raw,file.path(folder,"clin.csv"))
s <- standardize_lipids(summarize_transitions(raw,"average"))
qc <- s$group=="QC"
filtered <- filter_by_cv(s,20,qc=qc)
stopifnot(ncol(filtered)==ncol(s))
print(plot_molecules(s,"cv",qc=qc))
print(plot_samples(s,"tic",qc=qc))
normalized <- normalize_pqn(filtered,exclude=filtered$group=="blank",
                            reference="qc",qc=qc)
history <- processing_history(normalized,TRUE)
pqn <- Filter(function(step) step$operation=="PQN",history)[[1]]
print(pqn$reference_samples)
stopifnot(length(pqn$reference_samples)==sum(qc))
bio <- normalized[, normalized$group!="QC"]
# keep_model retains sample-level data. Check before sharing serialized objects.
de <- de_analysis(bio,HighFat_water-NormalDiet_water,group_col="group",
                  keep_model=TRUE,trend=TRUE,robust=TRUE)
print(attr(de,"fit_settings"))
stopifnot(!any(de$istd))
review <- lipid_report(bio[!rowData(bio)$istd,])
stopifnot(identical(as.character(review$Molecule),as.character(de$Molecule)))
eligible <- de[review$status=="parsed" & !review$possible_overlap,]
# Same universe, different hypotheses. These are examples, not a method selection rule.
set.seed(2601)
ranked <- lsea(eligible,rank.by="t",min_size=5,BPPARAM=BiocParallel::SerialParam())
competitive <- lsea(eligible,method="camera",min_size=5)
self_contained <- lsea(eligible,method="fry",min_size=5)
within <- lsea(eligible,method="camera",within_class=TRUE,
               min_size=c(total_cl=4,total_cs=4))
for(result in list(ranked,competitive,self_contained,within)) {
  print(attr(result,"method"))
  print(head(result[,c("contrast","set","size","pval","padj")]))
  stopifnot(all(is.finite(result$pval)),all(result$padj>=result$pval))
}
print(plot_enrichment(eligible,significant_lipidsets(within),"unsat"))

# Simulated repeated visits. Start from raw data before any global preprocessing.
set.seed(2601)
x <- matrix(rlnorm(24*32,4),24,32,dimnames=list(
  paste("PC",paste0(30:53,":",0:3)),paste0("sample",1:32)))
x[1,1] <- NA_real_
visits <- as_lipidomics_experiment(x)
visits$subject_id <- rep(1:16,each=2)
visits$arm <- rep(c("A","B"),each=16)
cv <- validate_mva(visits,"arm",block="subject_id",folds=4,repeats=2)
stopifnot(all(vapply(cv$splits,function(a)
  length(intersect(a$train_subjects,a$test_subjects))==0,logical(1))))
print(cv$metrics)
print(sessionInfo())
