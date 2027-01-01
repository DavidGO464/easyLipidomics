# Run in a clean R process to avoid sharing an S4 class with lipidr.
suppressPackageStartupMessages({
  library(easyLipidomics)
  library(easyOmicsCorrect)
})
stopifnot(packageVersion("easyOmicsCorrect") >= "0.3.3")
study <- example_study(40921, "dilution", 40)
m <- study$metadata
x <- study$x
rownames(x) <- paste(rep(c("PC", "PE"), each = 20),
                     paste0(30:39, ":", rep(rep(1:2, each = 10), 2)))
qc <- which(m$type == "qc")[3]
bio <- which(m$type == "sample")[5]
x[1, qc] <- x[2, bio] <- NA_real_
obj <- as_lipidomics_experiment(x, logged = FALSE, normalized = FALSE)
colData(obj) <- DataFrame(m, row.names = m$id)
design <- function(obj, assay_name) {
  from_lipidomics(obj, assay_name, sample_type = "type", qc_values = "qc",
                  reserve_values = "reserve", pool = "pool", batch = "batch",
                  injection_order = "order", group = "group", dilution = TRUE)
}
fit <- run_suite(design(obj, "Area"), methods = "align", bootstrap = 0L)
out <- to_lipidomics(fit, obj, id = "align", reason = "Integration test")
replay <- design(out, "Area_corrected")
stopifnot(validObject(out), identical(class(out), class(obj)),
          identical(assay(out, "Area"), x), identical(rowData(out), rowData(obj)),
          identical(colData(out), colData(obj)), identical(assayNames(obj), "Area"),
          identical(assay(out, "Area_corrected"), fit$fits$align$x),
          identical(replay$x, fit$fits$align$x), "batch" %in% replay$prior)
filled <- to_lipidomics(fit, obj, id = "align", reason = "Imputation test",
                        transformation = "log2", imputation = "knn_cr")
mask <- metadata(filled)$easyOmicsCorrect$Area_corrected$imputed
stopifnot(!any(mask[, m$type != "sample"]), mask[2, bio],
          is.na(assay(filled, "Area_corrected")[1, qc]),
          is.finite(assay(filled, "Area_corrected")[2, bio]),
          isTRUE(mcols(assays(filled))$logged[2]))
cat("Assay, annotations, alignment, QC protection and imputation passed.\n")

# The output can be linear and not normalized despite global processing.
linear <- to_lipidomics(fit, obj, id = "align", reason = "CV provenance test",
                        transformation = "linear", imputation = "knn_cr")
stopifnot(!is_logged(linear, "Area_corrected"),
          !is_normalized(linear, "Area_corrected"))
for (candidate in list(out, linear)) {
  err <- tryCatch(validate_mva(candidate, "group", measure = "Area_corrected"),
                  error = identity)
  stopifnot(inherits(err, "error"), grepl("easyOmicsCorrect", conditionMessage(err)))
  easyLipidomics:::.check_cv_history(candidate, "Area")
}
cat("Cross-validation provenance checks passed.\n")
