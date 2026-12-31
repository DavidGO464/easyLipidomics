# Deterministic regression checks against direct calculations, not a power study.
suppressPackageStartupMessages(library(easyLipidomics))
for (seed in seq_len(12)) {
  set.seed(seed)
  arm <- rep(c("A", "B"), each = 12)
  z <- matrix(rnorm(36 * 24, 8), 36, dimnames = list(
    paste(rep(c("PC", "PE", "TG"), each = 12), paste0(30:41, ":", 0:2)),
    paste0("s", 1:24)))
  if (seed %% 2 == 0) z[1:8, arm == "B"] <- z[1:8, arm == "B"] + 1
  raw <- as_lipidomics_experiment(2^z, logged = FALSE, normalized = FALSE)
  ref <- apply(2^z[, 1:4], 1, median)
  quotient <- apply(2^z / ref, 2, median)
  pqn <- normalize_pqn(raw, exclude = NULL, reference = "qc", qc = colnames(z)[1:4])
  stopifnot(isTRUE(all.equal(assay(pqn), log2(sweep(2^z, 2, quotient, "/")))))
  obj <- as_lipidomics_experiment(z, logged = TRUE, normalized = TRUE)
  obj$arm <- factor(arm)
  rowData(obj)$istd <- seq_len(nrow(z)) == nrow(z)
  result <- de_analysis(obj, B - A, group_col = "arm", keep_model = TRUE)
  design <- model.matrix(~arm, data.frame(arm))
  ref_fit <- limma::eBayes(limma::lmFit(z[-36, ], design))
  stopifnot(nrow(result) == 35, !any(result$istd),
            isTRUE(all.equal(result$logFC, unname(ref_fit$coefficients[, 2]))),
            isTRUE(all.equal(result$adj.P.Val, unname(p.adjust(ref_fit$p.value[, 2], "BH")))))
  index <- split(1:35, paste0("Class_", result$Class))
  for (method in c("camera", "fry")) {
    observed <- lsea(result, method = method, collections = "Class")
    reference <- if (method == "camera")
      limma::camera(z[-36, ], index, design, contrast = 2, inter.gene.cor = NA_real_)
    else limma::fry(z[-36, ], index, design, contrast = 2)
    stopifnot(setequal(observed$set, rownames(reference)),
              isTRUE(all.equal(observed$pval, reference[observed$set, "PValue"])))
  }
}
cat("12 simulations passed for QC-based PQN, limma, BH adjustment, CAMERA and FRY.\n")
