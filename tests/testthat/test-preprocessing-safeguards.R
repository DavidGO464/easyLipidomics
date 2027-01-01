safeguard_data <- function() {
  x <- cbind(QC = rep(100, 5), Bio = c(200, 200, 100, 100, 100))
  rownames(x) <- paste("PC", paste0(32:36, ":1"))
  a <- S4Vectors::SimpleList(Area = x)
  S4Vectors::mcols(a) <- S4Vectors::DataFrame(logged = FALSE, normalized = FALSE)
  rd <- S4Vectors::DataFrame(Molecule = rownames(x), Class = "PC", filename = "run",
                             istd = c(FALSE, FALSE, TRUE, TRUE, TRUE),
                             row.names = rownames(x))
  LipidomicsExperiment(a, metadata = list(summarized = TRUE,
    dimnames = c("MoleculeId", "Sample")), rowData = rd)
}

test_that("PQN estimates dilution from analytes but scales the full assay", {
  d <- safeguard_data()
  run <- function(...) normalize_pqn(d, log = FALSE, reference = "qc", qc = "QC", ...)
  a <- run()
  b <- run(exclude_istd = FALSE)
  expect_equal(unname(assay(a)[, 2]), c(100, 100, 50, 50, 50))
  expect_equal(assay(b), assay(d))
  h <- S4Vectors::metadata(a)$processing[[1]]
  expect_true(h$exclude_istd)
  expect_equal(unname(h$factors), c(1, 2))
  expect_equal(h$unused_reference, rownames(d)[3:5])
  for (ref in c("mean", "median")) {
    y <- normalize_pqn(d, reference = ref, log = FALSE)
    expect_equal(unname(assay(y)[1, ]), c(150, 150))
  }
  expect_error(run(exclude_istd = NA), "TRUE or FALSE")
  rowData(d)$istd <- rep(TRUE, 5)
  expect_error(run(), "No positive PQN reference")
  rowData(d)$istd[1] <- NA
  expect_error(run(), "standard flags")
})

test_that("low signal is a warning and metadata or an explicit mask decides exclusion", {
  d <- safeguard_data()
  assay(d)[, 2] <- 0.1
  d$group <- c("QC", "blank")
  d$sample_type <- c("QC", "sample")
  expect_warning(a <- normalize_pqn(d, log = FALSE), "Low total signal.*Bio")
  expect_identical(colnames(a), colnames(d))
  expect_warning(b <- normalize_istd(d, log = FALSE), "Low total signal.*Bio")
  expect_identical(colnames(b), colnames(d))
  d$sample_type <- c("QC", NA_character_)
  assay(d)[, 2] <- 100
  expect_identical(colnames(normalize_pqn(d)), "QC")
  expect_identical(colnames(normalize_pqn(d, exclude = NULL)), colnames(d))
  expect_identical(colnames(normalize_pqn(d, exclude = c(TRUE, FALSE))), "Bio")
  d$sample_type <- c("QC", "sample")
  assay(d)[, 2] <- NA_real_
  expect_error(normalize_pqn(d, exclude = NULL), "No positive signal")
  assay(d)[, 2] <- 0
  expect_error(normalize_pqn(d, exclude = NULL), "No positive signal")
})

test_that("CV checks provenance only for the selected assay", {
  d <- safeguard_data()
  check <- function() validate_mva(d, "deliberately_absent", measure = "Area")
  event <- list(operation = "easyOmicsCorrect", measure = "Area_corrected")
  S4Vectors::metadata(d)$processing <- list(event)
  S4Vectors::metadata(d)$easyOmicsCorrect <- list(Area_corrected = list(prior = "batch"))
  expect_error(check(), "Unknown response column")
  event$measure <- "Area"
  S4Vectors::metadata(d)$processing <- list(event)
  expect_error(check(), "easyOmicsCorrect")
  S4Vectors::metadata(d)$processing <- NULL
  S4Vectors::metadata(d)$easyOmicsCorrect <- list(Area = list(prior = "imputation"))
  expect_error(check(), "final imputation")
  S4Vectors::metadata(d)$easyOmicsCorrect <- list(Area = list(imputed = matrix(TRUE)))
  expect_error(check(), "final imputation")
  S4Vectors::metadata(d)$easyOmicsCorrect <- list(Area = list(temporary = matrix(TRUE)))
  expect_error(check(), "temporary filling")
})
