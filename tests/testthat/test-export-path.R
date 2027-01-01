test_that("export_results requires an explicit new directory", {
  bundle <- list(features = data.frame(Molecule = "PC 34:1"))
  expect_error(export_results(bundle), "explicit output directory")
  path <- tempfile("lipid-export-")
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  expect_identical(export_results(bundle, path), path)
  expect_identical(readRDS(file.path(path, "results.rds")), bundle)
  expect_error(export_results(bundle, path), "new output directory")
})
