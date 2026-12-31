# Synthetic responses exercise the public API without contacting the service.
.workbench_record <- function(study = "ST000001", analysis = "AN000001") {
  list("METABOLOMICS WORKBENCH" = list(STUDY_ID = study, ANALYSIS_ID = analysis),
       SUBJECT_SAMPLE_FACTORS = list(
         list("Subject ID" = "P2", "Sample ID" = "B", Factors = list(Group = "Y")),
         list("Subject ID" = "P1", "Sample ID" = "A", Factors = list(Group = "X"))),
       MS_METABOLITE_DATA = list(Units = "area", Data = list(
         list(Metabolite = "PC 34:1", A = 1, B = 2),
         list(Metabolite = "PE 36:2", B = 4, A = 3))))
}

test_that("text and JSON preserve sample order and unverified scale", {
  txt <- c("#METABOLOMICS WORKBENCH STUDY_ID:ST000001 ANALYSIS_ID:AN000001",
           "SUBJECT_SAMPLE_FACTORS\tP2\tB\tGroup:Y",
           "SUBJECT_SAMPLE_FACTORS\tP1\tA\tGroup:X",
           "MS_METABOLITE_DATA:UNITS\tarea", "MS_METABOLITE_DATA_START",
           "Samples\tA\tB", "Factors\tGroup:X\tGroup:Y",
           "PC 34:1\t1\t2", "PE 36:2\t3\t4", "MS_METABOLITE_DATA_END")
  json <- jsonlite::toJSON(.workbench_record(), auto_unbox = TRUE)
  testthat::local_mocked_bindings(.mw_lines = function(path) {
    if (endsWith(path, "/json")) json else txt
  }, .package = "easyLipidomics")
  x <- fetch_mw_study("ST000001")
  y <- fetch_mw_study("AN000001", format = "json")
  expect_identical(assay(x), assay(y))
  expect_equal(unname(assay(y)), matrix(c(1, 3, 2, 4), 2))
  expect_equal(y$SubjectID, c("P1", "P2"))
  expect_identical(y$Group, x$Group)
  expect_identical(metadata(y)$unverified, c("logged", "normalized"))
  expect_error(fetch_mw_study("AN000002", format = "json"), "mismatch")
  txt <- c(txt, sub("AN000001", "AN000002", sub("ST000001", "ST000002", txt)))
  expect_error(fetch_mw_study("ST000001"), "mismatch")
})

test_that("a matching first header cannot hide an unrelated study", {
  json <- jsonlite::toJSON(list(.workbench_record(),
    .workbench_record("ST000002", "AN000002")), auto_unbox = TRUE)
  testthat::local_mocked_bindings(.mw_lines = function(path) json,
                                  .package = "easyLipidomics")
  for (combine in c(TRUE, FALSE))
    expect_error(fetch_mw_study("ST000001", combine, "json"), "mismatch")
})
