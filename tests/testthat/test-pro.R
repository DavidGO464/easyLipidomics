test_that("MLE rejects unsafe patterns and still handles well conditioned data",{
  set.seed(104)
  m <- matrix(rnorm(64*44,15),64,44,dimnames=list(paste("PC",paste0(21:84,":1")),paste0("S",1:44)))
  d <- as_lipidomics_experiment(m,logged=TRUE,normalized=TRUE)
  assay(d,"Area")[1,44] <- NA_real_
  expect_error(impute_na(d,method="mle"),"integer range")
  assay(d,"Area")[2,1:31] <- NA_real_
  expect_error(impute_na(d[,1:32],method="mle"),"integer range")
  a <- d[3:64,1:5]
  assay(a,"Area")[1,2] <- NA_real_
  expect_warning(y <- impute_na(a,method="mle"),"MLE may vary")
  expect_true(all(is.finite(assay(y))))
  ok <- !is.na(assay(a))
  expect_identical(assay(y)[ok],assay(a)[ok])
  assay(a,"Area")[,3] <- 1
  expect_error(impute_na(a,method="mle"),"distinct")
})
test_that("identical repeated assignments and whitespace variants remain traceable",{
  v <- c("PC 16:0/18:1","PC 16:0/18:1","PE( 16:0 / 18:2 )","TG  52:3")
  a <- annotate_lipids(v,"ignore",TRUE)
  expect_identical(a$Molecule,v)
  expect_identical(a$possible_overlap,c(TRUE,TRUE,FALSE,FALSE))
  expect_equal(a$total_cl,c(34,34,34,52))
  expect_equal(a$total_cs,c(1,1,2,3))
})
