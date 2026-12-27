test_that("missForest matches direct sample by feature fits and preserves identity", {
  skip_if_not_installed("missForest",minimum_version="1.6.1")
  skip_if_not_installed("withr")
  set.seed(23)
  m <- matrix(rnorm(12*30,8),12,30,dimnames=list(
    paste("PC",paste0(31:42,":1")),paste0("S",1:30)))
  d <- as_lipidomics_experiment(m,logged=TRUE,normalized=TRUE)
  expect_identical(impute_na(d,method="missForest"),d)
  m[cbind(1:7,8:14)] <- NA_real_
  assay(d,"Area") <- m
  for (engine in c("ranger","randomForest")) {
    set.seed(829)
    expected <- runif(3)
    set.seed(829)
    out <- impute_na(d,method="missForest",seed=47,ntree=40,maxiter=3,
                     backend=engine,variablewise=TRUE)
    expect_identical(runif(3),expected)
    set.seed(47)
    ref <- missForest::missForest(t(m),ntree=40,maxiter=3,backend=engine,
                                    num.threads=1,variablewise=TRUE)
    got <- assay(out,"Area")
    expect_equal(got,t(ref$ximp),tolerance=1e-10)
    expect_identical(dimnames(got),dimnames(m))
    expect_identical(got[!is.na(m)],m[!is.na(m)])
    expect_identical(assay(d,"Area"),m)
    expect_true(all(is.finite(got)))
    record <- metadata(out)$processing[[1]]
    expect_identical(record$parameters$seed,47)
    expect_identical(record$features,rownames(m))
    expect_equal(unname(record$OOBerror[1:7]),unname(ref$OOBerror[1:7]))
    expect_true(all(is.na(record$OOBerror[8:12])))
    expect_identical(record$imputed,got[is.na(m)])
    d$group <- rep(c(1,2),15)
    again <- impute_na(d,method="missForest",seed=47,ntree=40,maxiter=3,
                      backend=engine,variablewise=TRUE)
    expect_identical(assay(again,"Area"),got)
  }
  expect_error(impute_na(d,method="missForest",mtry=12),"mtry")
  expect_error(impute_na(d,method="missForest",ntree=0),"ntree")
  expect_error(impute_na(d,method="missForest",seed=-1),"seed")
  expect_error(impute_na(d,method="missForest",xtrue=m),"Unsupported")
  expect_error(impute_na(d,"Area","missForest",5),"argument")
  expect_error(impute_na(d,method="missForest",backend="test"),"backend")
  assay(d,"Area")[1,2:30] <- NA_real_
  expect_error(impute_na(d,method="missForest"),"two observed")
})

test_that("global missForest error and other assays are preserved",{
  skip_if_not_installed("missForest",minimum_version="1.6.1")
  data(data_normalized)
  x <- data_normalized[1:14,1:24]
  assay(x,"Area")[1:2,2] <- NA_real_
  set.seed(2026)
  d <- impute_na(x,"Area","missForest",maxiter=3,ntree=50)
  set.seed(2026)
  ref <- missForest::missForest(t(assay(x,"Area")),num.threads=1,maxiter=3,ntree=50)
  log <- metadata(d)$processing
  expect_equal(log[[length(log)]]$OOBerror,ref$OOBerror)
  expect_equal(assay(d,"Area"),t(ref$ximp))
  expect_identical(assay(d,"Retention Time"),assay(x,"Retention Time"))
  expect_identical(rowData(d),rowData(x))
  expect_identical(colData(d),colData(x))
  expect_true(is_logged(d,"Area") && is_normalized(d,"Area"))
})
