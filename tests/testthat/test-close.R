.cl_data <- function(){
  set.seed(2601)
  m <- matrix(exp(rnorm(24*30,4)),24,30,
    dimnames=list(paste(rep(c("PC","PE","TG"),each=8),paste0(30:37,":",0:3)),paste0("s",1:30)))
  m[2,1] <- m[3,13] <- NA_real_
  d <- as_lipidomics_experiment(m)
  d$g <- rep(LETTERS[1:3],10)
  d$age <- seq_len(ncol(d))
  d
}
test_that("reports identify missing, duplicate and incomplete labels",{
  v <- c("PC 16:0/18:1","PC(16:0/18:1)","PI 34:1p","unknown","TAG(16:0_18:1_18:2)")
  expect_equal(lipid_report(v,"pending")$input_row,3:4)
  expect_equal(lipid_report(v,"duplicates")$input_row,1:2)
  expect_equal(lipid_report(v,"unrecognized")$input_row,4)
  expect_equal(lipid_report(v,"review")$input_row,3)
  expect_equal(lipid_report(v,"standardized")$input_row,c(2,5))
  d <- .cl_data()
  assay(d)[1,1:3] <- c(Inf,NaN,0)
  d$g[1] <- NA
  a <- check_lipid_data(d,group_col="g")
  expect_equal(a$summary$invalid,2)
  expect_equal(a$summary$missing,2)
  expect_equal(a$summary$zeros,1)
  expect_false(a$checks$pass[a$checks$check=="complete_groups"])
  expect_error(check_lipid_data(d,group_col="wrong"),"Unknown")
  expect_identical(a$samples$sample,colnames(d))
})
test_that("preprocessing is learned inside each split",{
  d <- .cl_data()
  seed <- .Random.seed
  v <- validate_mva(d,"g",folds=3,repeats=2)
  expect_identical(.Random.seed,seed)
  expect_equal(nrow(v$predictions),60)
  expect_true(all(table(v$predictions$iteration,v$predictions$sample)==1))
  a <- v$splits[[1]]
  expect_length(intersect(a$train,a$test),0)
  train <- assay(d)[,a$train]
  expect_equal(a$reference,rowMeans(train,na.rm=TRUE))
  raw <- log2(sweep(train,2,apply(train/rowMeans(train,na.rm=TRUE),2,median,na.rm=TRUE),"/"))
  expect_equal(a$means,rowMeans(raw,na.rm=TRUE))
  d2 <- d
  assay(d2)[1:6,a$test] <- 1e6
  altered <- validate_mva(d2,"g",folds=3,repeats=2)
  # Overwriting held-out cells can change the held-out missing count only.
  changed <- altered$splits[[1]]
  expect_equal(unname(changed$imputed["test"]),sum(is.na(assay(d2)[changed$features,changed$test])))
  expect_equal(unname(a$imputed["test"]),sum(is.na(assay(d)[a$features,a$test])))
  changed$imputed["test"] <- a$imputed["test"]
  expect_identical(a,changed)
  p <- v$predictions
  expect_equal(v$metrics$accuracy,as.numeric(tapply(p$observed==p$predicted,p$iteration,mean)))
  for(m in c("PLS-DA","OPLS-DA")){
    f <- validate_mva(d,"g",m,c("A","B"),folds=3,repeats=1)
    expect_equal(nrow(f$predictions),20)
    expect_true(all(f$predictions$predicted %in% c("A","B")))
  }
  r <- validate_mva(d,"age","OPLS",folds=3,repeats=1)
  expect_equal(r$metrics$RMSE,sqrt(mean((r$predictions$observed-r$predictions$predicted)^2)))
  expect_error(validate_mva(d,"g","OPLS-DA"),"class sizes")
  expect_error(validate_mva(d,"g",folds=11),"class sizes")
  expect_error(validate_mva(impute_na(d,method="zero"),"g"),"before global")
  expect_error(validate_mva(set_logged(d,"Area",TRUE),"g"),"before global")
})
test_that("history and export retain sample and feature identity",{
  d <- .cl_data()
  expect_equal(nrow(processing_history(d)),0)
  z <- normalize_pqn(impute_na(standardize_lipids(d),method="minDet"))
  expect_identical(processing_history(z)$operation,c("standardize","impute","PQN","set_logged","set_normalized"))
  expect_equal(length(processing_history(z,TRUE)[[2]]$imputed),2)
  path <- tempfile()
  bundle <- list(processed=z,report=check_lipid_data(z,group_col="g"))
  export_results(bundle,path)
  expect_identical(assay(readRDS(file.path(path,"results.rds"))$processed),assay(z))
  expect_true(file.exists(file.path(path,"processed","history.csv")))
  expect_error(export_results(bundle,path),"new output")
  expect_error(export_results(list("../a"=d),tempfile()),"simple names")
})
