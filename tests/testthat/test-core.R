test_that("ether spelling preserves both grouping levels and chain totals", {
  names <- c("PC(O-32:0)", "PC O-32:0", "PC(O-16:0/16:0)", "PC O-16:0/16:0")
  z <- annotate_lipids(names)
  expect_setequal(z$Molecule,names)
  expect_true(all(z$Class=="PC" & z$class_stub=="PCO"))
  expect_true(all(z$total_cl==32 & z$total_cs==0))
})
test_that("contrasts cannot silently pool incompatible annotations", {
  d <- data.frame(contrast="x",Molecule=c("PC 32:0","PC 34:1","PE 36:2"),
                  Class=c("PC","PC","PE"),total_cl=c(32,34,36),total_cs=0:2,
                  istd=FALSE,logFC=c(.1,-.3,.4),P.Value=c(1.1,.5,.2))
  expect_error(lsea(d,"P.Value"),"between")
  expect_error(lsea(d[,-1]),"Invalid LSEA")
  u <- rbind(d,transform(d,contrast="y",Class="PE"))
  expect_error(lsea(u),"Conflicting")
  expect_error(gen_lipidsets(u),"Conflicting")
  expect_error(gen_lipidsets(d,1.5),"positive integer")
  s <- data.frame(contrast="x",set=c("a","b"),padj=c(.049,.05),size=2)
  expect_identical(significant_lipidsets(s),list(x="a"))
  expect_error(significant_lipidsets(s,p.cutoff=2),"Invalid")
})
test_that("numeric strings, exclusions, and invalid observations are distinct", {
  a <- matrix(1:24,3,dimnames=list(c("PC 32:0","PC 34:1","PE 36:2"),letters[1:8]))
  m <- a
  storage.mode(m) <- "character"
  expect_equal(assay(as_lipidomics_experiment(m)),a)
  m[2,1] <- "bad"
  expect_error(as_lipidomics_experiment(m),"Non-numeric")
  d <- as_lipidomics_experiment(a)
  expect_error(normalize_pqn(d,exclude=2),"mask")
  expect_equal(colnames(normalize_pqn(d,exclude=seq_len(8)==2)),colnames(a)[-2])
  assay(d)[1,1] <- 0
  expect_error(normalize_pqn(d),"positive intensities")
  expect_equal(assay(normalize_pqn(d,log=FALSE))[1,1],0)
  assay(d)[1,1] <- NaN
  expect_error(impute_na(d,method="zero"),"NaN")
  expect_error(mva(d),"NaN")
})
test_that("supervised responses preserve sample identity", {
  set.seed(2601)
  m <- matrix(rnorm(24*12,10),24,12,dimnames=list(
    paste(rep(c("PC","PE","TG"),each=8),paste0(30:37,":",0:3)),paste0("s",1:12)))
  d <- as_lipidomics_experiment(m,logged=TRUE,normalized=TRUE)
  g <- setNames(rep(1:2,6),colnames(d))
  expect_error(mva(d,method="OPLS-DA",group_col=rev(g)),"sample IDs")
  expect_error(mva(d,method="OPLS-DA",group_col=g,orthoI=0),"orthoI")
  expect_error(mva(d,method="OPLS-DA",group_col=c(1,rep(2,11))),"replicated")
  z <- mva(d,method="OPLS-DA",group_col=g,permI=0)
  expect_equal(as.numeric(z$col_data[[z$group_col]]),unname(g))
  expect_identical(rownames(z$scores),colnames(d))
})
