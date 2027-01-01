set.seed(2601)
m <- matrix(rnorm(24*12,10),24,12,dimnames=list(
  paste(rep(c("PC","PE","TG"),each=8),paste0(30:37,":",0:3)),paste0("s",1:12)))
x <- as_lipidomics_experiment(m,logged=TRUE,normalized=TRUE)
x$g <- factor(rep(c("A","B","C"),4))
test_that("matrix and Skyline keys are preserved or rejected", {
  a <- cbind(id=rownames(m),m)
  rownames(a) <- NULL
  expect_equal(assay(as_lipidomics_experiment(a)),m)
  s <- data.frame(Peptide=rep(rownames(m)[1:2],2),Replicate=rep(c("A","B"),each=2),Area=1:4)
  expect_error(read_skyline(s[c(1,2,4,3),]),"transition order")
  expect_error(set_logged(x,"Area","yes"))
  expect_error(set_summarized(x,NA))
  z <- annotate_lipids("CL 16:0_18:1_18:2_18:2")
  expect_equal(c(z$total_cl,z$total_cs),c(70,5))
})
test_that("normalization uses measured profiles and preserves scale",{
  a <- m
  a[17,1] <- .1
  d <- as_lipidomics_experiment(a)
  rowData(d)$istd <- seq_len(nrow(d)) %in% c(1,9)
  f <- a[c(1,9),]/rowMeans(a[c(1,9),])
  expect_warning(u <- normalize_istd(d,log=FALSE),"mean of all")
  expect_equal(assay(u)[17,],a[17,]/colMeans(f))
  expect_equal(assay(u)[2,],a[2,]/f[1,])
  expect_true(is_normalized(u,"Area"))
  expect_error(normalize_istd(u),"already")
  ref <- sweep(a,2,apply(a/rowMeans(a),2,median),"/")
  expect_equal(assay(normalize_pqn(d, exclude_istd=FALSE)),log2(ref))
  # Estimate factors without the two standards, then scale every row.
  analytes <- a[-c(1,9),,drop=FALSE]
  factors <- apply(analytes/rowMeans(analytes),2,median)
  expect_equal(assay(normalize_pqn(d)),log2(sweep(a,2,factors,"/")))
  expect_lt(assay(normalize_pqn(d))[17,1],0)
  assay(d)[1,1] <- -Inf
  expect_error(normalize_pqn(d))
})
test_that("design and differential statistics agree with independent fit",{
  ds <- model.matrix(~g,as.data.frame(colData(x)))
  ref <- limma::topTable(limma::eBayes(limma::lmFit(m,ds)),coef=2,number=Inf,sort.by="none")
  z <- de_design(x,ds,coef=2)
  for (k in c("logFC","P.Value","adj.P.Val","t","B")) expect_equal(z[[k]],ref[[k]])
  expect_equal(de_analysis(x,"B-A")$logFC,de_analysis(x,B-A)$logFC)
  expect_error(de_design(x,ds[12:1,],coef=2),"order")
  expect_error(de_design(x,~0+g),"Specify")
  expect_error(de_analysis(x,"system('bad')"),"arithmetic")
  expect_error(de_analysis(set_logged(x,"Area",FALSE),B-A),"log2")
})
test_that("LSEA passes nperm to fgsea and retains original results",{
  de <- de_analysis(x,B-A)
  set.seed(11)
  z <- suppressWarnings(lsea(de,nperm=99,nproc=1))
  expect_true("nMoreExtreme" %in% names(z))
  expect_identical(attr(z,"de.results"),de)
  expect_error(lsea(rbind(de,de[1,])),"duplicate")
  expect_length(gen_lipidsets(c("PC 32:0","PC 34:1","PE 36:2")),1)
})
test_that("Workbench aligns by sample and separates repeated feature names",{
  b <- function(id) c(paste("#METABOLOMICS WORKBENCH STUDY_ID:ST000001 ANALYSIS_ID:",id,sep=""),
    "SUBJECT_SAMPLE_FACTORS\tP1\tA\tGroup:X\tPair=a=b",
    "SUBJECT_SAMPLE_FACTORS\tP2\tB\tGroup:Y\tPair=c=d",
    "MS_METABOLITE_DATA_START","Samples\tA\tB","Factors\tGroup:X\tGroup:Y",
    "PC 34:1\t1\t2","PE 36:2\t3\t4","MS_METABOLITE_DATA_END")
  p <- tempfile()
  writeLines(c(b("AN1"),b("AN2")),p)
  z <- read_mwTab(p)
  expect_equal(dim(z),c(4,2))
  expect_identical(anyDuplicated(rownames(z)),0L)
  expect_equal(z$Pair,c("a=b","c=d"))
  expect_equal(z$SubjectID,c("P1","P2"))
  expect_error(normalize_pqn(z),"Verify")
  expect_length(read_mwTab(p,combine=FALSE),2)
  writeLines(b("AN1")[-6],p)
  expect_error(read_mwTab(p))
})
test_that("TIC is a sum and CV equality is included",{
  d <- as_lipidomics_experiment(m)
  expect_equal(ggplot2::ggplot_build(plot_samples(d))$data[[1]]$y,
               unname(log2(colSums(m))))
  d <- d[1:2,1:3]
  assay(d)[1,] <- c(8,10,12)
  assay(d)[2,] <- 0
  expect_warning(y <- filter_by_cv(d),"undefined")
  expect_equal(rownames(y),rownames(d)[1])
})
test_that("strict metadata prevents lossy parsing",{
  expect_error(.mw_json('{"a":1,"a":2}',TRUE),"Duplicate JSON key")
  expect_error(.pairs("order:1|order:2"),"Duplicate")
  expect_equal(.pairs("time:10:02"),c(time="10:02"))
  s <- .mw_summary(c("study_id\tST001111","species\tMouse","analysis_type\tMS"))
  expect_equal(s$subject_species,"Mouse")
  expect_equal(s$study_type,"MS")
})
test_that("supervised response type and numerical subsets are honored",{
  x$group <- rep(1:2,6)
  o <- mva(x,method="OPLS-DA",group_col="group",permI=0)
  expect_equal(attr(o,"original_object")@typeC,"OPLS-DA")
  x$y <- 1:12
  expect_equal(nrow(mva(x,method="OPLS",group_col="y",groups=1:10,permI=0)$scores),10)
  expect_equal(ncol(mva(x,predI=2)$scores),2)
})
