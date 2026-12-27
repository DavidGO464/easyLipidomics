test_that("concordant sum and molecular assignments are checked in batches", {
  v <- c("TAG(16:0_18:1_18:2)","DAG 16:0 / 18:1","PC 34:1|PC 16:0_18:1",
         "PE 36:2; PE 18:1/18:1","PC 34:2|PC 16:0/18:1","PC 16:0/16:0/16:0",
         "PC 18:18/16:0","PC 34:1; PE 16:0/18:1")
  a <- annotate_lipids(v,"ignore")
  b <- annotate_lipids(v,"ignore",TRUE)
  expect_equal(a$total_cl,c(52,34,34,36,rep(NA_real_,4)))
  expect_equal(a$total_cs,c(3,1,1,2,rep(NA_real_,4)))
  expect_equal(a$Class[1:4],c("TG","DG","PC","PE"))
  expect_identical(a$status,b$status)
  expect_identical(a$Molecule,v)
  expect_true(all(a$status[5:8]=="review"))
  expect_equal(nrow(annotate_lipids(v,"remove")),4)
})

test_that("measured features stay separate through differential modeling",{
  set.seed(1401)
  v <- c("PC 34:1","PC 16:0/18:1","PC 16:1/18:0","PC 16:0_18:1","PE 36:2","PE 38:3",
         "TG 52:3","TG 54:4")
  x <- matrix(rnorm(8*12,10),8,dimnames=list(v,paste0("S",1:12)))
  d <- as_lipidomics_experiment(x,logged=TRUE,normalized=TRUE)
  d$g <- factor(rep(c("A","B"),6))
  expect_identical(rownames(d),v)
  expect_identical(rowData(d)$possible_overlap,c(rep(TRUE,4),rep(FALSE,4)))
  expect_false(any(annotate_lipids(v[2:3])$possible_overlap))
  r <- de_analysis(d,B-A)
  expect_equal(nrow(r),8)
  expect_equal(r$logFC,unname(rowMeans(x[,d$g=="B"])-rowMeans(x[,d$g=="A"])))
  expect_error(lsea(r),"overlap")
  set.seed(11)
  ans <- suppressWarnings(lsea(r,allow_overlap=TRUE,nperm=99,BPPARAM=BiocParallel::SerialParam()))
  expect_setequal(attr(ans,"overlap_review")[[1]],v[1:4])
  expect_setequal(attr(ans,"sets")$Class_PC,v[1:4])
  r$status[1] <- "partial"
  expect_error(lsea(r,allow_overlap=TRUE),"partial")
  rowData(d)$istd[5] <- TRUE
  y <- update_molecule_names(d,"PE 36:2","PE 36:1")
  expect_identical(rowData(y)$istd,rowData(d)$istd)
  expect_equal(rowData(y)$total_cs[5],1)
  expect_equal(assay(y),x)
})

test_that("linear CV drives plots and filtering, and explicit exclusions are audited",{
  m <- matrix(c(8,10,12,1,2,3),2,byrow=TRUE,dimnames=list(c("PC 34:1","PE 36:2"),letters[1:3]))
  a <- as_lipidomics_experiment(m)
  b <- as_lipidomics_experiment(log2(m),logged=TRUE)
  for (d in list(a,b)) {
    expect_equal(ggplot2::ggplot_build(plot_molecules(d))$data[[1]]$y,c(20,50),tolerance=1e-9)
    expect_equal(rownames(filter_by_cv(d,21)),rownames(m)[1])
  }
  p <- normalize_pqn(a,exclude="b",log=FALSE)
  expect_identical(colnames(p),c("a","c"))
  expect_equal(metadata(p)$processing[[1]]$excluded,"b")
  expect_error(normalize_pqn(a,exclude="typo"),"Unknown")
  expect_error(normalize_pqn(a,exclude=c("a","a")),"duplicate")
  expect_error(normalize_pqn(a,exclude=colnames(a)),"exclude all")
  assay(a)[1,1] <- NA
  z <- impute_na(a,method="zero")
  expect_identical(metadata(z)$processing[[1]]$imputed,0)
  expect_error(impute_na(a,method="knn",K=3),"smaller")
  expect_error(impute_na(a,method="svd",K=3),"smaller")
})

test_that("composition plots use recorded classifications and contrasts",{
  d <- data.frame(Molecule=c("PC 32:0","PE 34:1"),Class=c("custom","PE"),
    istd=c(FALSE,TRUE),total_cl=c(32,34),total_cs=0:1,contrast="x",logFC=c(1,2))
  p <- plot_chain_distribution(d)
  expect_equal(as.character(p$data$Class),"custom")
  expect_equal(p$data$logFC,1)
  expect_error(plot_chain_distribution(d,"missing"),"Unknown contrast")
})

test_that("matching ID columns are resolved without guessing conflicting labels",{
  a <- matrix(1:12,3,dimnames=list(c("PC 34:1","PC 36:2","TG 50:1"),letters[1:4]))
  expect_equal(assay(as_lipidomics_experiment(cbind(id=rownames(a),a))),a)
  expect_error(as_lipidomics_experiment(cbind(id=rev(rownames(a)),a)),"Conflicting identifiers")
})

test_that("different contrast universes have separate eligible sets",{
  m <- paste(rep(c("PC","PE","TG"),each=5),paste0(30:34,":",0:4))
  d <- annotate_lipids(m)
  d$contrast <- "A"
  d$logFC <- seq(-1.31,2,length.out=15)
  e <- d[1:10,]
  e$contrast <- "B"
  set.seed(803)
  z <- suppressWarnings(lsea(rbind(d,e),nperm=99,BPPARAM=BiocParallel::SerialParam()))
  sets <- attr(z,"sets_by_contrast")
  expect_true("Class_TG" %in% names(sets$A))
  expect_false("Class_TG" %in% names(sets$B))
  expect_setequal(z$set[z$contrast=="B"],names(sets$B))
})

test_that("QC history distinguishes uncertain assignments and direct standards",{
  a <- matrix(1:12,3,dimnames=list(c("PI 34:1p","PI 36:2","PI 32:1"),letters[1:4]))
  expect_warning(d <- as_lipidomics_experiment(a),"Partial annotation")
  rowData(d)$istd <- c(FALSE,TRUE,FALSE)
  expect_warning(z <- normalize_istd(d,log=FALSE),"Verify class")
  expect_identical(metadata(z)$processing[[1]]$pending,"PI 34:1p")
  expect_equal(unname(metadata(z)$processing[[1]]$coverage),rep(1,3))
})

test_that("vacant positions and ether prefixes are interpreted by family",{
  x <- c("DG 14:0/16:1/0:0","DAG 18:0/0:0/18:1","plasmenylPC 18:0/22:2",
         "plasmenylPE 16:0/18:1","plasmanylPC 16:0/18:2","DG 16:0/18:1/20:4")
  a <- annotate_lipids(x,"ignore",TRUE)
  expect_identical(a$status,c(rep("parsed",5),"review"))
  expect_equal(a$total_cl,c(30,36,40,34,34,NA))
  expect_equal(a$total_cs,c(1,1,2,1,2,NA))
  expect_identical(a$linkage[3:5],c("P-","P-","O-"))
  expect_true(is.na(a$chain3[1]) && is.na(a$notation2[2]))
  expect_equal(a$subclass[3:5],c("PCP","PEP","PCO"))
})
