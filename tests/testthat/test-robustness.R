.robust_input <- function(raw=FALSE) {
  set.seed(418)
  m <- matrix(rnorm(36*24,8),36,24,dimnames=list(
    paste(rep(c("PC","PE","TG"),each=12),paste0(30:41,":",0:2)),paste0("s",1:24)))
  m[1:8,13:24] <- m[1:8,13:24]+.9
  d <- as_lipidomics_experiment(if(raw) 2^m else m, logged=!raw,normalized=!raw)
  d$arm <- factor(rep(c("A","B"),each=12))
  d$subject <- rep(1:12,each=2)
  rowData(d)$istd <- seq_len(36)==36
  d
}

test_that("standards are excluded before moderation and multiple testing",{
  d <- .robust_input()
  design <- model.matrix(~arm,as.data.frame(colData(d)))
  fit <- de_design(d,design,coef=2)
  ref <- limma::eBayes(limma::lmFit(assay(d)[-36,],design))
  expect_equal(fit$t,unname(ref$t[,2]))
  expect_equal(fit$adj.P.Val,unname(p.adjust(ref$p.value[,2],"BH")))
  expect_identical(attr(fit,"fit_settings")$excluded_standards,rownames(d)[36])
  expect_equal(nrow(de_analysis(d,B-A,exclude_istd=FALSE)),36)
  expect_null(attr(fit,"set_model"))
  expect_error(lsea(fit,method="camera"),"keep_model")
  expect_error(lsea(fit,"P.Value"),"Unsigned")
  expect_error(lsea(fit,"adj.P.Val"),"Unsigned")
  rowData(d)$istd <- rep(TRUE,nrow(d))
  expect_error(de_analysis(d,B-A),"No analytes")
})

test_that("optional moderation and signed t ranking match limma and fgsea",{
  skip_if_not_installed("statmod")
  d <- .robust_input()
  z <- de_analysis(d,B-A,robust=TRUE,trend=TRUE)
  design <- model.matrix(~arm,as.data.frame(colData(d)))
  fit <- limma::eBayes(limma::lmFit(assay(d)[-36,],design),robust=TRUE,trend=TRUE)
  expect_equal(z$t,unname(fit$t[,2]))
  set.seed(4)
  a <- suppressWarnings(lsea(z,rank.by="t",nperm=199,nproc=1))
  ranked <- attr(a,"ranked_data")
  expect_equal(ranked$t,z$t[match(ranked$Molecule,z$Molecule)])
  set.seed(4)
  ref <- suppressWarnings(fgsea::fgsea(attr(a,"sets"),setNames(ranked$t,ranked$Molecule),
          minSize=2,nperm=199,nproc=1))
  expect_equal(a$NES,ref$NES[match(a$set,ref$pathway)])
})

test_that("CAMERA and FRY use the original sample model on the eligible universe",{
  d <- .robust_input()
  fit <- de_analysis(d,B-A,A-B,keep_model=TRUE)
  z <- fit[rev(which(fit$contrast=="B - A" & fit$Molecule!=fit$Molecule[1])),]
  expect_true(nrow(z)>0)
  ids <- match(z$Molecule,rowData(d)$Molecule)
  design <- model.matrix(~arm,as.data.frame(colData(d)))
  index <- split(seq_along(ids),paste0("Class_",z$Class))
  for (method in c("camera","fry")) {
    res <- lsea(z,method=method,collections="Class")
    ref <- if(method=="camera") limma::camera(assay(d)[ids,],index,design,contrast=2,inter.gene.cor=NA_real_) else
      limma::fry(assay(d)[ids,],index,design,contrast=2)
    expect_equal(res$pval,ref[res$set,"PValue"])
    expect_equal(res$padj,p.adjust(res$pval,"BH"))
    expect_false("NES" %in% names(res))
    expect_equal(res$direction,ref[res$set,"Direction"])
  }
  expect_error(lsea(z,method="camera",nperm=100),"only to fgsea")
  z$Molecule[1] <- "PC 99:1"
  expect_error(lsea(z,method="fry"),"retained model")
})

test_that("within-class backgrounds and per-collection minimums are respected",{
  d <- .robust_input()
  z <- de_design(d,~arm,coef=2,keep_model=TRUE)
  sizes <- c(total_cl=2,total_cs=3)
  res <- lsea(z,method="camera",within_class=TRUE,min_size=sizes)
  expect_false(any(grepl("^total_cl",res$set)))
  expect_equal(nrow(res),9)
  expect_equal(res$padj,p.adjust(res$pval,"BH"))
  pc <- z$Class=="PC"
  index <- split(seq_len(sum(pc)),paste0("total_cs_PC:",z$total_cs[pc]))
  ref <- limma::camera(assay(d)[which(pc),],index,attr(z,"design"),contrast=2,inter.gene.cor=NA_real_)
  expect_equal(res$pval[match(rownames(ref),res$set)],ref$PValue)
  p <- plot_enrichment(z,significant_lipidsets(res,1),"unsat")
  expect_true(all(grepl(":",p$data$collection)))
  expect_error(gen_lipidsets(z,min_size=c(Class=2)),"per selected")
  expect_error(lsea(z,within_class=TRUE,collections="Class"),"Within-class")
})

test_that("QC masks determine CV and reference without dropping study samples",{
  d <- .robust_input(TRUE)
  assay(d)[,1:3] <- cbind(1:36,1:36*2,1:36*10)
  q <- seq_len(ncol(d))<=3
  expect_equal(plot_molecules(d,qc=q)$data,plot_molecules(d[,q])$data)
  norm <- normalize_pqn(d,exclude="s24",reference="qc",qc=q,log=FALSE)
  x <- assay(d)[,-24]
  ref <- apply(x[,1:3],1,median)
  # Row 36 is the standard. Only analytes determine the default factors.
  factors <- apply(x[-36,,drop=FALSE]/ref[-36],2,median)
  expect_equal(assay(norm),sweep(x,2,factors,"/"))
  legacy <- normalize_pqn(d,exclude="s24",reference="qc",qc=q,log=FALSE,
                          exclude_istd=FALSE)
  expect_equal(assay(legacy),sweep(x,2,apply(x/ref,2,median),"/"))
  expect_equal(metadata(norm)$processing[[2]]$reference_samples,colnames(d)[q])
  med <- normalize_pqn(d,exclude=NULL,reference="median")
  expect_equal(metadata(med)$processing[[1]]$reference,apply(assay(d),1,median))
  assay(d)[1:5,2] <- 1:5
  filtered <- filter_by_cv(d,20,qc=c("s1","s2"))
  expect_identical(assay(filtered),assay(d)[1:5,])
  expect_error(normalize_pqn(d,reference="qc",qc=q,exclude=q),"No QC")
  expect_error(filter_by_cv(d,qc=setNames(q,rev(colnames(d)))),"order")
  expect_error(filter_by_cv(d,qc="s1"),"two samples")
})

test_that("subject-blocked outer validation keeps repeated visits together",{
  d <- .robust_input(TRUE)
  assay(d)[2,1] <- NA_real_
  caller_seed <- .Random.seed
  v <- validate_mva(d,"arm",block="subject",repeats=2,folds=3)
  expect_identical(.Random.seed, caller_seed)
  expect_equal(nrow(v$predictions),48)
  for(a in v$splits) {
    expect_length(intersect(a$train_subjects,a$test_subjects),0)
    expect_equal(sum(a$imputed),1)
    expect_equal(a$reference,rowMeans(assay(d)[-36,a$train],na.rm=TRUE))
  }
  d$subject <- rep(1:12,2)
  v <- validate_mva(d,"arm","OPLS-DA",block="subject",repeats=1,folds=3)
  expect_true(all(vapply(v$splits,function(a) !length(intersect(a$train_subjects,a$test_subjects)),logical(1))))
  expect_error(validate_mva(d,"arm",block="arm"),"independent subjects")
  d$subject[1] <- NA
  expect_error(validate_mva(d,"arm",block="subject"),"Missing subject")
})
