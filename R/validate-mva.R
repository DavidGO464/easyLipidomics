#' Repeated out-of-fold validation of fixed supervised models
#'
#' @param data A summarized LipidomicsExperiment with independent subjects.
#' Supply unnormalized linear intensities before global preprocessing.
#' @param group_col Name of response column. Numeric for OPLS.
#' @param method PLS-DA, binary OPLS-DA or continuous OPLS.
#' @param groups Optional class labels to keep.
#' @param measure Assay to use.
#' @param folds Number of folds. Each class must have at least this many samples.
#' @param repeats Number of complete partitions.
#' @param seed Integer random seed.
#' @param pqn Estimate a PQN reference inside each training split.
#' @param log2_transform Apply log2 after optional normalization. Requires positive values.
#' @param predI Fixed predictive components. Defaults to two for PLS-DA and one otherwise.
#' @param orthoI Fixed orthogonal components. Zero for PLS-DA and one otherwise by default.
#' @param block Optional sample metadata column naming independent subjects.
#' All visits of a subject stay together, including subjects changing classes.
#' Each class needs at least as many distinct subjects as folds. Scores weight
#' samples equally, so subjects with more visits contribute more predictions.
#' @param scaleC Scaling method passed to ropls.
#' @details Excludes internal standards. Select biological samples explicitly.
#' Use the original assay before easyOmicsCorrect. Returned assays are
#' rejected even on the linear scale. A temporary fill is distinct from final
#' imputation, but the returned assay cannot certify fold-specific fitting.
#' Previously processed matrices without metadata cannot be detected.
#' No automatic blank filtering, component tuning or global imputation.
#' Training means impute both partitions on the analysis scale. Training-only
#' variance filters and scaling are learned separately in each split.
#' The internal ropls Q2 is not used. Do not tune on these predictions.
#' @return List with predictions, per-repeat metrics, split audit and settings.
#' Balanced accuracy is the unweighted mean of class recalls. Regression
#' Q2 uses squared errors relative to each training split response mean.
#' @examples
#' # Simulated data illustrate the split, not predictive performance.
#' set.seed(2601)
#' x <- matrix(rlnorm(24 * 32, 4), 24, dimnames = list(
#'   paste("PC", paste0(30:53, ":", 0:3)), paste0("sample", 1:32)))
#' d <- as_lipidomics_experiment(x)
#' d$subject <- rep(1:16, each = 2)
#' d$arm <- rep(c("A", "B"), each = 16)
#' cv <- validate_mva(d, "arm", block = "subject", folds = 4,
#'     repeats = 1)
#' cv$metrics
#' @export
validate_mva <- function(data,group_col,method=c("PLS-DA","OPLS-DA","OPLS"),
                         groups=NULL,measure="Area",folds=5L,repeats=3L,seed=2601L,
                         pqn=TRUE,log2_transform=TRUE,
                         predI=if(method=="PLS-DA") 2L else 1L,
                         orthoI=if(method=="PLS-DA") 0L else 1L,
                         scaleC=c("standard","pareto","center","none"), block=NULL) {
  method <- match.arg(method)
  scaleC <- match.arg(scaleC)
  validObject(data)
  .ready(data,measure)
  .flag(pqn)
  .flag(log2_transform)
  for(v in list(folds,repeats,predI,seed)) .valid_size(v)
  if(seed>.Machine$integer.max || folds<2 || !is.numeric(orthoI) ||
     length(orthoI)!=1 || !is.finite(orthoI) || orthoI<0 || orthoI!=floor(orthoI) ||
     (method=="PLS-DA" && orthoI!=0) ||
     (method!="PLS-DA" && (orthoI<1 || predI!=1))) stop("Invalid validation settings")
  if(!inherits(data,"LipidomicsExperiment")) stop("Expected LipidomicsExperiment")
  if(!is_summarized(data)) stop("Summarize transitions first")
  .check_cv_history(data, measure)
  .ids(colnames(data),"sample")
  .ids(rownames(data),"feature")
  if(!is.character(group_col) || length(group_col)!=1 || !group_col %in% names(colData(data)))
    stop("Unknown response column")
  original_ids <- colnames(data)
  y <- data[[group_col]]
  da <- method!="OPLS"
  if(!is.null(groups)) {
    if(!da || length(groups)<2 || anyNA(groups) || anyDuplicated(groups) ||
       !all(groups %in% y)) stop("Invalid groups")
    keep <- y %in% groups
    data <- data[,keep]
    y <- y[keep]
  }
  if(anyNA(y) || any(!nzchar(trimws(as.character(y))))) stop("Missing response")
  if(da) {
    y <- factor(y)
    if(nlevels(y)<2 || min(table(y))<folds || (method=="OPLS-DA" && nlevels(y)!=2))
      stop("Check class sizes and folds")
  } else if(!is.numeric(y) || any(!is.finite(y)) || length(unique(y))<2)
    stop("Invalid continuous response")
  subjects <- NULL
  if (!is.null(block)) {
    if (!is.character(block) || length(block)!=1 || !block %in% names(colData(data)))
      stop("block must name a subject ID column in colData")
    ids <- data[[block]]
    if (anyNA(ids) || length(ids)!=ncol(data) || any(!nzchar(trimws(as.character(ids)))))
      stop("Missing subject IDs in block column")
    subjects <- as.character(ids)
    if (length(unique(subjects))<folds || (da && any(colSums(table(subjects,y)>0)<folds)))
      stop("Too few independent subjects for the requested folds. Reduce folds or review block IDs.")
  }
  standards <- rowData(data)$istd
  if(!is.logical(standards)||anyNA(standards)) stop("Invalid standard flags")
  x <- t(assay(data,measure)[!standards,,drop=FALSE])
  .check_signal(x)
  if(folds>nrow(x) || nrow(x)-ceiling(nrow(x)/folds)<4 ||
     any(rowSums(!is.na(x))==0)) stop("Insufficient training data or empty sample")
  if(log2_transform && any(x<=0,na.rm=TRUE)) stop("Log2 requires positive intensities")
  settings <- list(method=method,measure=measure,group_col=group_col,groups=groups,
    folds=folds,repeats=repeats,seed=seed,pqn=pqn,log2_transform=log2_transform,
    block=block,excluded_samples=setdiff(original_ids,colnames(data)),
    excluded_standards=rownames(data)[standards],
    predI=predI,orthoI=orthoI,scaleC=scaleC,imputation="training mean")
  withr::with_seed(seed, {
    strata <- if(da) split(seq_along(y),y) else list(seq_along(y))
    partitions <- lapply(seq_len(repeats),function(r) {
      if (!is.null(subjects)) return(.subject_partition(subjects,if(da) y else rep(1,length(y)),folds))
      f <- integer(length(y))
      for(i in strata) f[i] <- sample(rep(sample.int(folds),length.out=length(i)))
      f
    })
    audit <- predictions <- metrics <- list()
    for(r in seq_len(repeats)) {
      f <- partitions[[r]]
      pred <- if(da) rep(NA_character_,length(y)) else rep(NA_real_,length(y))
      baseline <- numeric(length(y))
      for(j in seq_len(folds)) {
        test <- f==j
        train <- !test
        if(sum(train)<4 || (!da && stats::sd(y[train])==0)) stop("Insufficient training variation")
        split_data <- .cv_prepare(x,train,pqn,log2_transform)
        a <- split_data$x[train,,drop=FALSE]
        b <- split_data$x[test,,drop=FALSE]
        if(predI+orthoI>min(nrow(a)-1,ncol(a))) stop("Too many components for fold")
        fit <- ropls::opls(a,y[train],predI=predI,orthoI=orthoI,scaleC=scaleC,
          crossvalI=min(7L,nrow(a)),permI=0,fig.pdfC="none",info.txtC="none")
        if(fit@typeC!=method || ncol(fit@scoreMN)!=predI || (orthoI>0 && ncol(fit@orthoScoreMN)!=orthoI))
          stop("Component count changed during fitting")
        out <- ropls::predict(fit,b)
        if(length(out)!=sum(test) || anyNA(out) ||
           (!is.null(names(out)) && !identical(names(out),rownames(b))) ||
           (da && any(!as.character(out) %in% levels(y))) || (!da && any(!is.finite(out))))
          stop("Invalid held-out predictions")
        pred[test] <- if(da) as.character(out) else as.numeric(out)
        if(!da) baseline[test] <- mean(y[train])
        audit[[length(audit)+1L]] <- list(iteration=r,fold=j,
          train_subjects=unique(subjects[train]),test_subjects=unique(subjects[test]),
          imputed=split_data$imputed,
          train=rownames(a),test=rownames(b),reference=split_data$reference,
          means=split_data$means,features=colnames(a),center=fit@xMeanVn,scale=fit@xSdVn)
      }
      predictions[[r]] <- data.frame(iteration=r,fold=f,sample=rownames(x),observed=y,
                                     predicted=pred,stringsAsFactors=FALSE)
      if (!is.null(subjects)) predictions[[r]]$subject <- subjects
      metrics[[r]] <- if(da) data.frame(iteration=r,accuracy=mean(pred==y),
        balanced_accuracy=mean(tapply(pred==y,y,mean))) else
        data.frame(iteration=r,RMSE=sqrt(mean((pred-y)^2)),Q2=1-sum((pred-y)^2)/sum((baseline-y)^2))
    }
    list(predictions=do.call(rbind,predictions),metrics=do.call(rbind,metrics),
         splits=audit,settings=settings)
  })
}

.cv_prepare <- function(x,train,pqn,log2_transform) {
  ref <- colMeans(x[train,,drop=FALSE],na.rm=TRUE)
  keep <- is.finite(ref) & (!pqn | ref>0)
  if(!any(keep)) stop("No training features available")
  x <- x[,keep,drop=FALSE]
  ref <- ref[keep]
  if(pqn) {
    factor <- apply(sweep(x,2,ref,"/"),1,stats::median,na.rm=TRUE)
    if(any(!is.finite(factor)|factor<=0)) stop("Invalid fold PQN factor")
    x <- sweep(x,1,factor,"/")
  }
  if(log2_transform) x <- log2(x)
  mu <- colMeans(x[train,,drop=FALSE],na.rm=TRUE)
  missing <- which(is.na(x),arr.ind=TRUE)
  imputed <- is.na(x)
  x[missing] <- mu[missing[,2]]
  variance <- apply(x[train,,drop=FALSE],2,stats::var)
  keep <- is.finite(variance) & variance>0
  if(sum(keep)<2) stop("Insufficient varying training features")
  list(x=x[,keep,drop=FALSE],reference=if(pqn) ref else NULL,means=mu[keep],
       imputed=c(train=sum(imputed[train,keep,drop=FALSE]),test=sum(imputed[!train,keep,drop=FALSE])))
}

# Allocate whole subjects, preferentially filling missing classes, then balancing
# relative class counts. Random tie breaks are controlled by the caller's seed.
.subject_partition <- function(subjects,labels,k) {
  counts <- table(subjects,labels)
  target <- colSums(counts)/k
  for(attempt in seq_len(100)) {
    load <- matrix(0,k,ncol(counts))
    assignment <- integer(nrow(counts))
    priority <- rowSums(sweep(counts,2,target,"/"))
    for(i in order(-priority*stats::runif(length(priority),0.8,1.2))) {
      z <- counts[i,]
      missing <- rowSums(load[,z>0,drop=FALSE]==0)
      cost <- as.numeric(load %*% (z/target^2))
      j <- order(-missing,cost,stats::runif(k))[1]
      assignment[i] <- j
      load[j,] <- load[j,]+z
    }
    if(all(load>0)) return(assignment[match(subjects,rownames(counts))])
  }
  stop("Could not balance classes across subject blocks. Reduce folds or review subjects.")
}

.check_cv_history <- function(data, measure) {
  info <- metadata(data)
  if (is_logged(data, measure) || is_normalized(data, measure))
    stop("Supply raw linear data before global preprocessing")
  # Only inspect the selected output. The original assay may coexist with it.
  index <- info[["easyOmicsCorrect"]]
  history <- info[["processing"]]
  recorded <- function(operations) {
    any(vapply(history, function(event) {
      isTRUE(event[["measure"]] == measure) &&
        isTRUE(event[["operation"]] %in% operations)
    }, logical(1)))
  }
  if (recorded(c("impute", "PQN", "ISTD", "filter_cv")))
    stop("Supply raw linear data before global preprocessing")
  if (measure %in% names(index) || recorded("easyOmicsCorrect")) {
    entry <- index[[measure]]
    # Masks describe different operations. Neither establishes that a fit
    # excluded the held-out subjects, even if all output values are finite.
    reason <- if ("imputation" %in% entry[["prior"]] || any(entry[["imputed"]] %in% TRUE)) {
      "final imputation"
    } else if (any(entry[["temporary"]] %in% TRUE)) {
      "temporary filling during fitting"
    } else {
      "processing outside the validation splits"
    }
    stop("Supply raw linear data before global preprocessing. Assay ", measure,
         " is an easyOmicsCorrect output (", reason, "). Select the original assay.")
  }
  invisible(TRUE)
}
