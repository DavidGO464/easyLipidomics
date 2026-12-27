#' Repeated out-of-fold validation of fixed supervised models
#'
#' @param data A summarized LipidomicsExperiment of independent samples.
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
#' @param scaleC Scaling method passed to ropls.
#' @details Excludes internal standards. Select biological samples explicitly.
#' No automatic blank filtering, component tuning, group blocking or global imputation.
#' Training means impute both partitions on the analysis scale. Training-only
#' variance filters and scaling are learned separately in each split.
#' The internal ropls Q2 is not used. Do not tune on these predictions.
#' @return List with predictions, per-repeat metrics, split audit and settings.
#' Balanced accuracy is the unweighted mean of class recalls. Regression
#' Q2 uses squared errors relative to each training split response mean.
#' @export
validate_mva <- function(data,group_col,method=c("PLS-DA","OPLS-DA","OPLS"),
                         groups=NULL,measure="Area",folds=5L,repeats=3L,seed=2601L,
                         pqn=TRUE,log2_transform=TRUE,
                         predI=if(method=="PLS-DA") 2L else 1L,
                         orthoI=if(method=="PLS-DA") 0L else 1L,
                         scaleC=c("standard","pareto","center","none")) {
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
  past <- metadata(data)$processing
  if(is_logged(data,measure) || is_normalized(data,measure) ||
     any(vapply(past,function(e) e$operation %in% c("impute","PQN","ISTD","filter_cv") &&
                  identical(e$measure,measure),logical(1))))
    stop("Supply raw linear data before global preprocessing")
  .ids(colnames(data),"sample")
  .ids(rownames(data),"feature")
  if(!is.character(group_col) || length(group_col)!=1 || !group_col %in% names(colData(data)))
    stop("Unknown response column")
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
  standards <- rowData(data)$istd
  if(!is.logical(standards)||anyNA(standards)) stop("Invalid standard flags")
  x <- t(assay(data,measure)[!standards,,drop=FALSE])
  .check_signal(x)
  if(folds>nrow(x) || nrow(x)-ceiling(nrow(x)/folds)<4 ||
     any(rowSums(!is.na(x))==0)) stop("Insufficient training data or empty sample")
  if(log2_transform && any(x<=0,na.rm=TRUE)) stop("Log2 requires positive intensities")
  settings <- list(method=method,measure=measure,group_col=group_col,groups=groups,
    folds=folds,repeats=repeats,seed=seed,pqn=pqn,log2_transform=log2_transform,
    predI=predI,orthoI=orthoI,scaleC=scaleC,imputation="training mean")
  old <- if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) get(".Random.seed",.GlobalEnv)
  on.exit(if(is.null(old)) rm(".Random.seed",envir=.GlobalEnv) else
            assign(".Random.seed",old,.GlobalEnv),add=TRUE)
  set.seed(seed)
  strata <- if(da) split(seq_along(y),y) else list(seq_along(y))
  partitions <- lapply(seq_len(repeats),function(r) {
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
        train=rownames(a),test=rownames(b),reference=split_data$reference,
        means=split_data$means,features=colnames(a),center=fit@xMeanVn,scale=fit@xSdVn)
    }
    predictions[[r]] <- data.frame(iteration=r,fold=f,sample=rownames(x),observed=y,
                                   predicted=pred,stringsAsFactors=FALSE)
    metrics[[r]] <- if(da) data.frame(iteration=r,accuracy=mean(pred==y),
      balanced_accuracy=mean(tapply(pred==y,y,mean))) else
      data.frame(iteration=r,RMSE=sqrt(mean((pred-y)^2)),Q2=1-sum((pred-y)^2)/sum((baseline-y)^2))
  }
  list(predictions=do.call(rbind,predictions),metrics=do.call(rbind,metrics),
       splits=audit,settings=settings)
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
  x[missing] <- mu[missing[,2]]
  variance <- apply(x[train,,drop=FALSE],2,stats::var)
  keep <- is.finite(variance) & variance>0
  if(sum(keep)<2) stop("Insufficient varying training features")
  list(x=x[,keep,drop=FALSE],reference=if(pqn) ref else NULL,means=mu[keep])
}
