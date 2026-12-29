#' Impute missing values in a LipidomicsExperiment
#'
#' @param data LipidomicsExperiment object.
#' @param measure Which measure to use as intensity, usually Area,
#'   Area Normalized or Height. Default is `Area`.
#' @param method The imputation method to use. The first seven methods use the
#' `imputeLCMD` package. These include \itemize{
#'   \item knn    Wraps [imputeLCMD::impute.wrapper.KNN()]. Default. This requires an
#'   additional argument `K` (Number of neighbors used to infer the missing data).
#'   \item svd    Wraps [imputeLCMD::impute.wrapper.SVD()]. This requires an
#'   additional argument `K` (Number of principal components to use).
#'   \item mle    Wraps [imputeLCMD::impute.wrapper.MLE()],
#'   \item QRILC   Quantile regression for left-censored data.
#'   \item minDet    Wraps [imputeLCMD::impute.MinDet()],
#'   \item minProb    Wraps [imputeLCMD::impute.MinProb()],
#'   \item zero    Wraps [imputeLCMD::impute.ZERO()].
#'   \item missForest    Iterative random forest regression via
#'   [missForest::missForest()]. Requires missForest 1.6.1 or later.
#'   Samples are observations and assay features are variables. All columns
#'   and rows of the selected assay participate, without clinical metadata.
#'   Subset samples and features before imputation. Avoid combining training
#'   and held-out samples when evaluating predictive performance.
#'  }

#' MLE rejects missingness patterns outside the signed integer range of norm,
#' constant columns, insufficient observations and engine warnings.
#' MLE uses the random generator in norm via imputeLCMD. In some builds
#' repeated calls differ even after set.seed(). Archive the imputed matrix.
#' NaN and infinite inputs must be resolved explicitly. Processing history stores
#' imputed positions and values. With no missing values, the object is unchanged
#' after parameter checks. K must be smaller than the row count for KNN or
#' both dimensions for SVD when imputing.
#' @param ... Other arguments passed to the imputation method. For missForest
#'   use named arguments only: ntree (100), maxiter (10), mtry (floor of
#'   square root of feature count), backend ("ranger" or "randomForest"),
#'   verbose, decreasing, replace, variablewise and seed. A non-negative
#'   integer seed uses withr to restore the calling RNG state. Omit it
#'   to use the current R random stream. Computation is serial.
#'   Processing history includes effective settings, package versions and
#'   the native OOB error. With variablewise=TRUE the numeric metric is MSE
#'   per feature. The native estimate is not a held-out validation.
#'
#' @return LipidomicsExperiment object with missing values imputed.
#' @export
#' @importFrom imputeLCMD impute.wrapper.KNN impute.wrapper.SVD impute.wrapper.MLE
#' @importFrom imputeLCMD impute.QRILC impute.MinDet impute.MinProb impute.ZERO
#'
#' @examples
#' data(data_normalized)
#'
#' # Replace with values calculated using K-nearest neighbors
#' impute_na(data_normalized, "Area", "knn", 10)
#'
#' # Replace with values calculated from the first K principal components
#' impute_na(data_normalized, "Area", "svd", 3)
#'
#' # Replace with Maximum likelihood estimates
#' impute_na(data_normalized[,1:10], "Area", "mle")
#'
#' # Replace with randomly drawn values from a truncated distribution
#' impute_na(data_normalized, "Area", "QRILC")
#'
#' # Replace with a minimal value
#' impute_na(data_normalized, "Area", "minDet")
#'
#' # Replace with randomly drawn values from a Gaussian distribution
#' # cerntered around a minimal value
#' impute_na(data_normalized, "Area", "minProb")
#'
#' # Replace with zero (not recommended)
#' impute_na(data_normalized, "Area", "zero")
#' 
#' if (requireNamespace("missForest", quietly=TRUE) &&
#'     utils::packageVersion("missForest") >= "1.6.1" &&
#'     requireNamespace("withr", quietly=TRUE)) {
#'   example_data <- data_normalized[1:12, 1:20]
#'   assay(example_data, "Area")[1, 3] <- NA_real_
#'   filled <- impute_na(example_data, method="missForest",
#'                       seed=42, ntree=50, maxiter=3)
#'   metadata(filled)$processing[[length(metadata(filled)$processing)]]$OOBerror
#' }
impute_na <- function(data, measure = "Area",
  method = c("knn", "svd", "mle", "QRILC", "minDet", "minProb", "zero", "missForest"), ...) {
  method <- match.arg(method)
  fun <- c(knn=impute.wrapper.KNN, svd=impute.wrapper.SVD, mle=impute.wrapper.MLE,
    QRILC=impute.QRILC, minDet=impute.MinDet, minProb=impute.MinProb,
    zero=impute.ZERO
  )[[method]]

  .ready(data,measure)
  mat <- assay(data, measure)
  if (any(is.nan(mat))) stop("Resolve NaN before imputation")
  original <- mat
  if (any(is.infinite(mat)) || any(rowSums(!is.na(mat))==0) || any(colSums(!is.na(mat))==0))
    stop("Infinite values or entire missing rows/columns")
  if (method %in% c("knn","svd")) {
    args <- list(...)
    k <- if ("K" %in% names(args)) args$K else if (length(args)) args[[1]]
    if (!is.numeric(k) || length(k)!=1 || !is.finite(k) || k<1 || k!=floor(k))
      stop("Specify a positive integer K")
  }
  if (!anyNA(original)) return(data)
  if (method=="knn" && k>=nrow(original)) stop("K must be smaller than the number of rows")
  if (method=="svd" && k>=min(dim(original))) stop("K must be smaller than both dimensions")
  if (method == "mle") {
    # norm::prelim.norm computes 1 + sum(2^(j-1)) at missing columns j.
    # Column 31 is safe unless all first 31 are missing in the same row.
    j <- which(colSums(is.na(mat))>0L)
    if (any(j>31L) || (ncol(mat)>=31L && any(rowSums(is.na(mat[,1:31,drop=FALSE]))==31L)))
      stop("MLE: missing pattern exceeds norm integer range. Choose another method explicitly, e.g. missForest or svd.")
    if (nrow(mat)<=ncol(mat) || any(colSums(!is.na(mat))<2L) ||
        any(!is.finite(apply(mat,2,stats::sd,na.rm=TRUE)) | apply(mat,2,stats::sd,na.rm=TRUE)==0))
      stop("MLE requires more rows than columns and at least two distinct observations per column.")
    warning("MLE may vary across calls despite set.seed(). Save the imputed matrix.")
    mat <- withCallingHandlers(fun(mat,...),warning=function(w)
      stop("MLE stopped on engine warning: ",conditionMessage(w),call.=FALSE))
  } else if (method == "missForest") {
    forest <- .impute_forest(original, ...)
    mat <- forest$values
  } else {
    mat <- fun(mat, ...)
  }
  if (method == "QRILC") {
    mat <- mat[[1]]
  }
  if (!identical(dim(mat),dim(original)) || any(!is.finite(mat)) ||
      !isTRUE(all.equal(mat[!is.na(original)],original[!is.na(original)])))
    stop("Imputation failed or altered observed values")
  for (axis in 1:2) {
    labels <- dimnames(mat)[[axis]]
    if (!is.null(labels) && !identical(labels,dimnames(original)[[axis]]))
      stop("Imputation changed identifiers or order")
  }
  dimnames(mat) <- dimnames(original)
  mat[!is.na(original)] <- original[!is.na(original)]
  message("Imputed ",sum(is.na(original))," values in ",measure," using ",method)
  assay(data, measure) <- mat
  if (method == "missForest") {
    return(.record(data, "impute", measure, method=method,
      missing=which(is.na(original),arr.ind=TRUE), imputed=mat[is.na(original)],
      features=rownames(original), parameters=forest$parameters,
      OOBerror=forest$error, engine_versions=forest$versions))
  }
  .record(data, "impute", measure, method=method, missing=which(is.na(original),arr.ind=TRUE),
          parameters=list(...), imputed=mat[is.na(original)])
}

.impute_forest <- function(mat, ...) {
  if (!requireNamespace("missForest", quietly=TRUE) ||
      utils::packageVersion("missForest") < "1.6.1")
    stop("Install missForest >= 1.6.1 to use method='missForest'.")
  if (nrow(mat)<2L || any(rowSums(!is.na(mat))<2L))
    stop("missForest needs at least two features and two observed samples per feature.")
  .ids(rownames(mat),"feature")
  .ids(colnames(mat),"sample")
  config <- list(ntree=100L, maxiter=10L, mtry=floor(sqrt(nrow(mat))),
                 backend="ranger", variablewise=FALSE, verbose=FALSE,
                 decreasing=FALSE, replace=TRUE, seed=NULL)
  args <- list(...)
  if (length(args)) {
    .ids(names(args),"missForest argument")
    if (!all(names(args) %in% names(config)))
      stop("Unsupported missForest arguments: ",paste(setdiff(names(args),names(config)),collapse=", "))
    config[names(args)] <- args
  }
  scalar <- function(x,lower=1)
    is.numeric(x) && length(x)==1L && is.finite(x) && x>=lower &&
      x<=.Machine$integer.max && x==floor(x)
  for (k in c("ntree","maxiter","mtry"))
    if (!scalar(config[[k]])) stop("Expected a positive integer for ",k)
  if (config$mtry >= nrow(mat)) stop("mtry must be smaller than feature count.")
  if (!is.null(config$seed) && !scalar(config$seed,0)) stop("Invalid seed")
  if (!is.character(config$backend) || length(config$backend)!=1L ||
      !config$backend %in% c("ranger","randomForest")) stop("Invalid missForest backend")
  for (k in c("variablewise","verbose","decreasing","replace")) .flag(config[[k]])
  config$parallelize <- "no"
  if (config$backend=="ranger") config$num.threads <- 1L
  x <- t(as.matrix(mat))
  run <- function() do.call(missForest::missForest,
                             c(list(xmis=x),config[names(config)!="seed"]))
  if (!is.null(config$seed)) {
    if (!requireNamespace("withr",quietly=TRUE)) stop("Install withr to use a local seed")
    fit <- withr::with_seed(config$seed,run())
  } else fit <- run()
  result <- t(as.matrix(fit$ximp))
  if (!identical(dimnames(result),dimnames(mat)))
    stop("missForest changed feature or sample identifiers")
  err <- fit$OOBerror
  if (config$variablewise) {
    names(err) <- rownames(mat)
    err[rowSums(is.na(mat))==0L] <- NA_real_
  }
  if (any(!is.finite(err[if (config$variablewise) rowSums(is.na(mat))>0 else TRUE])))
    warning("OOB error unavailable for some predictions. Check data and forest size.")
  versions <- vapply(c("missForest",config$backend),
                     function(p) as.character(utils::packageVersion(p)),character(1))
  list(values=result,parameters=config,error=err,versions=versions)
}
