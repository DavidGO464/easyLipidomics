#' Perform Probabilistic Quotient Normalization for intensities.
#'
#' Perform Probabilistic Quotient Normalization (PQN) for sample intensities.
#' The PQN method determines a dilution factor for each sample by comparing
#' the distribution of quotients between samples and a reference spectrum,
#' followed by sample normalization using this dilution factor.
#' The default is the arithmetic mean of retained samples.
#' @param exclude_istd Exclude flagged internal standards when estimating dilution factors. All rows are scaled. Use FALSE to include standards as in 1.9.1.
#' @param reference Mean, median, or median of retained QC samples.
#' @param qc For reference = "qc", sample IDs or a complete logical mask
#'   in original sample order. Selecting a reference does not remove samples.
#'
#' Input must be linear. NA is retained, NaN, infinity and negative
#' intensities are rejected. Logging requires positive values and uses
#' log2 without flooring. See metadata(data)$processing for factors.
#' @param data LipidomicsExperiment object.
#' @param measure Which measure to use as intensity, usually Area,
#'   Area Normalized or Height. Default is `Area`.
#' @param exclude Default "blank" excludes only samples labelled blank (case insensitive).
#'   Use the first nonempty value per sample in sample_type, type, then group
#'   in colData. Low total signal alone triggers a warning. Use NULL to keep
#'   all samples, or supply sample IDs or a complete logical mask in sample order.
#'   Use a mask to target a sample named blank.
#'
#' @param log Whether the normalized values should be log2 transformed. Default
#'   is `TRUE`.
#'
#' @return A LipidomicsExperiment object with normalized values
#' @importFrom rlang sym UQ
#' @export
#' @references Dieterle, F., Ross, A., Schlotterbeck, G., & Senn, H. (2006).
#' Probabilistic quotient normalization as robust method to account for dilution
#' of complex biological mixtures. Application in 1H NMR metabonomics.
#' Analytical chemistry, 78(13), 4281-4290.
#'
#' @examples
#' datadir <- system.file("extdata", package = "easyLipidomics")
#' filelist <- list.files(datadir, "data.csv", full.names = TRUE)
#' d <- read_skyline(filelist)
#' clinical_file <- system.file("extdata", "clin.csv",
#'     package = "easyLipidomics")
#' d <- add_sample_annotation(d, clinical_file)
#' d_summarized <- summarize_transitions(d, method = "average")
#'
#' # Normalize data that have been summarized (single value per molecule).
#' data_normalized <- normalize_pqn(
#'   d_summarized,
#'   measure = "Area", exclude = "blank", log = TRUE
#' )
normalize_pqn <- function(data, measure = "Area",
                          exclude = "blank", log = TRUE,
                          reference=c("mean","median","qc"), qc=NULL, exclude_istd=TRUE) {
  .flag(exclude_istd)
  reference <- match.arg(reference)
  if (!is.null(qc) && reference!="qc") stop("Specify reference='qc' when supplying qc")
  ids <- if(reference=="qc") .qc_ids(data,qc)
  data <- .prenormalize_check(data, measure, exclude)
  m <- assay(data, measure)
  ids <- if(reference=="qc") intersect(colnames(data),ids) else colnames(data)
  if (!length(ids)) stop("No QC reference samples remain after exclusion")
  pool <- m[,ids,drop=FALSE]
  ref <- if(reference=="mean") rowMeans(pool,na.rm=TRUE) else
    apply(pool,1,stats::median,na.rm=TRUE)
  ok <- is.finite(ref) & ref > 0
  if (exclude_istd) {
    standards <- rowData(data)$istd
    if (!is.logical(standards) || length(standards) != nrow(m) || anyNA(standards))
      stop("Invalid internal standard flags")
    ok <- ok & !standards
  }
  if (!any(ok)) stop("No positive PQN reference among eligible features")
  factors <- apply(m[ok,,drop=FALSE] / ref[ok], 2, median, na.rm=TRUE)
  if (any(!is.finite(factors) | factors<=0)) stop("Invalid PQN dilution factor")
  assay(data,measure) <- sweep(m, 2, factors, "/")
  .finish_norm(.record(data,"PQN",measure, log2_transform=log, factors=factors, reference=ref,
    exclude_istd=exclude_istd, reference_method=reference,reference_samples=ids,unused_reference=rownames(m)[!ok]), measure, log)
}

#' Normalize each class by its corresponding internal standard(s).
#'
#' Normalize each class by its corresponding internal standard(s).
#' Lipid classes are normalized using corresponding internal standard(s)
#' of the same lipid class. If no corresponding internal standard is found
#' the average of all relative standard profiles is used instead.
#' Matching uses both filename and class. Each standard is first divided by its mean.
#' Processing history includes relative profiles, per-feature coverage and
#' identifiers of uncertain annotations. Check reference stability in QC samples.
#'
#' Input must be linear. NA is retained, NaN, infinity and negative
#' intensities are rejected. Logging requires positive values and uses
#' log2 without flooring. See metadata(data)$processing for factors.
#' @param data LipidomicsExperiment object.
#' @param measure Which measure to use as intensity, usually Area,
#'   Area Normalized or Height. Default is `Area`.
#' @param exclude Default "blank" excludes only samples labelled blank (case insensitive).
#'   Use the first nonempty value per sample in sample_type, type, then group
#'   in colData. Low total signal alone triggers a warning. Use NULL to keep
#'   all samples, or supply sample IDs or a complete logical mask in sample order.
#'   Use a mask to target a sample named blank.
#' @param log whether the normalized values should be log2 transformed. Default
#'   is `TRUE`.
#'
#' @return A LipidomicsExperiment object with normalized values. Each molecule
#'     is normalized against the internal standard from the same class.
#'
#' @importFrom rlang sym UQ
#' @export
#'
#' @examples
#' # A measured standard and two analytes, including one unmatched class.
#' m <- rbind(c(10,20,30),c(20,40,60),c(30,60,90))
#' dimnames(m) <- list(c("PC 31:1","PC 34:1","PE 36:2"),c("A","B","C"))
#' d <- as_lipidomics_experiment(m)
#' rowData(d)$istd <- c(TRUE,FALSE,FALSE)
#' normalized <- normalize_istd(d, log=FALSE)
#' assay(normalized)
normalize_istd <- function(data, measure = "Area",
                           exclude = "blank", log = TRUE) {
  data <- .prenormalize_check(data, measure, exclude)
  istd <- rowData(data)$istd
  if (!is.logical(istd) || anyNA(istd)) stop("Invalid internal standard flags")
  if (sum(istd) == 0) {
    stop("No internal standards found in your lipid list.")
  }
  m <- assay(data, measure)
  if (anyNA(m[istd,]) || any(m[istd,] <= 0))
    stop("Internal standards must be finite and strictly positive")
  rd <- rowData(data)
  pending <- if ("status" %in% names(rd)) which(rd$status %in% c("partial","review")) else integer()
  if (length(pending))
    warning("Verify class assignments for ",length(pending),
            " partial or unresolved annotations. See processing history.")
  standards <- which(istd)
  profiles <- m[standards,,drop=FALSE]
  profiles <- profiles / rowMeans(profiles)
  coverage <- integer(nrow(m))
  fallback <- logical(nrow(m))
  factors <- m
  for (i in seq_len(nrow(m))) {
    idx <- which(rd$filename[standards]==rd$filename[i] &
                 rd$Class[standards]==rd$Class[i])
    coverage[i] <- length(idx)
    if (!length(idx)) {
      fallback[i] <- TRUE
      idx <- seq_along(standards)
    }
    factors[i,] <- colMeans(profiles[idx,,drop=FALSE])
  }
  if (any(fallback)) warning("Using mean of all relative standard profiles for ",
                              sum(fallback), " rows without a file/class match")
  assay(data,measure) <- m / factors
  .finish_norm(.record(data,"ISTD",measure, log2_transform=log, standards=rownames(m)[standards],
    coverage=setNames(coverage,rownames(m)), profiles=profiles,
    pending=rownames(m)[pending],
    fallback=rownames(m)[fallback], factors=factors), measure, log)
}

.prenormalize_check <- function(data, measure, exclude) {
  .ready(data,measure)
  if (is_normalized(data,measure)) stop(measure," is already normalized.")
  if (is_logged(data,measure)) stop("Normalization requires linear intensities")
  exclude <- .sample_exclusions(data,measure,exclude)
  if(any(exclude)) {
    .report_samples(colnames(data)[exclude])
    data <- .record(data,"exclude",measure,excluded=colnames(data)[exclude])
    data <- data[,!exclude]
  }
  .check_signal(assay(data,measure))
  if (any(colSums(assay(data,measure), na.rm=TRUE) == 0))
    stop("No positive signal in a retained sample. Review zero or missing intensities.")
  if (anyNA(assay(data,measure))) warning("NA retained. No implicit imputation.")
  data
}

.finish_norm <- function(data, measure, log) {
  .flag(log)
  m <- assay(data,measure)
  if (any(is.infinite(m) | is.nan(m))) stop("Non-finite normalization result")
  if (log) {
    if (any(m<=0, na.rm=TRUE)) stop("Log2 requires positive intensities. Resolve zeros or use log=FALSE.")
    assay(data,measure) <- log2(m)
    data <- set_logged(data,measure,TRUE)
  }
  set_normalized(data,measure,TRUE)
}

.report_samples <- function(ids) {
  if(length(ids)) message("Excluded samples (",length(ids),"): ",paste(ids,collapse=", "))
}
.sample_exclusions <- function(data,measure,exclude) {
  .ids(colnames(data),"sample")
  if (identical(exclude,"blank")) {
    # Prefer an explicit sample role over the experimental group.
    cd <- colData(data)
    role <- rep("", ncol(data))
    for (field in intersect(c("sample_type", "type", "group"), names(cd))) {
      value <- trimws(tolower(as.character(cd[[field]])))
      use <- !nzchar(role) & !is.na(value)
      role[use] <- value[use]
    }
    exclude <- role == "blank"
    if (any(!exclude)) {
      retained <- data[, !exclude]
      low <- .is_blank(retained, measure)
      if (any(low))
        warning("Low total signal in retained samples: ",
                paste(colnames(retained)[low], collapse=", "),
                ". Review sample roles or supply an explicit exclusion mask.")
    }
  } else if (is.character(exclude)) {
    .ids(exclude,"excluded sample")
    if (!all(exclude %in% colnames(data))) stop("Unknown excluded sample")
    exclude <- colnames(data) %in% exclude
  }
  if (!is.null(exclude)) {
    if (!is.logical(exclude) || length(exclude)!=ncol(data) || anyNA(exclude))
      stop("Use a complete logical sample mask or NULL")
    if (!is.null(names(exclude)) && !identical(names(exclude),colnames(data)))
      stop("Sample mask order mismatch")
    if (all(exclude)) stop("You cannot exclude all samples.")
  } else exclude <- rep(FALSE,ncol(data))
  exclude
}

.qc_ids <- function(data,qc) {
  ids <- colnames(data)
  .ids(ids,"sample")
  if (is.logical(qc) && is.null(dim(qc))) {
    if (length(qc)!=length(ids) || anyNA(qc) ||
        (!is.null(names(qc)) && !identical(names(qc),ids)))
      stop("Supply a complete QC mask in sample order")
    qc <- ids[qc]
  }
  if (!is.character(qc) || !length(qc) || anyNA(qc) || anyDuplicated(qc) ||
      !all(qc %in% ids)) stop("Specify QC samples by valid unique IDs or a logical mask")
  ids[ids %in% qc]
}
