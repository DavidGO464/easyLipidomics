.flag <- function(x) {
  if (!is.logical(x) || length(x)!=1L || is.na(x)) stop("Expected one TRUE or FALSE")
}
.measure <- function(data, measure) {
  if (length(measure)!=1L || !measure %in% assayNames(data)) stop("Unknown measure: ", measure, " is not in the dataset.")
}
.ids <- function(x, what) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x))
    stop("Missing or duplicate ", what, " identifiers")
}
.numeric_signal <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  out <- suppressWarnings(as.numeric(x))
  if (any(is.na(out) & !is.na(x) & !x %in% c("", "NA", "#N/A")))
    stop("Dataset is not numeric. Non-numeric intensity. Check identifier columns and missing-value codes.")
  out
}
.record <- function(data, operation, measure, ...) {
  log <- metadata(data)$processing
  log[[length(log)+1L]] <- list(operation=operation, measure=measure,
    samples=colnames(data), feature_count=nrow(data), version=as.character(utils::packageVersion("easyLipidomics")), ...)
  metadata(data)$processing <- log
  data
}
.ready <- function(data,measure) {
  .measure(data,measure)
  if (length(metadata(data)$unverified))
    stop("Verify Workbench scale and call set_logged and set_normalized first")
}
.contrast_text <- function(call) {
  check <- function(x) {
    if (is.symbol(x) || (is.numeric(x) && length(x)==1 && is.finite(x))) return(TRUE)
    if (!is.call(x) || !is.symbol(x[[1]]) ||
        !as.character(x[[1]]) %in% c("+","-","*","/","("))
      stop("Only arithmetic contrasts are allowed")
    invisible(lapply(as.list(x)[-1],check))
  }
  vapply(as.list(call)[-1],function(x){
    if (is.character(x)) x <- rlang::parse_expr(x)
    check(x)
    deparse1(x)
  },"",USE.NAMES=FALSE)
}
utils::globalVariables(c(".total",".linear"))

.valid_size <- function(n) {
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) || n<1 || n!=floor(n))
    stop("Set size must be a positive integer")
}

.check_signal <- function(m) {
  if (any(is.infinite(m) | is.nan(m)) || any(m<0, na.rm=TRUE))
    stop("Negative or non-finite intensity. Resolve before normalization or QC.")
}
.linear_signal <- function(data,measure,m) {
  if (is_logged(data,measure)) {
    if (any(is.infinite(m))) stop("Infinite log intensity")
    m <- 2^m
  }
  .check_signal(m)
  m
}
