# Preserve JSON keys until uniqueness is verified. Never choose one duplicate.
.mw_json <- function(txt, combine, expected = NULL) {
  root <- jsonlite::parse_json(paste(txt, collapse="\n"), simplifyVector=FALSE)
  if ("METABOLOMICS WORKBENCH" %in% names(root)) root <- list(root)
  if (!length(root)) stop("Empty Workbench JSON")
  check <- function(x) {
    if (is.list(x)) {
      if (anyDuplicated(names(x))) stop("Duplicate JSON key: ",names(x)[anyDuplicated(names(x))])
      for (v in x) check(v)
    }
  }
  check(root)
  field <- function(x) {
    if (is.null(x)) return("")
    if (!is.atomic(x) || length(x)!=1 || grepl("[\r\n\t]",x))
      stop("Invalid JSON field")
    as.character(x)
  }
  pairs <- function(x,sep,join) {
    if (!length(x)) return("-")
    .ids(names(x),"JSON metadata")
    values <- vapply(x,field,"")
    if (any(grepl(join,values,fixed=TRUE)) || any(grepl(sep,names(x),fixed=TRUE)) ||
        any(grepl(join,names(x),fixed=TRUE))) stop("Ambiguous metadata delimiters")
    paste(names(x),values,sep=sep,collapse=join)
  }
  lines <- lapply(root,function(a) {
    h <- a[["METABOLOMICS WORKBENCH"]]
    ms <- a[["MS_METABOLITE_DATA"]]
    if (!length(ms$Data)) stop("Missing JSON MS table")
    ids <- setdiff(names(ms$Data[[1]]),"Metabolite")
    .ids(ids,"JSON sample")
    samples <- a[["SUBJECT_SAMPLE_FACTORS"]]
    keys <- vapply(samples,function(x) field(x[["Sample ID"]]),"")
    .ids(keys,"JSON annotation sample")
    if (!all(ids %in% keys)) stop("Missing JSON sample metadata")
    fac <- vapply(samples,function(x) pairs(x$Factors,":","|"),"")
    rows <- vapply(ms$Data,function(x) {
      if (!setequal(names(x),c("Metabolite",ids))) stop("Inconsistent JSON data keys")
      paste(vapply(x[c("Metabolite",ids)],field,""),collapse="\t")
    },"")
    annotations <- vapply(seq_along(keys),function(i) {
      x <- samples[[i]]
      paste("SUBJECT_SAMPLE_FACTORS",field(x[["Subject ID"]]),keys[i],fac[i],
            pairs(x[["Additional sample data"]],"=","; "),sep="\t")
    },"")
    c(paste0("#METABOLOMICS WORKBENCH STUDY_ID:",field(h$STUDY_ID),
             " ANALYSIS_ID:",field(h$ANALYSIS_ID)),annotations,
      paste0("MS_METABOLITE_DATA:UNITS\t",field(ms$Units)),
      "MS_METABOLITE_DATA_START",paste(c("Samples",ids),collapse="\t"),
      paste(c("Factors",fac[match(ids,keys)]),collapse="\t"),rows,"MS_METABOLITE_DATA_END")
  })
  .mw_import(unlist(lines,use.names=FALSE),combine,expected)
}
