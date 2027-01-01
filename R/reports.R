#' Inspect lipid identities and processing
#' @param data LipidomicsExperiment. lipid_report also accepts character names.
#' @param engine Annotation engine for lipid_report. See [annotate_lipids()].
#' @param status Filter on name status, pending (review and unrecognized),
#' duplicates (repeated standardized names) or overlap (possible structural overlap).
#' @param measure Assay to check.
#' @param group_col Optional categorical sample column.
#' @param detailed Return complete recorded operations instead of a summary.
#' @return lipid_report returns one row per matching feature, including repeats.
#' check_lipid_data returns a list of counts, checks, sample and feature tables
#' and group sizes. A pass is limited to the specific check.
#' processing_history lists recorded operations only. It cannot infer edits or
#' subsetting outside the recorded package functions.
#' @examples
#' data(data_normalized)
#' lipid_report(data_normalized,"pending")
#' check_lipid_data(data_normalized,group_col="group")$summary
#' processing_history(data_normalized)
#' @export
lipid_report <- function(data,status=c("all","standard","standardized","review",
                                       "unrecognized","duplicates","overlap","pending","requires_review"),
                                       engine=c("native","rgoslin","consensus")) {
  status <- match.arg(status)
  a <- annotate_lipids(data,no_match="ignore",detailed=TRUE,engine=match.arg(engine))
  keep <- switch(status,all=rep(TRUE,nrow(a)),duplicates=a$standard_duplicate,
    overlap=a$possible_overlap,requires_review=a$requires_review,pending=a$name_status %in% c("review","unrecognized"),
    a$name_status==status)
  fields <- c("input_row","feature_id","original_name","standardized_name","name_status",
    "proposed_name","reason","name_rule","standard_duplicate","possible_overlap",
    "Class","Category","Main_class","Subclass","total_carbons","total_double_bonds",
    "istd","class_conflict","status","Molecule","Category_code","Main_class_code","Subclass_code",
    .composition_fields,"comparison","native_class","native_c","native_db",grep("^goslin_",names(a),value=TRUE))
  as.data.frame(a[keep,intersect(fields,names(a)),drop=FALSE])
}

#' @rdname lipid_report
#' @export
check_lipid_data <- function(data,measure="Area",group_col=NULL) {
  if(!inherits(data,"LipidomicsExperiment")) stop("Expected LipidomicsExperiment")
  validObject(data)
  .measure(data,measure)
  m <- assay(data,measure)
  if(!is.numeric(m)||!nrow(m)||!ncol(m)) stop("Expected nonempty numeric assay")
  a <- lipid_report(data)
  logged <- is_logged(data,measure)
  invalid <- is.infinite(m)|is.nan(m)
  missing <- is.na(m)&!is.nan(m)
  zero <- is.finite(m)&m==0
  negative <- is.finite(m)&m<0
  empty <- !is.finite(m)
  samples <- data.frame(sample=if(is.null(colnames(m))) rep(NA_character_,ncol(m)) else colnames(m),missing=colSums(missing),invalid=colSums(invalid),
    zeros=colSums(zero),negative=colSums(negative),empty=colSums(!empty)==0,row.names=NULL)
  a$missing <- rowSums(missing)
  a$invalid <- rowSums(invalid)
  a$zeros <- rowSums(zero)
  a$empty <- rowSums(!empty)==0
  a$constant <- apply(m,1,function(x)length(unique(x[is.finite(x)]))==1L)
  groups <- data.frame()
  if(!is.null(group_col)) {
    if(!is.character(group_col)||length(group_col)!=1||!group_col %in% names(colData(data)))
      stop("Unknown group column")
    g <- trimws(as.character(data[[group_col]]))
    g[g==""] <- NA_character_
    samples$group <- g
    groups <- as.data.frame(table(group=g),stringsAsFactors=FALSE)
  }
  bad <- function(x) is.null(x)||anyNA(x)||any(!nzchar(trimws(x)))||anyDuplicated(x)>0
  checks <- c(sample_ids=!bad(colnames(data)),feature_ids=!bad(rownames(data)),
    metadata_order=identical(colnames(data),rownames(colData(data))),
    scale_verified=!length(metadata(data)$unverified),
    finite_except_NA=!any(invalid),no_missing=!any(missing),
    no_empty_samples=!any(samples$empty),no_empty_features=!any(a$empty),
    variable_features=!any(a$constant),valid_standards=is.logical(a$istd)&&!anyNA(a$istd),
    annotations=all(a$name_status %in% c("standard","standardized"))&&!any(a$class_conflict),
    unique_names=!any(a$standard_duplicate),no_possible_overlap=!any(a$possible_overlap),
    summarized=is_summarized(data))
  if(!logged) checks <- c(checks,nonnegative=!any(negative),positive_for_log=!any(zero|negative|invalid))
  if(!is.null(group_col)) checks <- c(checks,complete_groups=!anyNA(g),
    replicated_groups=nrow(groups)>=2 && all(groups$Freq>=2))
  list(summary=data.frame(measure=measure,features=nrow(m),samples=ncol(m),
    logged=logged,normalized=is_normalized(data,measure),missing=sum(missing),
    missing_percent=100*mean(missing),invalid=sum(invalid),zeros=sum(zero),
    standards=sum(a$istd,na.rm=TRUE),pending=sum(a$name_status %in% c("review","unrecognized")),
    duplicate_rows=sum(a$standard_duplicate)),
    checks=data.frame(check=names(checks),pass=unname(checks)),groups=groups,
    samples=samples,features=a)
}

#' @rdname lipid_report
#' @export
processing_history <- function(data,detailed=FALSE) {
  .flag(detailed)
  entries <- metadata(data)$processing
  if(is.null(entries)) entries <- list()
  if(detailed) return(entries)
  field <- function(k) vapply(entries,function(e)if(length(e[[k]]) && !all(is.na(e[[k]])))
    paste(e[[k]],collapse=",") else NA_character_,character(1))
  data.frame(step=seq_along(entries),operation=field("operation"),measure=field("measure"),
    method=field("method"),value=field("value"),samples=vapply(entries,function(e)length(e$samples),integer(1)),
    features=as.integer(field("feature_count")),version=field("version"))
}

#' Save a reproducible local analysis bundle
#' @param results Named list of experiments, result tables, graphics and other objects.
#' @param path Required path to a new directory. Existing files and directories are never overwritten.
#' @return Directory invisibly. The full list is serialized in results.rds.
#' Tables, annotations, sample metadata and recorded history are exported as CSV.
#' Static ggplot graphics are exported to PDF. Other objects including interactive
#' graphics are preserved in the RDS. Review identifiers before sharing.
#' @examples
#' path <- tempfile("lipid-results-")
#' export_results(list(features = data.frame(Molecule = "PC 34:1")), path)
#' list.files(path)
#' unlink(path, recursive = TRUE)
#' @export
export_results <- function(results, path) {
  if(!is.list(results)||is.data.frame(results)||!length(results)||
     is.null(names(results))||anyNA(names(results))||anyDuplicated(tolower(names(results)))||
     any(!grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",names(results))))
    stop("Use a named list with unique simple names")
  if(missing(path)) stop("Supply an explicit output directory in path")
  if(!is.character(path)||length(path)!=1||is.na(path)||!nzchar(path)||file.exists(path))
    stop("Choose a new output directory")
  if(!dir.create(path,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create output directory")
  saveRDS(results,file.path(path,"results.rds"))
  writeLines(utils::capture.output(utils::sessionInfo()),file.path(path,"session.txt"))
  for(n in names(results)) {
    d <- file.path(path,n)
    if(!dir.create(d)) stop("Cannot create result subdirectory")
    x <- results[[n]]
    csv <- function(a,k) {
      a <- as.data.frame(a)
      for(j in which(vapply(a,is.list,logical(1))))
        a[[j]] <- vapply(a[[j]],function(v)paste(v,collapse=" | "),character(1))
      utils::write.csv(a,file.path(d,paste0(k,".csv")),row.names=FALSE,fileEncoding="UTF-8")
    }
    if(inherits(x,"LipidomicsExperiment")) {
      csv(lipid_report(x),"annotations")
      csv(data.frame(sample_id=colnames(x),as.data.frame(colData(x)),check.names=TRUE),"samples")
      csv(processing_history(x),"history")
      for(i in seq_along(assayNames(x))) {
        csv(data.frame(feature_id=rownames(x),assay(x,i),check.names=FALSE),paste0("assay_",i))
      }
      csv(data.frame(index=seq_along(assayNames(x)),measure=assayNames(x)),"measures")
    } else if(inherits(x,"ggplot")) {
      ggplot2::ggsave(file.path(d,"plot.pdf"),x,width=11,height=7,device=grDevices::cairo_pdf)
    } else if(is.data.frame(x)||is.matrix(x)) {
      csv(x,"table")
      for(k in c("duplicate_report","ranked_data"))
        if(is.data.frame(attr(x,k))) csv(attr(x,k),k)
    } else if(is.list(x)) {
      if(is.list(x$settings) && length(x$settings))
        csv(data.frame(parameter=names(x$settings),value=vapply(x$settings,
          function(v)paste(v,collapse=" | "),character(1))),"settings")
      for(k in intersect(names(x),c("scores","loadings","predictions","metrics","summary",
          "checks","groups","samples","features")))
        if(is.data.frame(x[[k]]) || is.matrix(x[[k]]))
          csv(data.frame(row_id=rownames(x[[k]]),x[[k]],check.names=FALSE),k)
    }
  }
  files <- list.files(path,recursive=TRUE)
  utils::write.csv(data.frame(file=files,md5=unname(tools::md5sum(file.path(path,files)))),
    file.path(path,"manifest.csv"),row.names=FALSE)
  invisible(path)
}
