#' Import public Metabolomics Workbench MS studies
#'
#' @param keyword Title query.
#' @param study_id ST or AN identifier.
#' @param mwTab Text or JSON mwTab path, URL or connection.
#' @param file Text matrix with Samples and Factors headers.
#' @param format Workbench response format. JSON is validated independently.
#' @param combine If FALSE return a named list, one experiment per analysis.
#' @return A summary data frame, or a LipidomicsExperiment (list if requested).
#'   Workbench scale is unverified. Inspect units and confirm transformation
#'   and normalization via set_logged and set_normalized before analysis.
#' @examples
#' # Read a local Workbench matrix with no network connection.
#' path <- tempfile(fileext = ".txt")
#' writeLines(c("Samples\tA\tB", "Factors\tGroup:X\tGroup:Y",
#'              "PC 34:1\t1\t2", "PE 36:2\t3\t4"), path)
#' x <- read_mw_datamatrix(path)
#' unlink(path)
#' assay(x, "Area")
#' @export
list_mw_studies <- function(keyword="lipid") {
  .mw_summary(.mw_lines(paste0(.mw_url,"study_title/",
    utils::URLencode(keyword,reserved=TRUE),"/summary/txt")))
}
.mw_url <- "https://www.metabolomicsworkbench.org/rest/study/"
.mw_lines <- function(path) {
  tryCatch(readLines(path,warn=FALSE,encoding="UTF-8"),
    error=function(e) stop("Workbench retrieval/read failed: ",conditionMessage(e)))
}
.mw_summary <- function(txt) {
  cols <- c("study_id","study_title","study_type","author","institute",
            "department","submit_date","subject_species","study_summary")
  if (!length(txt)) return(as.data.frame(matrix(character(),0,length(cols),
    dimnames=list(NULL,cols))))
  start <- startsWith(txt,"study_id\t")
  if (!any(start)) stop("Unrecognized Workbench summary schema")
  bind_rows(lapply(split(txt,cumsum(start))[as.character(seq_len(sum(start)))],function(block){
    vals <- setNames(sub("^[^\t]*\t","",block),sub("\t.*","",block))
    for (k in c(analysis_type="study_type",submission_date="submit_date",species="subject_species")) {
      source <- switch(k,study_type="analysis_type",submit_date="submission_date",
                       subject_species="species")
      if (!k %in% names(vals)) vals[k] <- vals[source]
    }
    if (!"author" %in% names(vals)) {
      a <- vals[intersect(c("first_name","last_name"),names(vals))]
      if (length(a)) vals["author"] <- paste(a,collapse=" ")
    }
    as.list(setNames(vals[cols],cols))
  }))
}

#' @rdname list_mw_studies
#' @export
fetch_mw_study <- function(study_id, combine=TRUE, format=c("txt","json")) {
  format <- match.arg(format)
  id <- toupper(trimws(study_id))
  if (length(id)!=1 || !grepl("^(ST|AN)[0-9]{6,}$",id)) stop("Expected ST or AN followed by digits")
  field <- if (startsWith(id,"ST")) "study_id/" else "analysis_id/"
  txt <- .mw_lines(paste0(.mw_url,field,id,"/mwtab/",format))
  if (format=="json") return(.mw_json(txt, combine, expected = id))
  .mw_import(txt, combine, expected = id)
}

#' @rdname list_mw_studies
#' @export
read_mwTab <- function(mwTab,combine=TRUE) .mw_import(.mw_lines(mwTab),combine)

.mw_import <- function(txt,combine,expected=NULL) {
  .flag(combine)
  first <- trimws(txt[nzchar(trimws(txt))])[1]
  if (!is.na(first) && substr(first,1,1) %in% c("{","[")) return(.mw_json(txt,combine,expected))
  start <- startsWith(txt,"#METABOLOMICS WORKBENCH")
  if (!any(start)) stop("No mwTab header. Check ID, empty response, HTML or JSON.")
  if (!is.null(expected)) {
    field <- if (startsWith(expected, "ST")) "STUDY_ID:" else "ANALYSIS_ID:"
    pattern <- paste0("(^|[[:space:]])", field, expected, "([[:space:]]|$)")
    if (!all(grepl(pattern, txt[start])))
      stop("Workbench identifier mismatch for ", expected)
  }
  blocks <- split(txt,cumsum(start))
  blocks[["0"]] <- NULL
  ids <- vapply(blocks,function(b) sub(".*ANALYSIS_ID:(AN[0-9]+).*","\\1",b[1]),"")
  .ids(ids,"analysis")
  if (!all(grepl("^AN[0-9]+$",ids))) stop("Invalid analysis header")
  parts <- setNames(lapply(seq_along(ids),function(i)
    tryCatch(.mw_block(blocks[[i]],ids[i]),error=function(e)
      stop(ids[i],": ",conditionMessage(e),call.=FALSE))),ids)
  if (!combine) return(parts)
  ref <- parts[[1]]
  if (length(parts)==1) return(ref)
  for (i in seq_along(parts)) {
    u <- parts[[i]]
    if (!setequal(colnames(u),colnames(ref))) stop("Different samples. Use combine=FALSE")
    u <- u[,colnames(ref)]
    if (!identical(as.data.frame(colData(u)),as.data.frame(colData(ref))) ||
        !identical(metadata(u)$units,metadata(ref)$units))
      stop("Different sample annotations or units. Use combine=FALSE")
    parts[[i]] <- u
  }
  z <- do.call(rbind,unname(parts))
  rowData(z)$standard_duplicate <- .name_duplicates(rowData(z)$standardized_name)
  metadata(z) <- metadata(ref)
  metadata(z)$analyses <- lapply(parts,metadata)
  .ids(rownames(z),"combined feature")
  z
}

.fields <- function(x) strsplit(paste0(x,"\t."),"\t",fixed=TRUE)[[1]] |> utils::head(-1)
.pairs <- function(x,sep="|",key=":") {
  if (is.na(x) || trimws(x) %in% c("","-")) return(character())
  items <- trimws(strsplit(x,sep,fixed=TRUE)[[1]])
  i <- regexpr(key,items,fixed=TRUE)
  if (any(i<2)) stop("Malformed metadata field: ",items[which(i<2)[1]])
  keys <- trimws(substr(items,1,i-1))
  keys[keys=="Sample"] <- "SampleType"
  if (anyDuplicated(keys)) stop("Duplicate metadata key: ",keys[anyDuplicated(keys)])
  setNames(trimws(substring(items,i+1)),keys)
}
.sample_frame <- function(rows,ids) {
  keys <- unique(unlist(lapply(rows,names)))
  df <- data.frame(row.names=ids)
  for (k in keys) df[[k]] <- vapply(rows,function(x) unname(x[k]),"")
  DataFrame(df,check.names=FALSE)
}
.mw_block <- function(b,id) {
  start <- grep("^MS_METABOLITE_DATA_START",b)
  end <- grep("^MS_METABOLITE_DATA_END",b)
  if (length(start)!=1 || length(end)!=1 || end<=start+3)
    stop("Expected one complete MS table. Check modality (e.g. NMR).")
  z <- .mw_matrix(b[(start+1):(end-1)])
  records <- lapply(grep("^SUBJECT_SAMPLE_FACTORS",b,value=TRUE),.fields)
  if (!length(records) || any(!lengths(records) %in% 4:5)) stop("Invalid sample metadata layout")
  keys <- vapply(records,function(r) r[3],"")
  .ids(keys,"metadata sample")
  idx <- match(colnames(z),keys)
  if (anyNA(idx)) stop("Missing sample metadata")
  rows <- lapply(idx,function(i){
    a <- records[[i]]
    x <- c(.pairs(a[4]),.pairs(a[5],"; ","="))
    if (a[2]!="-" && nzchar(a[2])) x <- c(x,SubjectID=a[2])
    if (anyDuplicated(names(x))) stop("Overlapping metadata keys")
    x
  })
  cd <- .sample_frame(rows,colnames(z))
  for (k in names(colData(z))) {
    if (!identical(cd[[k]],colData(z)[[k]])) stop("Discordant factor: ",k)
  }
  colData(z) <- cd
  rowData(z)$filename <- unname(id)
  rownames(z) <- paste(id,rownames(z),sep="::")
  metadata(z)$units <- trimws(sub("^[^\t]*\t","",grep("^MS_METABOLITE_DATA:UNITS",b,value=TRUE)))
  metadata(z)$unmeasured <- setdiff(keys,colnames(z))
  metadata(z)$header <- b[1]
  z
}

#' @rdname list_mw_studies
#' @export
read_mw_datamatrix <- function(file) .mw_matrix(.mw_lines(file))

.mw_matrix <- function(txt) {
  if (length(txt)<3 || !startsWith(txt[1],"Samples\t") || !startsWith(txt[2],"Factors\t"))
    stop("Samples and Factors rows required")
  samples <- .fields(txt[1])[-1]
  .ids(samples,"matrix sample")
  factors <- .fields(txt[2])[-1]
  if (length(factors)==length(samples)+1 && utils::tail(factors,1)=="") {
    warning("Discarded one surplus empty trailing Factors field")
    factors <- factors[seq_along(samples)]
  }
  if (length(factors)!=length(samples)) stop("Factors width mismatch")
  cd <- .sample_frame(lapply(factors,.pairs),samples)
  rows <- lapply(txt[-(1:2)],.fields)
  if (any(lengths(rows)!=length(samples)+1)) stop("Intensity row width mismatch")
  mat <- do.call(rbind,rows)
  original <- mat[,1]
  mol <- sub(" \\[.*$","",original)
  mol <- gsub("\\(([0-9]+[ZE]\\.*)+\\)","",mol)
  mol <- sub("^(\\w+)-","\\1",mol)
  mol <- sub("\\d+:\\d+ \\(","(",mol)
  df <- as.data.frame(mat,stringsAsFactors=FALSE)
  names(df) <- c("Molecule",samples)
  df[[1]] <- mol
  z <- as_lipidomics_experiment(df)
  rowData(z)$original_name <- original
  sb <- startsWith(original,"SB N-(")
  if(any(sb)) {
    rd <- rowData(z)
    rd$proposed_name[sb] <- .cer_proposals(original[sb])
    rd$name_rule[sb & is.na(rd$proposed_name)] <- "check_input"
    rowData(z) <- rd
  }
  rownames(z) <- make.unique(original)
  colData(z) <- cd
  # Published MS rows are features. Adducts sharing a cleaned name are not transitions.
  metadata(z)$summarized <- TRUE
  metadata(z)$dimnames[1] <- "MoleculeId"
  metadata(z)$unverified <- c("logged","normalized")
  z
}
