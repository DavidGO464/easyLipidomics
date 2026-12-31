# Keep the source spelling intact. Only remove a balanced outer class wrapper.
.standard_text <- function(raw) {
  x <- .dialect(sub("^(plasmenyl|plasmanyl)-(PC|PE)","\\1\\2",raw))
  x <- sub("^plasmenyl(PC|PE) *\\( *([0-9].*)\\)( *\\[M.*)?$","\\1 P-\\2\\3",x)
  x <- sub("^plasmanyl(PC|PE) *\\( *([0-9].*)\\)( *\\[M.*)?$","\\1 O-\\2\\3",x)
  x <- sub("^([A-Za-z][A-Za-z0-9]*) *\\( *(([OP]-|[dmtC])?[0-9].*)\\)( *\\[M.*)?$",
           "\\1 \\2\\4",x)
  x <- sub("^([A-Za-z0-9]+) ([dmt]) +([0-9])","\\1 \\2\\3",x)
  x <- sub("^(Cer|HexCer|GlucCer|LacCer) ([^/ _]+)([/_])C([0-9])","\\1 \\2\\3\\4",x)
  x
}

# Bounded vocabulary for the N-acyl group. Even a match requires approval.
.cer_proposals <- function(raw) {
  acyl <- c(hexadecanoyl="16:0",octadecanoyl="18:0",eicosanoyl="20:0",
            docosanoyl="22:0",tetracosanoyl="24:0",
            "9Z-octadecenoyl"="18:1(9Z)","15Z-tetracosenoyl"="24:1(15Z)")
  bases <- c("sphing-4-enine"="d18:1(4E)",sphinganine="d18:0")
  pat <- paste0("^SB N-\\(([^()]+)\\)-(sphing-4-enine|sphinganine) +\\(",
    "(d[0-9]+:[0-9]+(?:\\([0-9]+[EZ]\\))?)/",
    "([0-9]+:[0-9]+(?:\\([0-9]+[EZ]\\))?)\\)( *\\[M(?:[+-][A-Za-z0-9]+)+\\][0-9]*[+-])?$")
  out <- rep(NA_character_,length(raw))
  for(i in which(startsWith(raw,"SB N-("))) {
    v <- regmatches(raw[i],regexec(pat,raw[i],perl=TRUE))[[1]]
    if(!length(v) || !v[2] %in% names(acyl)) next
    valid <- function(x,ref) x %in% c(ref,sub("\\(.*$","",ref))
    if(valid(v[4],bases[[v[3]]]) && valid(v[5],acyl[[v[2]]]))
      out[i] <- paste0("Cer ",v[4],"/",v[5],v[6])
  }
  out
}

.name_fields <- c("original_name","standardized_name","name_status",
                  "proposed_name","name_rule","standard_duplicate")
.name_audit <- function(z,raw,canonical) {
  z$original_name <- z$Molecule
  z$proposed_name <- .cer_proposals(raw)
  accepted <- z$status=="parsed"
  known <- grepl("^SB N-|[0-9]+:[0-9]+",raw) &
    (grepl("^SB N-",raw) | sub("[ (].*$","",canonical) %in% names(.lm_map))
  z$name_status <- ifelse(accepted,ifelse(z$Molecule==canonical,"standard","standardized"),
                          ifelse(known | z$status=="partial","review","unrecognized"))
  z$standardized_name <- canonical
  z$standardized_name[!accepted] <- NA_character_
  z$name_rule <- unname(c(standard="unchanged",standardized="shorthand",
                          review="check_input",unrecognized="unknown")[z$name_status])
  z$name_rule[!is.na(z$proposed_name)] <- "ceramide_requires_approval"
  z$standard_duplicate <- .name_duplicates(z$standardized_name)
  z
}
.name_duplicates <- function(x) !is.na(x) & (duplicated(x) | duplicated(x,fromLast=TRUE))

#' Standardize lipid labels while retaining measured features
#'
#' @param x Character vector or LipidomicsExperiment. Use annotate_lipids
#'   with detailed=TRUE for a read-only preview including proposed_name.
#' @param approve Exact original labels of reviewed ceramide proposals to
#'   accept. No proposals are accepted by default. Repeated identical source
#'   labels are approved together. Conflicting compositions are never proposed.
#' @return An annotation table for a vector or an updated copy of the experiment.
#'   Original labels and row identifiers are retained. Molecule uses accepted
#'   standardized names. Review and unrecognized rows retain their input label.
#'   No intensities are changed and no rows are combined. The standard_duplicate
#'   flag indicates repeated accepted names, not proof of chemical identity.
#' @details Standard is the local shorthand grammar, not a structural validation.
#'   PC/PE ether aliases, TAG, DAG and outer parentheses are normalized.
#'   The original_name field preserves the source, including Workbench metadata.
#'   Approved ceramide names retain any explicit positions and adducts.
#' @examples
#' x <- c("plasmenylPC (16:0/14:0)",
#'     "SB N-(hexadecanoyl)-sphing-4-enine (d18:1/16:0)")
#' standardize_lipids(x)
#' standardize_lipids(x, approve=x[2])
#' @export
standardize_lipids <- function(x,approve=character()) {
  obj <- inherits(x,"LipidomicsExperiment")
  if(!obj && !is.character(x)) stop("Supply lipid names or a LipidomicsExperiment")
  a <- annotate_lipids(x,"ignore",TRUE)
  if(obj && any(a$class_conflict)) stop("Review recorded class conflicts before standardizing")
  if(!is.character(approve) || anyNA(approve) ||
     any(!approve %in% a$original_name[!is.na(a$proposed_name)]))
    stop("Approval requires an exact original name with a verified proposal")
  yes <- a$original_name %in% approve
  chosen <- a$standardized_name
  chosen[yes] <- a$proposed_name[yes]
  use <- !is.na(chosen)
  labels <- as.character(a$Molecule)
  labels[use] <- chosen[use]
  b <- annotate_lipids(labels,"ignore",TRUE)
  if(any(b$status[use]!="parsed")) stop("Standardized name failed composition checks")
  ordinary <- use & !yes
  for(k in c("Class","total_cl","total_cs"))
    if(!identical(as.character(a[[k]][ordinary]),as.character(b[[k]][ordinary])))
      stop("Standardization would change the recorded composition")
  b$istd <- a$istd
  b$possible_overlap <- .overlap(b)
  for(k in .name_fields) b[[k]] <- a[[k]]
  b$proposed_name[yes] <- NA_character_
  b$name_status[yes] <- "standardized"
  b$name_rule[yes] <- "ceramide_approved"
  b$standardized_name <- chosen
  b$standard_duplicate <- .name_duplicates(chosen)
  if(!obj) return(b)
  rd <- rowData(x)
  for(k in setdiff(names(b),c("input_row","istd_source"))) rd[[k]] <- b[[k]]
  rowData(x) <- rd
  validObject(x)
  .record(x,"standardize",NA_character_,approved=approve,counts=table(b$name_status))
}
