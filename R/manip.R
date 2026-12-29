#' Functions to get and set attributes of LipidomicsExperiment objects
#'
#' @param data LipidomicsExperiment object.
#' @param measure Which measure to get / set attributes of.
#' @param val Value to be assigned to the attribute.
#'
#' @return Logical flag for getters, modified LipidomicsExperiment for setters.
#' @rdname set_attr
#' @export
#' @examples
#' data(data_normalized)
#' is_logged(data_normalized, "Area")
#' is_summarized(data_normalized)
is_logged <- function(data, measure) {
  .measure(data, measure)
  assay_annot <- mcols(assays(data), use.names = TRUE)
  !is.null(assay_annot) && TRUE %in% assay_annot[measure, "logged"]
}

#' @rdname set_attr
#' @export
set_logged <- function(data, measure, val) {
  .flag(val)
  .measure(data, measure)
  if (is.null(mcols(assays(data)))) {
    mcols(assays(data)) <- list(logged = FALSE, normalized = FALSE)
  }
  metadata(data)$unverified <- setdiff(metadata(data)$unverified,"logged")
  mcols(assays(data), use.names = TRUE)[measure, "logged"] <- val
  .record(data,"set_logged",measure,value=val)
}

#' @rdname set_attr
#' @export
is_normalized <- function(data, measure) {
  .measure(data, measure)
  assay_annot <- mcols(assays(data), use.names = TRUE)
  !is.null(assay_annot) && TRUE %in% assay_annot[measure, "normalized"]
}

#' @rdname set_attr
#' @export
set_normalized <- function(data, measure, val) {
  .flag(val)
  .measure(data, measure)
  if (is.null(mcols(assays(data)))) {
    mcols(assays(data)) <- list(logged = FALSE, normalized = FALSE)
  }
  metadata(data)$unverified <- setdiff(metadata(data)$unverified,"normalized")
  mcols(assays(data), use.names = TRUE)[measure, "normalized"] <- val
  .record(data,"set_normalized",measure,value=val)
}

#' @rdname set_attr
#' @export
is_summarized <- function(data) {
  metadata(data)$summarized
}

#' @rdname set_attr
#' @export
set_summarized <- function(data, val) {
  .flag(val)
  metadata(data)$summarized <- val
  .record(data,"set_summarized",NA_character_,value=val)
}

#' Get a list of molecules that couldn't be parsed by `easyLipidomics`
#'
#' @param data LipidomicsExperiment object.
#'
#' @return A character vector of the molecule names that could not be parsed.
#'
#' @export
#' @examples
#' data(data_normalized)
#' non_parsed_molecules(data_normalized)
non_parsed_molecules <- function(data) {
  unique(rowData(data)$Molecule[rowData(data)$not_matched])
}

#' Remove molecules that couldn't be parsed by `easyLipidomics` from the dataset
#'
#' @param data LipidomicsExperiment object.
#'
#' @return A filtered LipidomicsExperiment object.
#'
#' @export
#' @examples
#' data(data_normalized)
#' remove_non_parsed_molecules(data_normalized)
remove_non_parsed_molecules <- function(data) {
  .record(data[!rowData(data)$not_matched, ],"remove_unparsed",NA_character_,removed=non_parsed_molecules(data))
}


#' Rename molecules in a dataset.
#'
#' This function enables users to rename selected molecules in the dataset,
#' so that they can be parsed correctly by `easyLipidomics` or modify the lipid class.
#' `easyLipidomics` automatically updates the annotation for the renamed molecules.
#'
#' @param data LipidomicsExperiment object.
#' @param old A character vector of the molecule names to be renamed.
#' @param new A character vector of the new molecule names.
#'
#' @return A LipidomicsExperiment object with molecules name and annotation
#'   updated.
#'
#' @export
#' @examples
#' data(data_normalized)
#' old_names <- rowData(data_normalized)$Molecule
#' # replace PCO with plasmenylPC
#' new_names <- sub("^LPE", "LysoPE", old_names)
#' update_molecule_names(data_normalized, old_names, new_names)
update_molecule_names <- function(data, old, new) {
  mapping <- unique(data.frame(old=as.character(old),new=as.character(new)))
  if (length(old)!=length(new)) stop("Renaming lengths differ")
  old <- mapping$old
  new <- mapping$new
  .ids(old, "old molecule")
  if (length(old)!=length(new) || anyNA(new) || any(!nzchar(trimws(new)))) stop("Invalid renaming")
  src <- unique(as.character(rowData(data)$Molecule))
  if (!all(old %in% src)) stop("Unknown molecule")
  src[match(old,src)] <- new
  .ids(src,"renamed molecule")
  updated_names <- to_df(data, "row") %>%
    left_join(data.frame(Molecule = old, new_names = new), by="Molecule") %>%
    mutate(Molecule = coalesce(as.character(new_names), as.character(Molecule))) %>%
    select(-new_names)

  updated_annot <- annotate_lipids(updated_names$Molecule)
  removed_cols <- colnames(updated_annot)[colnames(updated_annot) != "Molecule"]
  updated_row_data <- updated_names %>%
    select(-dplyr::any_of(removed_cols)) %>%
    left_join(updated_annot, by="Molecule")

  # Identification edits cannot change an experimental standard assignment.
  updated_row_data$istd <- rowData(data)$istd
  previous <- rowData(data)
  updated_row_data$original_name <- if ("original_name" %in% names(previous))
    previous$original_name else as.character(previous$Molecule)
  same <- as.character(previous$Molecule)==as.character(updated_row_data$Molecule)
  for(k in intersect(c("proposed_name","name_rule","name_status"),names(previous)))
    updated_row_data[[k]][same] <- previous[[k]][same]
  updated_row_data$standard_duplicate <- .name_duplicates(updated_row_data$standardized_name)
  row_dimname <- metadata(data)$dimnames[[1]]

  rowData(data) <- toDataFrame(updated_row_data, row.names.col = row_dimname)
  .record(data,"rename",NA_character_,mapping=mapping)
}


#' Remove molecules with CV larger that a threshold
#'
#' @param data LipidomicsExperiment object.
#' CV is calculated on the linear intensity scale. Logged assays are
#' back-transformed from log2. Use a subset of comparable QC samples.
#' @param qc Sample IDs or logical mask for technical CV. NULL uses all samples.
#'   All sample columns are returned for retained rows.
#' @param cv.cutoff CV threshold (numeric).  Default is `20`.
#' @param measure Which measure used to calculate CV, usually Area (default).
#'
#' @return LipidomicsExperiment object with molecules filtered.
#' @export
#'
#' @examples
#' data(data_normalized)
#' filter_by_cv(data_normalized)
filter_by_cv <- function(data, cv.cutoff = 20, measure = "Area", qc=NULL) {
  .ready(data,measure)
  if (!is.numeric(cv.cutoff) || length(cv.cutoff)!=1 || !is.finite(cv.cutoff) || cv.cutoff<0) stop("Invalid CV cutoff")
  ids <- if(is.null(qc)) colnames(data) else .qc_ids(data,qc)
  if(length(ids)<2) stop("CV requires at least two samples")
  cv <- apply(.linear_signal(data,measure,assay(data,measure)[,ids,drop=FALSE]), 1, .cv)
  if (anyNA(cv)) warning("Excluding undefined CV for ", sum(is.na(cv)), " features")
  keep_molecules <- is.finite(cv) & cv <= cv.cutoff
  .record(data[keep_molecules, ],"filter_cv",measure,cutoff=cv.cutoff,cv_samples=ids,cv=cv,removed=rownames(data)[!keep_molecules])
}

utils::globalVariables(c("new_names"))
