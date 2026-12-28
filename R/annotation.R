#' Parse molecule names to extract lipid class and chain information.
#'
#' Parse lipid names to return a data.frame containing lipid class,
#' total chain length and unsaturation. Lipids should follow the pattern
#' 'class xx:x/yy:y', with class referring to the abbreviated lipid class,
#' xx:x as the composition of the first chain and yy:y as the second chain.
#' Alternatively, lipids can be supplied following the pattern 'class zz:z',
#' where zz:z indicates the combined chain length and unsaturation information.
#'
#' @param molecules A vector of names, or a LipidomicsExperiment in detailed mode.
#' @param detailed If TRUE, keep input order and repeats. Report resolution
#' (sum, chains or unresolved), status (parsed, partial or review), original
#' modifiers and available chain information. Partial totals require review
#' of the suffix. No sn position is inferred. Experiment standard flags come
#' from rowData. Vector flags use package heuristics. Default FALSE returns
#' one annotation per distinct name for joins.
#' Both modes use the same composition checks. TAG and DAG map to TG and DG.
#' A vacant 0:0 position is allowed for DG and lyso notation. Plasmenyl
#' and plasmanyl PC or PE names are read as P- and O- respectively.
#' A sum followed by a pipe or semicolon and an explicit class and chain list
#' must agree in class and totals. possible_overlap flags mixed resolution or
#' equivalent chain lists within the same class and composition for review.
#' It never merges rows. A missing chain is not inferred from the total.
#' @param engine Native by default. Optional rgoslin reads the unchanged input.
#' Consensus compares both results independently. Install rgoslin via BiocManager.
#' @param no_match How to handle lipids that cannot be parsed? Default is
#'   to give warnings.
#' @details original_name records the source. standardized_name contains an
#' accepted spelling. name_status is standard, standardized, review or unrecognized.
#' proposed_name is a candidate for approval via [standardize_lipids()].
#' clean_name remains a legacy internal label. Use standardized_name for display.
#' Category, Main_class and Subclass show full English names.
#' Category_code, Main_class_code and Subclass_code preserve identifiers.
#' total_carbons and total_double_bonds mirror total_cl and total_cs.
#' The implicit vinyl bond in P- is not added to the shorthand count.
#' db_shorthand preserves the reported number. db_vinyl counts known vinyl
#' ether bonds. db_chain_cc is an inferred count for supported simple chains,
#' excluding the headgroup and sterol scaffold. Unknown counts are NA.
#' An O- sum can represent an unresolved ether. Inspect linkage_type,
#' linkage_confidence, structural_resolution, db_interpretation and requires_review.
#' Non-native modes add raw rgoslin fields, including goslin_db, mass,
#' formula, level and normalized name. comparison compares class, totals,
#' reported linkage and comparable chains, not complete chemical identity.
#' Review disagreements and engine-only results before downstream use.
#' Lowercase subclass
#' remains the parser abbreviation. The legacy fields
#' LM_category, LM_main_class and LM_subclass and their codes are offline
#' LIPID MAPS assignments. LM_level describes the deepest mapped level.
#' Missing levels are NA. LM_mapping_version identifies the local crosswalk.
#' These fields do not identify a unique structure or change Class.
#' See https://www.lipidmaps.org/data/classification/LM_classification.php
#' @return A data.frame with lipid annotations as columns. Input lipid names
#'   are given in a column named "Molecule". Class follows the bundled class
#'   table. For example, PC(O-32:0) and PC O-32:0 have class_stub PCO
#'   and Class PC. Class-based enrichment and normalization pool them with PC.
#'
#' @export
#'
#' @examples
#' lipid_list <- c(
#'   "Lyso PE 18:1(d7)",
#'   "PE(32:0)",
#'   "Cer(d18:0/C22:0)",
#'   "TG(16:0/18:1/18:1)"
#' )
#' annotate_lipids(lipid_list)
#' annotate_lipids(c("PI 34:1p", "Cer d18:1/C12:0"), detailed = TRUE)
annotate_lipids <- function(molecules, no_match = c("warn", "remove", "ignore"),
                            detailed = FALSE, engine = c("native","rgoslin","consensus")) {
  engine <- match.arg(engine)
  no_match <- match.arg(no_match)
  if (engine == "native")
    return(.lm_annotate(.native_annotation(molecules,no_match,detailed)))
  .external_annotation(molecules,no_match,detailed,engine)
}

.legacy_annotation <- function(molecules, no_match = c("warn", "remove", "ignore")) {
  no_match <- match.arg(no_match)
  .data_internal("lipidDefaults")
  def <- .myDataEnv$lipidDefaults$clean_mols
  molecules <- unique(as.character(molecules))
  not_in_db <- molecules[!molecules %in% def$Molecule]


  in_db <- def[, c("Molecule", "clean_name", "ambig", "not_matched", "istd")] %>%
    filter(Molecule %in% molecules)

  if (length(not_in_db) > 0) {
    clean_ <- .clean_molecule_name(not_in_db)
    if (any(clean_$not_matched)) {
      if (no_match == "warn") {
        warning(
          "Some lipid names couldn't be parsed because they don't follow ",
          "the pattern 'CLS xx:x/yy:y' \n    ",
          paste0(clean_$Molecule[clean_$not_matched], collapse = ", ")
        )
      }
    }

    clean_ <- clean_ %>%
      .full_join_silent(in_db)
  } else {
    clean_ <- in_db
  }



  ret <- clean_ %>%
    filter(!not_matched) %>%
    .parse_lipid_info() %>%
    .left_join_silent(.myDataEnv$lipidDefaults$class_info) %>%
    mutate(Class = as.character(ifelse(is.na(Class), class_stub, Class)))

  if (no_match != "remove") {
    ret <- ret %>% .full_join_silent(clean_)
  }
  ret
}

#### Internal functions ############################################

.clean_molecule_name <- function(lipids_list) {
  .data_internal("lipidnames_pattern")
  p <- .myDataEnv$lipidnames_pattern
  olipids <- trimws(lipids_list)

  # 15-MHDA --> 17:0
  olipids <- sub("15-MHDA", "17:0", olipids)

  # Treat spaced PC and PE ethers like their parenthesized equivalents.
  olipids <- sub("^(PC|PE)[[:space:]]+([OP]-[0-9]+:[0-9]+)", "\\1\\2", olipids)

  # PC(O-32:0) --> PCO-32:0
  p2 <- paste0(p$class, "[ -]*\\(", "([OP]-\\d{1,2}:\\d{1,2}[^)]*)", "\\)")
  olipids <- gsub(p2, "\\1\\2", olipids)

  # Cer(d18:0/C18:0) --> Cer d18:0/18:0
  p2 <- paste0(
    p$class, "[ -]*\\(",
    "([[:alpha:]]{0,1}\\d{1,2}:\\d{1,2}[^)]*)", "\\)"
  )
  olipids <- gsub(p2, "\\1 \\2", olipids)

  # Cer d18:0/C18:0 --> Cer 18:0/18:0
  chain_p2 <- "([[:alpha:]]{0,1})(\\d{1,2}:\\d{1,2})"
  olipids <- gsub(chain_p2, "\\2", olipids)

  # TG 14:1 18:1 18:1 --> TG 14:1/18:1/18:1
  p2 <- paste0(p$chain, "[-_ ]", p$chain)
  for (i in seq_len(3)) olipids <- sub(p2, "\\1/\\2", olipids)

  # TG 14:1 18:1 18:1 --> TG 14:1/18:1/18:1
  p2 <- paste0(p$class, "[ -]", p$chain)
  olipids <- gsub(p2, "\\1 \\2", olipids)

  # Lyso PC --> LPC
  olipids <- sub("Lyso\\s?P", "LP", olipids)

  # 18:1(d7) LPC --> LPC 18:1(d7)
  olipids <- sub(
    "(^[[:digit:]+][^[:blank:]]*)[[:blank:]?](.*$)",
    "\\2 \\1", olipids
  )

  # LPC 18:1-d7 --> LPC 18:1(d7)
  olipids <- sub("[^(](d\\d)(\\D|$)", "(\\1)\\2", olipids)
  # Trim
  olipids <- sub(" NEG$", "", olipids)
  olipids <- sub(" ID\\d+$", "", olipids)

  # [] --> ()
  olipids <- sub("\\[(.*)\\]", "(\\1)", olipids)

  is_istd <- grepl(p$istd, olipids) |
    lipids_list %in% p$istd_list |
    olipids %in% p$istd_list

  return(data.frame(
    Molecule = lipids_list, clean_name = olipids,
    ambig = grepl(paste0("^", p$mol, "(\\s*/\\s*", p$mol, ")$"), olipids),
    not_matched = (!grepl(p$matching, olipids) & !grepl(p$istd, olipids)),
    istd = is_istd
  ))
}

#' @importFrom tidyr separate
.parse_lipid_info <- function(clean_df) {
  .data_internal("lipidnames_pattern")
  p <- .myDataEnv$lipidnames_pattern

  clean_df %>%
    mutate(
      first_mol = sub(
        paste0("^(", p$mol, ")(\\s*/\\s*", p$mol, ")?$"),
        "\\1", clean_name
      ),
      first_mol = sub(
        paste0(
          p$class, "[ -]",
          p$chain, "([/-]", p$chain, ")?",
          "([/-]", p$chain, ")?",
          "([/-]", p$chain, ")?.*$"
        ),
        "\\1#$#\\2#$#\\4#$#\\6#$#\\8", first_mol
      )
    ) %>%
    separate(
      first_mol, c("class_stub", "chain1", "chain2", "chain3", "chain4"),
      sep = "#\\$#"
    ) %>%
    separate(
      chain1, c("l_1", "s_1"),
      sep = "\\:", remove = FALSE, convert = TRUE
    ) %>%
    separate(
      chain2, c("l_2", "s_2"),
      sep = "\\:", remove = FALSE, convert = TRUE, fill = "right"
    ) %>%
    separate(
      chain3, c("l_3", "s_3"),
      sep = "\\:", remove = FALSE, convert = TRUE, fill = "right"
    ) %>%
    separate(
      chain4, c("l_4", "s_4"),
      sep = "\\:", remove = FALSE, convert = TRUE, fill = "right"
    ) %>%
    rowwise() %>%
    mutate(
      total_cl = sum(l_1, l_2, l_3, l_4, na.rm = TRUE),
      total_cs = sum(s_1, s_2, s_3, s_4, na.rm = TRUE)
    ) %>%
    ungroup()
}

# Defined as lipid annotations
utils::globalVariables(c(
  "first_mol",
  "chain1", "chain2", "chain3", "chain4",
  "l_1", "s_1", "l_2", "s_2", "l_3", "s_3", "l_4", "s_4",
  "total_cl", "total_cs",
  "Molecule", "clean_name", "ambig", "not_matched", "istd",
  "Class", "class_stub"
))
