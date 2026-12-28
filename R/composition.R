.composition_fields <- c("db_shorthand","db_vinyl","db_chain_cc","linkage_type",
                         "linkage_confidence","structural_resolution","db_interpretation",
                         "requires_review","annotation_engine")
.composition <- function(z) {
  n <- nrow(z)
  ok <- z$status %in% "parsed"
  if ("class_conflict" %in% names(z)) ok <- ok & !z$class_conflict
  vinyl <- z$linkage %in% "P-"
  alkyl <- z$linkage %in% "O-"
  ambiguous <- alkyl & z$resolution=="sum" & z$total_cs>0 &
    !grepl("^plasmanyl",z$Molecule,ignore.case=TRUE)
  z$linkage_type <- rep("acyl",n)
  z$linkage_type[z$subclass %in% c("Cer","Cer1P","SM","HexCer","GlucCer","LacCer")] <- "sphingolipid"
  z$linkage_type[z$subclass %in% c("Sa","So","Sa1P","So1P")] <- "sphingoid_base"
  z$linkage_type[vinyl] <- "plasmenyl"
  z$linkage_type[alkyl] <- "plasmanyl"
  z$linkage_type[ambiguous] <- "unresolved_ether"
  z$linkage_type[!ok] <- "unresolved"
  z$linkage_confidence <- ifelse(!ok | ambiguous,"unresolved",
                                 ifelse(vinyl | alkyl,"explicit","inferred"))
  z$linkage_name <- unname(c(plasmenyl="Plasmenyl",plasmanyl="Plasmanyl",
                              unresolved_ether="Unresolved ether")[z$linkage_type])
  z$structural_resolution <- z$resolution
  z$structural_resolution[z$resolution=="chains" & z$separator %in% "/"] <- "reported_position"
  z$db_shorthand <- z$total_cs
  z$db_vinyl <- as.integer(vinyl)
  z$db_vinyl[ambiguous | !ok] <- NA_integer_
  # An O- sum already includes the unsaturation equivalent of a possible
  # vinyl ether. Adding another bond here would count the same bond twice.
  modified <- !is.na(z$oxygen) | grepl("oxo|epoxy|cy[0-9]|;OH|;keto",z$Molecule,ignore.case=TRUE)
  z$db_chain_cc <- z$total_cs + as.integer(vinyl)
  z$db_chain_cc[!ok | modified] <- NA_real_
  z$db_interpretation <- ifelse(!ok,"review annotation",
    ifelse(modified,"modified chain: C=C count unresolved",
    ifelse(vinyl,"shorthand plus one vinyl C=C",
    ifelse(ambiguous,"ether sum includes possible vinyl C=C","as reported for simple chains"))))
  z$requires_review <- !ok | ambiguous | modified
  z$annotation_engine <- rep("native",n)
  z
}

.db_label <- function(db_convention) {
  if(db_convention=="chain_cc") "Chain C=C (including vinyl)" else "Double bonds (shorthand)"
}

.composition_view <- function(x,db_convention,stratify_linkage) {
  .flag(stratify_linkage)
  if(db_convention=="shorthand" && !stratify_linkage) return(x)
  x <- .with_lm(x)
  if(db_convention=="chain_cc") {
    if(anyNA(x$db_chain_cc)) warning("Unknown chain C=C counts omitted from unsaturation groups")
    x$total_cs <- x$db_chain_cc
  }
  if(stratify_linkage) {
    if (!"base_class" %in% names(x)) x$base_class <- as.character(x$Class)
    x$Class <- x$base_class
    suffix <- c(plasmenyl=" P-",plasmanyl=" O-",unresolved_ether=" ether",unresolved=" unresolved")
    i <- x$linkage_type %in% names(suffix) & !is.na(x$Class)
    x$Class[i] <- paste0(x$Class[i],suffix[x$linkage_type[i]])
  }
  x
}
