.has_rgoslin <- function() requireNamespace("rgoslin", quietly=TRUE)

.goslin_table <- function(ids) {
  u <- unique(ids[!is.na(ids) & nzchar(trimws(ids))])
  b <- if (length(u)) suppressMessages(rgoslin::parseLipidNames(u)) else data.frame()
  idx <- match(ids,b$Original.Name)
  getcol <- function(k,default=NA_character_) {
    if (!k %in% names(b)) return(rep(default,length(ids)))
    b[[k]][idx]
  }
  data.frame(goslin_name=getcol("Normalized.Name"),goslin_class=getcol("Lipid.Maps.Main.Class"),
    goslin_c=getcol("Total.C",NA_real_),goslin_db=getcol("Total.DB",NA_real_),
    goslin_level=getcol("Level"),goslin_formula=getcol("Sum.Formula"),
    goslin_mass=getcol("Mass",NA_real_),goslin_message=getcol("Message"),
    goslin_grammar=getcol("Grammar"),goslin_extended=getcol("Extended.Species.Name"),
    goslin_lcb_o=getcol("LCB.O",NA_real_),
    goslin_bond=getcol("FA1.Bond.Type"),goslin_version=as.character(utils::packageVersion("rgoslin")))
}

.chain_key <- function(x) {
  apply(as.matrix(x[paste0("chain",1:4)]),1,function(v)
    paste(sort(v[!is.na(v)]),collapse="_"))
}

.external_annotation <- function(molecules,no_match,detailed,engine) {
  if (!.has_rgoslin()) stop("Install optional rgoslin with BiocManager::install('rgoslin')")
  a <- .lm_annotate(.native_annotation(molecules,"ignore",detailed))
  b <- .goslin_table(a$Molecule)
  # Project only representable names into the package schema. Retain the
  # unmodified external result, including species-level O- normalization.
  label <- b$goslin_name
  ext <- !is.na(label) & nzchar(label)
  vinyl <- grepl(" P$",b$goslin_extended) | b$goslin_bond %in% "ETHER_PLASMENYL"
  restore <- ext & vinyl & grepl("^[A-Za-z]+ O-[0-9]+:[0-9]+$",label) &
    is.finite(b$goslin_db) & b$goslin_db>=1
  label[restore] <- paste0(b$goslin_class[restore]," P-",b$goslin_c[restore],":",b$goslin_db[restore]-1)
  # A reported d/t/m base can be written with explicit hydroxyl groups
  # in the normalized name. Check external base oxygen independently.
  prefix <- c("m","d","t")[match(b$goslin_lcb_o,1:3)]
  base <- ext & !is.na(prefix) & grepl("^(SM|Cer)[ (][mdt][0-9]",a$Molecule) &
    grepl("^(SM|Cer) [0-9]+:[0-9]+;(O[123]|OH|[(]OH[)][23]|1OH,3OH)/[0-9]+:[0-9]+$",label)
  label[base] <- paste0(b$goslin_class[base]," ",prefix[base],
    sub("^[^ ]+ ","",sub(";[^/]+/","/",label[base])))
  g <- .lm_annotate(.native_annotation(label,"ignore",TRUE))
  nat <- a$status=="parsed"
  fit <- ext & g$status=="parsed" & is.finite(b$goslin_db) & is.finite(b$goslin_c) &
    g$total_cl==b$goslin_c & g$total_cs+as.integer(g$linkage %in% "P-")==b$goslin_db &
    g$Class==b$goslin_class
  fit[is.na(fit)] <- FALSE
  both <- nat & fit
  agree <- both & a$Class==g$Class & a$total_cl==g$total_cl &
    a$total_cs==g$total_cs & a$linkage_type==g$linkage_type &
    a$resolution==g$resolution & .chain_key(a)==.chain_key(g)
  agree[base] <- agree[base] & a$base_prefix[base]==prefix[base]
  agree[is.na(agree)] <- FALSE
  state <- rep("unresolved",nrow(a))
  state[nat & !ext] <- "native_only"
  state[!nat & fit & a$status!="partial"] <- "rgoslin_only"
  state[both & !agree] <- "conflict"
  state[agree] <- "agreement"
  state[agree & vinyl & a$db_vinyl %in% 1] <- "convention_harmonized"
  z <- a
  use <- if(engine=="rgoslin") fit else state=="rgoslin_only"
  use <- use & a$status!="partial"
  # Keep original feature identity, sample metadata and standard flags.
  fixed <- c("input_row","feature_id","Molecule","original_name","istd","istd_source")
  for(k in setdiff(intersect(names(g),names(a)),fixed)) z[[k]][use] <- g[[k]][use]
  reject <- if(engine=="rgoslin") !use else state %in% c("conflict","unresolved")
  if(any(reject)) {
    z$status[reject] <- z$name_status[reject] <- "review"
    z$not_matched[reject] <- TRUE
    z$reason[reject] <- ifelse(state[reject]=="conflict","Parser disagreement",
                                "Unresolved or unsupported external composition")
    for(k in intersect(names(z),c("Class","total_cl","total_cs","subclass","class_stub",
        "standardized_name","linkage","LM_level",.lm_fields,.composition_fields,
        grep("^(chain|notation|l_|s_)[1-4]$",names(z),value=TRUE)))) z[[k]][reject] <- NA
    z$resolution[reject] <- z$structural_resolution[reject] <- "unresolved"
  }
  if ("recorded_class" %in% names(z)) {
    z$class_conflict <- !is.na(z$recorded_class) & !is.na(z$Class) & z$recorded_class!=z$Class
    z$requires_review[z$class_conflict] <- TRUE
  }
  z$annotation_engine <- engine
  z$comparison <- state
  z$native_class <- a$Class
  z$native_c <- a$total_cl
  z$native_db <- a$total_cs
  for (k in names(b)) z[[k]] <- b[[k]]
  z$requires_review[reject | !agree] <- TRUE
  z$standard_duplicate <- .name_duplicates(z$standardized_name)
  z$possible_overlap <- .overlap(z)
  if (no_match=="warn" && any(z$requires_review)) warning("Review flagged annotations in requires_review")
  if (no_match=="remove") z <- z[!z$not_matched,,drop=FALSE]
  z
}
