# Grammar by lipid family. A single token in a multi-chain class is a sum.
.chain_capacity <- c(PC=2,PE=2,PG=2,PI=2,PS=2,PA=2,SM=2,Cer=2,HexCer=2,
  GlucCer=2,LacCer=2,Cer1P=2,DG=2,TG=3,CL=4,LPC=1,LPE=1,LPA=1,LPI=1,
  LPS=1,LPG=1,FA=1,CE=1,Sa=1,So=1,Sa1P=1,So1P=1)

# Remove only delimited modifiers on the parsing copy.
.parse_copy <- function(x) {
  x <- sub("[[:space:]]*\\[M([+-][A-Za-z0-9]+)+\\][0-9]*[+-]$", "", x)
  x <- gsub("(?<=[0-9])\\([0-9]+[EZ](,[0-9]+[EZ])*\\)", "", x, perl=TRUE)
  gsub("(?<=[0-9]);O[0-9]*(?=[/_ )]|$)", "", x, perl=TRUE)
}

.native_annotation <- function(molecules, no_match, detailed) {
  .flag(detailed)
  obj <- inherits(molecules,"LipidomicsExperiment")
  if (obj) {
    if (!detailed) stop("For an experiment use detailed=TRUE")
    rd <- rowData(molecules)
    ids <- as.character(rd$Molecule)
  } else ids <- as.character(molecules)
  if (!length(ids)) stop("Supply at least one lipid name")
  u <- unique(ids)
  raw <- trimws(u)
  raw[is.na(raw)] <- ""
  # A suffix is evidence of a modifier, not proof of its linkage.
  suffix <- grepl("^[A-Za-z]+ [0-9]+:[0-9]+[po]$",raw)
  # Accept a summary followed by its explicit chains only after independent checks.
  pair <- grepl("^[A-Za-z0-9]+ [0-9]+:[0-9]+[ ]*[|;][ ]*[A-Za-z0-9]+[ (]",raw)
  canonical <- .standard_text(raw)
  # Parse the standardized spelling first, keeping legacy syntax for
  # annotated chains with an explicit C marker and two-part assertions.
  text <- canonical
  preserve <- grepl("[/_]C[0-9]",raw)
  text[preserve] <- raw[preserve]
  text[pair] <- sub("^[^|;]+[|;] *","",raw[pair])
  # Expand parenthesized ether names for parsing, keeping the measured identifier.
  text <- sub("^((plasmenyl|plasmanyl)(PC|PE)) *\\( *([0-9].*)\\)$","\\1 \\4",text)
  copy <- .parse_copy(.dialect(text))
  # Parse the backbone separately for additional single-ether classes.
  # All chain checks still use the original notation, including P-/O-.
  extra <- grepl("^(LPC|LPE|LPG|LPI|LPS|LPA|PG|PI|PS|PA|DG|TG) [OP]-[0-9]",copy)
  copy[extra] <- sub(" [OP]-"," ",copy[extra])
  copy[suffix] <- sub("[po]$","",copy[suffix])
  copy[!nzchar(copy)] <- "?"
  z <- .legacy_annotation(unique(copy),"ignore")
  z <- z[match(copy,z$Molecule),,drop=FALSE]
  z$Molecule <- u
  z$clean_name <- as.character(z$clean_name)
  z$clean_name[!nzchar(raw)] <- u[!nzchar(raw)]
  z <- .detail_annotation(z,text,suffix)
  z$clean_name[extra] <- text[extra]
  if (any(pair)) {
    left <- .dialect(sub(" *[|;].*$","",raw[pair]))
    expected <- paste(z$subclass[pair],paste0(z$total_cl[pair],":",z$total_cs[pair]))
    ok <- z$resolution[pair]=="chains" & expected==left & z$status[pair]=="parsed"
    bad <- which(pair)[!ok]
    if (length(bad)) {
      z$status[bad] <- "review"
      z$resolution[bad] <- "unresolved"
      z$reason[bad] <- "Summary and chain annotations disagree"
      z$not_matched[bad] <- TRUE
      for (k in c("Class","total_cl","total_cs",grep("^(chain|notation|l_|s_)[1-4]$",names(z),value=TRUE)))
        z[[k]][bad] <- NA
    }
  }
  canonical[pair & z$status=="parsed"] <- .standard_text(text[pair & z$status=="parsed"])
  z <- .name_audit(z,raw,canonical)
  z$possible_overlap <- .overlap(z)
  if (!detailed) {
    # Keep distinct measured features distinct even when summaries coincide.
    changed <- raw!=copy & nzchar(raw)
    z$clean_name[changed] <- raw[changed]
  } else {
    # Preserve the input order, including repeated transition labels.
    z <- z[match(ids,u),,drop=FALSE]
    z$input_row <- seq_along(ids)
    if (!obj) z$possible_overlap <- .overlap(z)
    if (obj) {
      z$feature_id <- rownames(molecules)
      if ("original_name" %in% names(rd)) {
        z$original_name <- as.character(rd$original_name)
        full <- startsWith(z$original_name,"SB N-(") & !is.na(z$original_name) & startsWith(raw[match(ids,u)],"SB N-(")
        z$proposed_name[full] <- .cer_proposals(z$original_name[full])
        z$name_rule[full & is.na(z$proposed_name)] <- "check_input"
        if ("name_rule" %in% names(rd)) {
          prior <- rd$name_rule %in% c("ceramide_approved","shorthand") &
            !is.na(rd$standardized_name) & rd$standardized_name==ids
          prior[is.na(prior)] <- FALSE
          z$name_rule[prior] <- rd$name_rule[prior]
          z$name_status[prior] <- "standardized"
          z$proposed_name[prior] <- rd$proposed_name[prior]
        }
      }
      z$istd <- rd$istd
      z$istd_source <- "rowData"
      z$possible_overlap <- .overlap(z)
      z$recorded_class <- as.character(rd$Class)
      z$class_conflict <- !is.na(z$recorded_class) & !is.na(z$Class) &
        z$recorded_class!=z$Class
    }
  }
  z$standard_duplicate <- .name_duplicates(z$standardized_name)
  if (no_match=="warn" && any(z$status=="partial"))
    warning("Partial annotation: verify suffix conventions before interpreting linkage")
  fail <- z$not_matched
  if (no_match=="warn" && any(fail))
    warning("Some lipid names couldn't be parsed: ",paste(utils::head(unique(z$Molecule[fail]),8),collapse=", "),
            if (sum(fail)>8) " ... see rows with status=review" else "")
  if (no_match=="remove") z <- z[!fail,,drop=FALSE]
  z
}

.detail_annotation <- function(z,raw,suffix) {
  capture <- function(pattern) {
    hit <- regmatches(raw,gregexpr(pattern,raw,perl=TRUE))
    vapply(hit,function(v) if(length(v)) paste(v,collapse=" | ") else NA_character_,"")
  }
  token <- regmatches(raw,gregexpr("[0-9]+:[0-9]+",raw))
  parts <- regmatches(raw,gregexpr(
    "(?:(?<![A-Za-z0-9])[dmtC]\\s*|[OP]-)?[0-9]+:[0-9]+(?:\\([0-9]+[EZ](?:,[0-9]+[EZ])*\\)|;O[0-9]*)*",
    raw,perl=TRUE))
  count <- lengths(token)
  active <- vapply(token,function(x)sum(x!="0:0"),integer(1))
  number <- function(pattern) vapply(token,function(x)sum(as.numeric(sub(pattern,"",x))),numeric(1))
  carbons <- number(":.*")
  db <- number(".*:")
  family <- as.character(z$class_stub)
  family[family %in% c("PCO","PCP","PEO","PEP")] <- substr(family[family %in% c("PCO","PCP","PEO","PEP")],1,2)
  cap <- unname(.chain_capacity[family])
  # At minimum every declared double bond needs two distinct carbon positions.
  impossible <- vapply(token,function(x) {
    cc <- as.numeric(sub(":.*","",x))
    ss <- as.numeric(sub(".*:","",x))
    any((cc==0 & ss!=0) | (cc>0 & ss>=cc))
  },logical(1))
  z$subclass <- as.character(z$class_stub)
  z$adduct <- capture("\\[M([+-][A-Za-z0-9]+)+\\][0-9]*[+-]$")
  z$positions <- capture("\\([0-9]+[EZ](,[0-9]+[EZ])*\\)")
  z$oxygen <- capture(";O[0-9]*")
  z$isotope <- capture("\\([dD][0-9]+\\)|\\[[dD][0-9]+\\]|-[dD][0-9]+\\b")
  z$base_prefix <- capture("(?<=[ (])[dmt](?=\\s*[0-9]+:)")
  z$linkage <- capture("(?<=[ (])[OP]-(?=[0-9]+:)")
  z$linkage[grepl("^plasmenyl(PC|PE) +[0-9]",raw)] <- "P-"
  z$linkage[grepl("^plasmanyl(PC|PE) +[0-9]",raw)] <- "O-"
  z$suffix <- ifelse(suffix,sub(".*([po])$","\\1",raw),NA_character_)
  z$linkage[is.na(z$linkage) & family %in% c("PC","PE") & z$class_stub %in% c("PCP","PEP")] <- "P-"
  z$linkage[is.na(z$linkage) & family %in% c("PC","PE") & z$class_stub %in% c("PCO","PEO")] <- "O-"
  z$separator <- ifelse(grepl("_",raw,fixed=TRUE),"_",
    ifelse(grepl("/",raw,fixed=TRUE),"/",NA_character_))
  z$istd_source <- rep("package rule",nrow(z))
  # A vacant position is permitted in lyso and diacylglycerol notation.
  vacancy <- (family %in% c("LPC","LPE","LPA","LPI","LPS","LPG") & count==2 & active==1) |
    (family=="DG" & count==3 & active==2)
  bad <- impossible | z$not_matched | is.na(cap) | count==0L | carbons<=0 |
    count>4L | active>cap | (count>cap & !vacancy) |
    (count>1 & active!=cap) | carbons!=z$total_cl | db!=z$total_cs |
    grepl("[?|]",raw) | z$ambig
  ether <- !is.na(z$linkage)
  bad <- bad | (ether & (!z$linkage %in% c("P-","O-") |
    !family %in% c("PC","LPC","PE","LPE","PG","LPG","PI","LPI","PS","LPS","PA","LPA","DG","TG") |
    grepl("[/_][OP]-",raw) | grepl("[OP]-0:",raw)))
  bad[is.na(bad)] <- TRUE
  # The vinyl linkage itself consumes two carbon positions.
  for (i in which(z$linkage %in% "P-" & count>0L)) {
    first <- token[[i]][1]
    if(as.numeric(sub(":.*","",first)) <= as.numeric(sub(".*:","",first))+1)
      bad[i] <- TRUE
  }
  z$resolution <- ifelse(bad,"unresolved",ifelse(count==1 & cap>1,"sum","chains"))
  z$status <- ifelse(bad,"review",ifelse(suffix,"partial","parsed"))
  z$reason <- ifelse(bad,"Unknown class, unsupported syntax or inconsistent composition",
    ifelse(suffix,"Verify suffix convention before assigning linkage",NA_character_))
  # Legacy chain1 may contain the sum. Never present this as an actual chain.
  clear <- z$resolution!="chains"
  for (i in 1:4) {
    ck <- paste0("chain",i)
    z[[paste0("notation",i)]] <- vapply(parts,function(v) v[i],character(1))
    z[[paste0("notation",i)]][clear | z[[ck]] %in% "0:0"] <- NA_character_
    blank <- clear | z[[ck]] %in% c("","0:0")
    for (k in c(ck,paste0("l_",i),paste0("s_",i))) z[[k]][blank] <- NA
  }
  for (k in c("Class","total_cl","total_cs")) z[[k]][bad] <- NA
  z$not_matched <- bad
  z$clean_name[suffix] <- raw[suffix]
  z
}

.dialect <- function(x) {
  x <- gsub("[[:space:]]+", " ", trimws(x))
  x <- gsub(" +\\)", ")", x)
  x <- sub("^plasmenyl(PC|PE) +(?=[0-9])","\\1 P-",x,perl=TRUE)
  x <- sub("^plasmanyl(PC|PE) +(?=[0-9])","\\1 O-",x,perl=TRUE)
  x <- sub("^TAG(?=[ (])","TG",x,perl=TRUE)
  x <- sub("^DAG(?=[ (])","DG",x,perl=TRUE)
  x <- sub("^Ceramide(?=[ (])","Cer",x,perl=TRUE)
  x <- sub("^Lyso[ -]?(PC|PE|PG|PI|PS|PA)(?=[ (])","L\\1",x,perl=TRUE,ignore.case=TRUE)
  x <- sub("^([A-Za-z]+)\\s*\\(\\s*([OP]-)?([0-9])","\\1(\\2\\3",x,perl=TRUE)
  gsub("[[:space:]]*([/_])[[:space:]]*","\\1",x)
}

# A potential overlap is a review signal. Neither equal totals nor an
# unordered match are sufficient evidence that features are identical.
.overlap <- function(z) {
  flag <- rep(FALSE,nrow(z))
  idx <- which(z$status!="review" & !z$istd)
  if (length(idx)<2) return(flag)
  key <- paste(z$subclass,z$linkage,z$total_cl,z$total_cs,z$suffix)
  groups <- split(idx,key[idx])
  for (ii in groups[lengths(groups)>1]) {
    if (any(z$resolution[ii]=="sum")) {
      flag[ii] <- TRUE
    } else {
      parts <- vapply(ii,function(i) {
        values <- unlist(z[i,paste0("chain",1:4)],use.names=FALSE)
        paste(sort(values[!is.na(values)]),collapse="_")
      },"")
      flag[ii] <- duplicated(parts) | duplicated(parts,fromLast=TRUE)
    }
  }
  flag
}
