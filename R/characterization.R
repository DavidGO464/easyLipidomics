# Build a common feature universe before splitting samples into groups.
.profile_input <- function(data,metric,measure,group_col,exclude_groups,duplicates,
                           missing_values,backtransform,classes=NULL,db_convention=NULL) {
  if(!inherits(data,"LipidomicsExperiment")) stop("Expected LipidomicsExperiment")
  .ready(data,measure)
  .flag(backtransform)
  if(!is.character(exclude_groups) || anyNA(exclude_groups)) stop("Invalid exclude_groups")
  cd <- colData(data)
  if(!is.null(group_col) && (!is.character(group_col) || length(group_col)!=1 ||
      !group_col %in% names(cd))) stop("Unknown group_col")
  groups <- if(is.null(group_col)) rep("All samples",ncol(data)) else as.character(cd[[group_col]])
  samples <- rep(TRUE,ncol(data))
  for(k in unique(c(group_col,intersect("group",names(cd))))) {
    samples <- samples & !tolower(trimws(as.character(cd[[k]]))) %in% tolower(trimws(exclude_groups))
  }
  groups <- groups[samples]
  if(!length(groups) || anyNA(groups) || any(!nzchar(trimws(groups)))) stop("Empty or missing sample groups")
  groups <- factor(groups,levels=unique(groups))
  a <- lipid_report(data)
  if(anyNA(a$istd)) stop("Unknown internal standard flags")
  keep <- !a$istd & a$status=="parsed" & !a$class_conflict & !is.na(a$Class)
  if(!is.null(classes)) {
    if(!is.character(classes)||!length(classes)||anyNA(classes)||anyDuplicated(classes))
      stop("Supply distinct class names")
    keep <- keep & a$Class %in% classes
  }
  dup <- keep & (a$standard_duplicate | a$possible_overlap)
  if(any(dup) && duplicates=="error")
    stop("Resolve duplicate or overlapping annotations with lipid_report() or use duplicates='exclude'")
  keep <- keep & !dup
  if(!is.null(db_convention)) {
    a$db <- if(db_convention=="shorthand") a$db_shorthand else a$db_chain_cc
    keep <- keep & is.finite(a$db) & is.finite(a$total_carbons)
  }
  x <- assay(data,measure)[keep,samples,drop=FALSE]
  if(!is.numeric(x) || any(is.infinite(x))) stop("Expected finite numeric intensities")
  incomplete <- rowSums(is.na(x))>0
  if(any(incomplete) && missing_values=="error")
    stop("Missing measurements. Resolve them or use missing_values='exclude' to drop incomplete features")
  keep[keep] <- !incomplete
  x <- x[!incomplete,,drop=FALSE]
  if(is_logged(data,measure)) {
    if(!backtransform) stop("Logged assay. Only for verified log2 values set backtransform=TRUE")
    x <- 2^x
    if(any(!is.finite(x) | x==0)) stop("Invalid log2 back-transformation")
  } else if(backtransform) stop("Back-transformation requires a logged assay")
  if(any(x<0)) stop("Use nonnegative linear intensities")
  detected <- rowSums(x>0)>0
  keep[keep] <- detected
  if(!any(keep)) stop("No detected eligible annotations")
  if(!all(classes %in% a$Class[keep])) stop("No eligible annotations for: ",
    paste(setdiff(classes,a$Class[keep]),collapse=", "))
  if(metric!="richness" && "filename" %in% names(rowData(data)) &&
     length(unique(rowData(data)$filename[keep]))>1)
    message("Multiple acquisition files. Check signal comparability before pooling peak areas.")
  if(any(!keep) || any(!samples)) message("Retained ",sum(keep),"/",length(keep),
    " annotations and ",sum(samples),"/",length(samples)," samples")
  .report_samples(colnames(data)[!samples])
  list(a=a[keep,,drop=FALSE],x=x[detected,,drop=FALSE],groups=groups,
       audit=list(retained_rows=which(keep),excluded_rows=which(!keep),
                  samples=colnames(data)[samples],review_rows=which(keep & a$requires_review)))
}

# Count distinct annotations present in a group. Give each sample equal weight
# in relative signal, even when total peak areas differ by orders of magnitude.
.profile_stats <- function(x,groups,key,metric) {
  do.call(rbind,lapply(levels(groups),function(g) {
    v <- x[,groups==g,drop=FALSE]
    n <- as.numeric(rowsum(matrix(as.integer(rowSums(v>0)>0)),key,reorder=FALSE))
    ans <- data.frame(group=g,samples=ncol(v),count=n,
                      richness_pct=if(sum(n)>0) 100*n/sum(n) else NA_real_)
    if(metric!="richness") {
      totals <- colSums(v)
      if(any(!is.finite(totals) | totals<=0))
        stop("Undefined signal share in group ",g,". Check for zero sample or class totals")
      ans$relative_signal <- 100*rowMeans(rowsum(sweep(v,2,totals,"/"),key,reorder=FALSE))
    }
    ans
  }))
}

.profile_long <- function(tab,metric,bubble=FALSE) {
  pieces <- list()
  if(metric!="relative_signal") pieces[[1]] <- transform(tab,metric="Richness",
    value=if(bubble) tab$count else tab$richness_pct)
  if(metric!="richness") pieces[[2]] <- transform(tab,metric="Relative signal",
    value=tab$relative_signal)
  z <- do.call(rbind,pieces)
  z$metric <- factor(z$metric,levels=unique(z$metric))
  z$group <- factor(z$group,levels=unique(z$group))
  z
}

.profile_output <- function(p,z,input,return_data) {
  .flag(return_data)
  out <- if(return_data) z else p
  attr(out,"audit") <- input$audit
  out
}

#' Richness and relative signal of intact lipids
#'
#' @param data A LipidomicsExperiment with one row per annotation.
#' @param metric Richness, relative signal, or both. Richness counts annotations
#' with positive area in at least one selected sample per group. Compare groups
#' with similar sample numbers and detection limits. Imputed values count as observed.
#' @param type Composition chart. Stacked bars compare groups on a common axis.
#' @param level Class or a full LIPID MAPS level. Missing labels remain Unassigned.
#' @param top_n Keep the top classes by pooled richness, breaking ties by name.
#' Other pools the remainder across all panels. NULL retains every class.
#' @param measure Intensity assay.
#' @param group_col Optional sample metadata column for separate groups.
#' @param exclude_groups Omit these labels in group_col or group, ignoring case.
#' Use character(0) to keep all samples. Check other QC labels before plotting.
#' @param duplicates Stop on duplicate standardized labels or possible overlaps,
#' or explicitly exclude all affected rows.
#' @param missing_values Stop on missing measurements or remove incomplete rows
#' across all selected samples. Infinite values are rejected.
#' @param backtransform Set TRUE only for a verified log2 assay without offsets
#' to restore linear intensities. Other transformations require external handling.
#' @param return_data Return a numeric summary table instead of a plot.
#' @param classes Optional class abbreviations for bubble panels.
#' @param db_convention Shorthand or inferred chain C=C including vinyl bonds.
#' @details Standards, unparsed or partial names, class conflicts and undetected
#' features are excluded. Inspect lipid_report for ambiguous ether linkages.
#' Signal is the sample mean of percentages computed within each sample, across
#' retained annotations for composition and separately within each class for
#' bubbles. Signal shares depend on analytical response and are not molar fractions.
#' Bubble area scales separately by metric across all classes and groups.
#' Unknown chain counts are excluded before computing bubble denominators.
#' @return A static ggplot or, with return_data=TRUE, a data frame for export.
#' The audit attribute lists retained and excluded row indices, retained sample
#' names and retained row indices requiring review.
#' @examples
#' data(data_normalized)
#' plot_lipid_composition(data_normalized, duplicates="exclude",
#'     backtransform=TRUE)
#' plot_lipid_bubble(data_normalized, duplicates="exclude",
#'     classes=c("PC","PE"), backtransform=TRUE)
#' @export
plot_lipid_composition <- function(data,metric=c("richness","relative_signal","both"),
  type=c("donut","pie","bar","stacked"),level=c("Class","Category","Main_class","Subclass"),
  top_n=NULL,measure="Area",group_col=NULL,exclude_groups=c("QC","blank"),
  duplicates=c("error","exclude"),missing_values=c("error","exclude"),
  backtransform=FALSE,return_data=FALSE) {
  metric <- match.arg(metric)
  type <- match.arg(type)
  level <- match.arg(level)
  inp <- .profile_input(data,metric,measure,group_col,exclude_groups,match.arg(duplicates),
                        match.arg(missing_values),backtransform)
  key <- as.character(inp$a[[level]])
  key[is.na(key)] <- "Unassigned"
  freq <- table(key)
  labels <- names(freq)[order(-as.numeric(freq),names(freq))]
  if(!is.null(top_n)) {
    if(!is.numeric(top_n)||length(top_n)!=1||!is.finite(top_n)||top_n<1||top_n!=floor(top_n))
      stop("Invalid top_n")
    if(top_n<length(labels)) {
      labels <- c(labels[seq_len(top_n)],"Other")
      key[!key %in% labels] <- "Other"
    }
  }
  tab <- .profile_stats(inp$x,inp$groups,key,metric)
  tab$label <- factor(rep(unique(key),nlevels(inp$groups)),levels=labels)
  z <- .profile_long(tab,metric)
  if(anyNA(z$value)) stop("No detected annotations in a sample group")
  circular <- type %in% c("donut","pie")
  if(circular) {
    hole <- if(type=="donut") 1.1 else 0
    p <- ggplot(z,aes(x=hole+.5,y=!!sym("value"),fill=!!sym("label"))) +
      geom_col(width=1,colour="white",linewidth=.18) + xlim(0,hole+1) +
      coord_polar(theta="y") + scale_y_continuous(expand=c(0,0))
  } else {
    field <- if(type=="stacked") "group" else "label"
    p <- ggplot(z,aes(x=!!sym(field),y=!!sym("value"),fill=!!sym("label"))) +
      geom_col(width=.74) + coord_flip() + labs(y="Share (%)",x=NULL)
  }
  if(type=="stacked" || nlevels(z$group)==1) p <- p + facet_wrap(~metric,nrow=1)
  else p <- p + facet_grid(group~metric)
  p <- .series(p,"label","fill") + labs(fill=NULL)
  p <- .present(p,"Lipid class composition",subtitle="Annotation richness or mean share of integrated peak area (%)")
  if(circular) p <- p + labs(x=NULL,y=NULL) + theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),
    axis.line=element_blank(),axis.title=element_blank(),panel.grid=element_blank(),
    panel.border=element_blank()) + geom_text(aes(label=ifelse(!!sym("value")>=6,
      sprintf("%.1f%%",!!sym("value")),"")),position=position_stack(vjust=.5),
      colour="white",fontface="bold",size=3)
  if(type=="bar") p <- p + guides(fill="none")
  .profile_output(p,z,inp,return_data)
}

#' @rdname plot_lipid_composition
#' @export
plot_lipid_bubble <- function(data,metric=c("richness","relative_signal","both"),
  classes=NULL,measure="Area",group_col=NULL,db_convention=c("shorthand","chain_cc"),
  exclude_groups=c("QC","blank"),duplicates=c("error","exclude"),
  missing_values=c("error","exclude"),backtransform=FALSE,return_data=FALSE) {
  metric <- match.arg(metric)
  db_convention <- match.arg(db_convention)
  inp <- .profile_input(data,metric,measure,group_col,exclude_groups,match.arg(duplicates),
                        match.arg(missing_values),backtransform,classes,db_convention)
  if(is.null(classes)) classes <- sort(unique(inp$a$Class))
  tab <- do.call(rbind,lapply(classes,function(k) {
    i <- inp$a$Class==k
    id <- inp$a[i,c("total_carbons","db")]
    key <- paste(id$total_carbons,id$db)
    cells <- id[!duplicated(key),,drop=FALSE]
    t <- .profile_stats(inp$x[i,,drop=FALSE],inp$groups,key,metric)
    t$Class <- k
    t$total_carbons <- rep(cells$total_carbons,nlevels(inp$groups))
    t$db <- rep(cells$db,nlevels(inp$groups))
    t
  }))
  z <- .profile_long(tab,metric,TRUE)
  z$Class <- factor(z$Class,levels=classes)
  z$db_convention <- db_convention
  maxima <- vapply(split(z$value,z$metric),max,numeric(1))
  z$area <- z$value/unname(maxima[as.character(z$metric)])
  z$panel <- if(nlevels(z$group)==1) z$metric else if(nlevels(z$metric)==1) z$group else
    interaction(z$group,z$metric,sep="\n",drop=TRUE)
  if(metric=="relative_signal") {
    breaks <- c(.1,.5,1)
    labels <- sprintf("%.1f%%",breaks*maxima[1])
  } else {
    counts <- unique(ceiling(maxima[1]*c(.1,.5,1)))
    breaks <- counts/maxima[1]
    labels <- if(metric=="both") sprintf("%d / %.1f%%",counts,breaks*maxima[2]) else counts
  }
  p <- ggplot(z,aes(!!sym("db"),!!sym("total_carbons"),colour=!!sym("Class"))) +
    geom_point(aes(size=!!sym("area")),alpha=.92) +
    scale_size_area(max_size=7,limits=c(0,1),breaks=breaks,labels=labels,
      name=switch(metric,both="Count / signal",richness="Count",relative_signal="Signal")) +
    scale_x_continuous(breaks=sort(unique(z$db)),expand=expansion(add=.65)) +
    scale_y_continuous(expand=expansion(add=1.5)) +
    labs(x=.db_label(db_convention),y="Total chain carbons")
  if(nlevels(z$panel)==1) p <- p + facet_wrap(~Class)
  else p <- p + facet_grid(panel~Class)
  p <- .series(p,"Class","colour") + guides(colour="none")
  p <- .present(p,"Intact lipid composition",subtitle=switch(metric,
    richness="Bubble area represents the number of detected annotations",
    relative_signal="Mean share of integrated peak area within each class",
    both="Bubble area shows annotation count or mean within-class peak area share on separate scales"))
  if(nlevels(z$group)>1) p <- p + theme(strip.text.y=element_text(angle=0,size=rel(.9)))
  .profile_output(p,z,inp,return_data)
}
