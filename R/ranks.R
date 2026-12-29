.collections <- function(x) {
  allowed <- c("Class","total_cl","total_cs",.lm_names)
  if(!is.character(x) || !length(x) || any(!x %in% allowed))
    stop("Unknown lipid set collection")
  unique(x)
}

# Only rank statistics and invariant annotation fields survive aggregation.
.rank_rows <- function(x,method,rank.by) {
  keys <- c("contrast","Molecule")
  repeated <- duplicated(x[keys]) | duplicated(x[keys],fromLast=TRUE)
  audit <- data.frame(contrast=character(),Molecule=character(),n=integer(),
    min_logFC=numeric(),max_logFC=numeric(),opposite=logical(),abs_tie=logical(),
    resolved=numeric(),strategy=character())
  keep <- unique(c(keys,"Class","total_cl","total_cs","istd","status",.lm_fields,.composition_fields,".model_index","logFC",rank.by))
  x <- x[intersect(keep,names(x))]
  if(!any(repeated)) return(list(data=x,audit=audit))
  if(method=="error") stop("Resolve duplicate molecules within each contrast before enrichment or choose duplicates explicitly")
  if(rank.by!="logFC") stop("Automatic duplicate strategies require rank.by = 'logFC'")
  ids <- which(repeated)
  # Integer keys prevent collisions when names contain punctuation.
  ci <- match(x$contrast[ids],unique(x$contrast[ids]))
  mi <- match(x$Molecule[ids],unique(x$Molecule[ids]))
  groups <- split(ids,paste(ci,mi))
  audit <- do.call(rbind,lapply(groups,function(i) {
    v <- x$logFC[i]
    tie <- length(unique(v[abs(v)==max(abs(v))]))>1L
    chosen <- switch(method,max=max(v),max_abs=v[which.max(abs(v))],
                     mean=mean(v),median=stats::median(v))
    data.frame(contrast=as.character(x$contrast[i[1]]),Molecule=as.character(x$Molecule[i[1]]),
      n=length(v),min_logFC=min(v),max_logFC=max(v),opposite=min(v)<0 && max(v)>0,
      abs_tie=tie,resolved=chosen,strategy=method)
  }))
  rownames(audit) <- NULL
  x$logFC[vapply(groups,function(i)i[1],integer(1))] <- audit$resolved
  if(any(audit$opposite)) warning(sum(audit$opposite)," duplicate groups have opposite signs",
    if(method=="max_abs" && any(audit$abs_tie)) ". Equal absolute maxima use the first input row" else "",
    ". Inspect duplicate_report.",call.=FALSE)
  list(data=x[!duplicated(x[keys]),,drop=FALSE],audit=audit)
}

.set_limits <- function(n,collections,within_class) {
  collections <- .collections(collections)
  if(within_class && !all(collections %in% c("total_cl","total_cs")))
    stop("Within-class sets require total_cl or total_cs collections")
  if(is.null(names(n))) {
    .valid_size(n)
    return(setNames(rep(n,length(collections)),collections))
  }
  if(anyDuplicated(names(n)) || !setequal(names(n),collections))
    stop("Name one minimum size per selected collection")
  for(value in n) .valid_size(value)
  n[collections]
}

.model_sets <- function(g,paths,model,method) {
  x <- model$x[g$.model_index,,drop=FALSE]
  if(any(!is.finite(x))) stop("CAMERA and FRY need complete log intensities. Review missing data before fitting.")
  index <- lapply(paths,match,table=as.character(g$Molecule))
  contrast <- model$contrasts[,as.character(g$contrast[1])]
  if(method=="camera") {
    fit <- limma::camera(x,index,model$design,contrast=contrast,inter.gene.cor=NA_real_)
  } else {
    fit <- limma::fry(x,index,model$design,contrast=contrast)
  }
  out <- data.frame(pathway=rownames(fit),size=fit$NGenes,pval=fit$PValue,
                    direction=fit$Direction)
  if(method=="camera") out$correlation <- fit$Correlation
  else out$pval_mixed <- fit$PValue.Mixed
  out
}
