#' Lipid set enrichment analysis (LSEA)
#'
#' @param de.results Output of [de_analysis()].
#' Internal standards are excluded from both the background and sets.
#' Duplicate handling is per contrast and exact molecule name.
#' Annotations must be consistent across contrasts. Unsigned p values
#' cannot be used for ranking. Use signed logFC or moderated t.
#' Supplying nperm selects fgseaSimple. Without it fgsea uses multilevel.
#' @param duplicates Default error stops on repeated names. For logFC,
#' max keeps the largest signed value, max_abs retains the sign of the largest
#' magnitude (first input row on a tie), mean and median summarize logFC.
#' Opposite signs trigger a warning. The input table remains unchanged.
#' @param collections Character vector of set families. The default is Class,
#' total_cl and total_cs. Optional Category, Main_class and Subclass use full
#' names. Unassigned labels do not form sets but remain in the ranking.
#' @param allow_overlap Set TRUE after reviewing potential repeated measurements.
#'   By default, mixed sum and chain assignments or equivalent chain lists in
#'   the same contrast must be resolved. Distinct names are never merged.
#' @param rank.by Signed logFC (default) or moderated t for fgsea.
#' @param method fgsea for exploratory preranked tests, camera for competitive
#' testing with a residual correlation estimate per set, or fry for a
#' self-contained rotation approximation. The latter two require differential
#' results computed with keep_model=TRUE and complete intensities. They use
#' the design and contrast directly, not the moderated rankings. They do not
#' inherit robust or trend moderation from differential testing.
#' @param within_class Test length and unsaturation separately in each class,
#' with that class as the background. Adjust jointly across classes per contrast.
#' @param min_size Minimum number of molecules in a set to be included
#'   in enrichment. Use one integer or a named vector by selected collection.
#' @param ... Extra parameters passed to [fgsea::fgsea()].
#'
#' @return `lsea` returns set, contrast, size, pval and padj plus method-specific
#'   results. Only fgsea reports NES. FRY uses directional p values for padj.
#'   BH adjustment covers all tested sets within a contrast.
#'   The results also contain the following attributes: \itemize{
#'     \item de.results    Original de.results input.
#'     \item duplicate_report   One audit row per repeated name and contrast.
#'     \item ranked_data   Resolved inputs, without unrelated test statistics.
#'       Use this table for plot_enrichment after resolving duplicates.
#'     \item duplicates   Requested duplicate strategy.
#'     \item rank.by   Measure used to rank lipid molecules.
#'     \item sets   Pooled sets. See sets_by_contrast for eligible sets per contrast.
#'     \item overlap_review   Possible overlapping names retained per contrast.
#'   }
#'
#' @importFrom rlang :=
#' @export
#'
#' @examples
#' data(data_normalized)
#' de_results <- de_analysis(
#'   data_normalized,
#'   HighFat_water - NormalDiet_water,
#'   measure = "Area"
#' )
#' # Restrict this example to unambiguous, fully parsed rows.
#' review <- annotate_lipids(de_results$Molecule, no_match="ignore", detailed=TRUE)
#' de_results <- de_results[review$status=="parsed" & !review$possible_overlap,]
#' enrich_results <- lsea(
#'   de_results,
#'   rank.by = "logFC", min_size = 4, BPPARAM = BiocParallel::SerialParam()
#' )
#' @param db_convention Use shorthand counts (default) or chain C=C including
#' vinyl bonds. Unknown counts are omitted from unsaturation groups.
#' @param stratify_linkage Split Class by linkage. Length and unsaturation sets
#' remain pooled. Stratified trends are faceted by class and linkage.
lsea <- function(de.results,
  rank.by = c("logFC", "t", "P.Value", "adj.P.Val"), min_size = 2, ..., allow_overlap = FALSE,
  duplicates = "error", collections = c("Class","total_cl","total_cs"),
  db_convention=c("shorthand","chain_cc"), stratify_linkage=FALSE,
  method=c("fgsea","camera","fry"), within_class=FALSE) {
  db_convention <- match.arg(db_convention)
  method <- match.arg(method)
  .flag(within_class)
  if(within_class && missing(collections)) collections <- c("total_cl","total_cs")
  min_size <- .set_limits(min_size,collections,within_class)
  model <- attr(de.results,"set_model")
  if(method!="fgsea") {
    if (!missing(rank.by) || ...length()) stop("rank.by and fgsea options apply only to fgsea")
    if (!identical(duplicates,"error")) stop("Resolve duplicates before model-based enrichment")
    if (is.null(model) || !model$id %in% names(de.results))
      stop("Use de_analysis or de_design with keep_model=TRUE and a single-degree-of-freedom contrast")
  }
  if (!is.character(duplicates) || length(duplicates)!=1 ||
      !duplicates %in% c("error","max","max_abs","mean","median"))
    stop("Invalid duplicates strategy")
  collections <- .collections(collections)
  rank.by <- match.arg(rank.by)
  original <- de.results
  if (rank.by=="t" && !"t" %in% names(de.results)) stop("Missing moderated t statistic. Supply differential results with a t column.")
  required <- c(rank.by,"contrast","Molecule","istd","Class","total_cl","total_cs")
  if (!is.data.frame(de.results) || !all(required %in% names(de.results)) ||
      !is.logical(de.results$istd) || !is.numeric(de.results[[rank.by]]) ||
      anyNA(de.results$contrast) || any(!nzchar(trimws(de.results$contrast))) ||
      anyNA(de.results$istd)) stop("Invalid LSEA input")
  de.results <- as.data.frame(de.results)
  if(any(collections %in% .lm_names)) de.results <- .with_lm(de.results)
  annotations <- unique(de.results[unique(c("Molecule","Class","total_cl","total_cs","istd",
                                            intersect(c(.lm_names,.composition_fields),names(de.results))))])
  if (anyDuplicated(annotations$Molecule))
    stop("Conflicting molecule annotations across rows")
  de.results <- de.results[!de.results$istd,,drop=FALSE]
  if (!nrow(de.results)) stop("No non-standard molecules")
  if (rank.by %in% c("P.Value","adj.P.Val") && any(de.results[[rank.by]] < 0 | de.results[[rank.by]] > 1, na.rm=TRUE))
    stop("Ranked p values must be between 0 and 1")
  if (anyNA(de.results$Molecule) || any(!nzchar(as.character(de.results$Molecule))) ||
      any(!is.finite(de.results[[rank.by]]))) stop("Missing names or non-finite ranks")
  if (rank.by %in% c("P.Value","adj.P.Val"))
    stop("Unsigned p values cannot rank direction. Use rank.by='t' or 'logFC'.")
  if(method!="fgsea") {
    j <- match(as.character(de.results[[model$id]]),rownames(model$x))
    if(anyNA(j) || any(as.character(de.results$Molecule)!=model$molecules[j]) ||
       !all(de.results$contrast %in% colnames(model$contrasts)))
      stop("Feature IDs, molecules or contrasts disagree with retained model")
    de.results$.model_index <- j
  }
  .flag(allow_overlap)
  if ("status" %in% names(de.results) && any(!de.results$status %in% "parsed"))
    stop("Resolve partial or unrecognized annotations before enrichment")
  resolved <- .rank_rows(de.results,duplicates,rank.by)
  de.results <- resolved$data
  groups <- split(seq_len(nrow(de.results)),de.results$contrast,drop=TRUE)
  overlap <- lapply(groups,function(ii) {
    v <- as.character(de.results$Molecule[ii])
    a <- annotate_lipids(v,no_match="ignore",detailed=TRUE)
    if (!"status" %in% names(de.results) && any(a$status=="partial"))
      stop("Resolve partial annotations before enrichment")
    a$istd <- FALSE
    v[.overlap(a)]
  })
  if (any(lengths(overlap)>0) && !allow_overlap)
    stop("Review possible overlap before LSEA. Resolve or explicitly set allow_overlap=TRUE: ",
         paste(utils::head(unique(unlist(overlap)),8),collapse=", "))
  de.results <- .composition_view(de.results,db_convention,stratify_linkage)
  sets <- gen_lipidsets(de.results,min_size,collections,within_class=within_class)
  if (!length(sets)) stop("Unable to generate lipid sets, possibly because of missing annotations.")
  de.results <- arrange(de.results, contrast, Molecule)
  contrast.list <- split.data.frame(de.results, de.results$contrast, drop=TRUE)


  by_contrast <- lapply(contrast.list,function(x) {
    if (length(contrast.list)==1L) return(sets)
    local <- gen_lipidsets(x,min_size,collections,within_class=within_class)
    if (!length(local)) stop("No eligible sets in contrast ",x$contrast[1])
    local
  })
  res <- lapply(contrast.list,function(x) {
    pathways <- by_contrast[[as.character(x$contrast[1])]]
    groups <- if(within_class) split(x,x$Class,drop=TRUE) else list(x)
    out <- lapply(groups,function(g) {
      paths <- pathways[vapply(pathways,function(p) p[1] %in% g$Molecule,logical(1))]
      if (!length(paths)) return(NULL)
      if (method=="fgsea") {
        z <- .gsea_fun(paths,to_named_list(g,"Molecule",rank.by),minSize=min(min_size),...)
      } else z <- .model_sets(g,paths,model,method)
      if (within_class) z$background_class <- rep(as.character(g$Class[1]),nrow(z))
      z
    })
    out <- dplyr::bind_rows(out)
    if(!nrow(out)) stop("No sets tested. Check the size thresholds.")
    out$padj <- stats::p.adjust(out$pval,"BH")
    if(method=="fry") out$padj_mixed <- stats::p.adjust(out$pval_mixed,"BH")
    out
  }) %>% bind_rows(.id="contrast")

  res <- res %>% arrange(padj) %>% rename(set = pathway)
  attr(res, "de.results") <- original
  attr(res, "duplicates") <- duplicates
  attr(res, "duplicate_report") <- resolved$audit
  attr(res,"db_convention") <- db_convention
  attr(res,"stratify_linkage") <- stratify_linkage
  attr(res, "ranked_data") <- de.results
  attr(res, "collections") <- collections
  attr(res, "rank.by") <- if(method=="fgsea") rank.by else NULL
  attr(res,"method") <- method
  attr(res,"within_class") <- within_class
  attr(res,"min_size") <- min_size
  attr(res, "sets") <- sets
  attr(res, "sets_by_contrast") <- by_contrast
  attr(res, "overlap_review") <- overlap

  return(res)
}

.gsea_fun <- function(pathways, stats, minSize = 2, ...) {
  fgsea::fgsea(
    pathways = pathways, stats = stats,
    minSize = minSize, ...
  )
}

#' @describeIn lsea gets a list of significantly changed lipid sets
#'
#' @param enrich.results Output of [lsea()].
#' @param p.cutoff Significance threshold.  Default is `0.05`.
#' @param size.cutoff Minimum number of lipids in a set tested for enrichment.
#'    Default is `2`.
#'
#' @return `significant_lipidsets` returns a list of character vectors of
#'   significantly enriched sets for each contrast.
#' @export
#' @examples
#' sig_lipidsets <- significant_lipidsets(enrich_results)
significant_lipidsets <- function(enrich.results, p.cutoff = 0.05,
  size.cutoff = 2) {
  if (!is.numeric(p.cutoff) || length(p.cutoff)!=1L || !is.finite(p.cutoff) ||
      p.cutoff<0 || p.cutoff>1) stop("Invalid p.cutoff")
  .valid_size(size.cutoff)
  out <- enrich.results %>%
    filter(padj < p.cutoff, size >= size.cutoff) %>%
    (function(x) split(x$set, x$contrast))
  if(isTRUE(attr(enrich.results,"within_class")) || identical(attr(enrich.results,"db_convention"),"chain_cc") || isTRUE(attr(enrich.results,"stratify_linkage"))) {
    attr(out,"within_class") <- attr(enrich.results,"within_class")
    attr(out,"db_convention") <- attr(enrich.results,"db_convention")
    attr(out,"stratify_linkage") <- attr(enrich.results,"stratify_linkage")
    attr(out,"ranked_data") <- attr(enrich.results,"ranked_data")
  }
  out
}


#' @export
#' @rdname lsea
plot_class_enrichment <- function(de.results, significant.sets,
  measure = "logFC") {
  .Deprecated("plot_enrichment")
  plot_enrichment(de.results, significant.sets, measure=measure)
}

#' @describeIn lsea is usually used to look at log2 fold change
#' distribution of lipids in each class, chain length or unsaturation,
#' marking significantly enriched sets. It can also be used to plot `P.Value`
#' or `adj.P.Val`.
#'
#' @param significant.sets List of significantly changed lipid sets
#'   (output of [significant_lipidsets()]).
#' @param measure Which measure to plot the distribution of: logFC, P.Value,
#'   adj.P.Val. Default is `logFC`.
#' @param annotation Which lipid set collection to plot.
#'
#' @return `plot_enrichment` returns a ggplot object.
#' @importFrom forcats fct_recode
#' @export
#' @examples
#' plot_enrichment(de_results, sig_lipidsets, annotation="class")
#' plot_enrichment(de_results, sig_lipidsets, annotation="length")
#' @param db_convention Use shorthand counts (default) or chain C=C including
#' vinyl bonds. Unknown counts are omitted from unsaturation groups.
#' @param stratify_linkage Split Class by linkage. Length and unsaturation sets
#' remain pooled. Stratified trends are faceted by class and linkage.
plot_enrichment <- function(de.results, significant.sets,
  annotation=c("class", "length", "unsat", "Category", "Main_class", "Subclass"), measure = "logFC",
  db_convention=c("shorthand","chain_cc"), stratify_linkage=FALSE) {
  if (measure=="Adj.P.Val") measure <- "adj.P.Val"
  saved <- attr(significant.sets,"ranked_data")
  if(!is.null(saved)) {
    if((!missing(db_convention) && match.arg(db_convention)!=attr(significant.sets,"db_convention")) ||
       (!missing(stratify_linkage) && stratify_linkage!=attr(significant.sets,"stratify_linkage")))
      stop("Plot options disagree with enrichment")
    db_convention <- attr(significant.sets,"db_convention")
    if(!measure %in% names(saved)) stop("Plot the measure used for ranking")
    keys <- c("contrast","Molecule",measure)
    supplied <- as.data.frame(de.results)
    if("istd" %in% names(supplied)) supplied <- supplied[!supplied$istd,,drop=FALSE]
    if(!all(keys %in% names(supplied)) || nrow(supplied)!=nrow(saved) ||
       nrow(merge(supplied[keys],saved[keys],by=keys))!=nrow(saved))
      stop("Supply the ranked_data from the same enrichment result")
    de.results <- saved
  } else {
    db_convention <- match.arg(db_convention)
    de.results <- .composition_view(de.results,db_convention,stratify_linkage)
  }
  annotation <- match.arg(annotation)
  collection <- c(class="Class", length="total_cl", unsat="total_cs",Category="Category",Main_class="Main_class",Subclass="Subclass")[[annotation]]
  x_label <- c(class="Lipid Class", length="Total Chain Length", unsat="Total Chain Unsaturation",Category="Category",Main_class="Main class",Subclass="Subclass")[[annotation]]
  if(annotation=="unsat") {
    x_label <- .db_label(db_convention)
    de.results <- de.results[!is.na(de.results$total_cs),,drop=FALSE]
  }
  if(annotation %in% .lm_names) {
    de.results <- .with_lm(de.results)
    de.results <- de.results[!is.na(de.results[[collection]]),,drop=FALSE]
    if(!nrow(de.results)) stop("No assigned labels for this level")
  }
  within <- isTRUE(attr(significant.sets,"within_class"))
  if(within) {
    if (!annotation %in% c("length","unsat")) stop("Choose length or unsat for within-class enrichment")
    de.results <- de.results[!is.na(de.results[[collection]]),,drop=FALSE]
    de.results[[collection]] <- paste(de.results$Class,de.results[[collection]],sep=":")
    x_label <- paste("Class /",x_label)
  }
  prefix = paste0("^", collection, "_")

  significant.sets <- lapply(
    significant.sets,
    function(c) sub(prefix, "", c[grep(prefix, c)])
  )
  de_results <- de.results %>% group_by(contrast) %>%
    mutate(Significant = factor(
      as.character(!!sym(collection)) %in% significant.sets[[ as.character(contrast[[1]]) ]],
      levels = c(TRUE, FALSE)
    )) %>%
    mutate(Enrichment = fct_recode(
      Significant, "Significant"="TRUE", "Not significant"="FALSE")
    ) %>%
    ungroup() %>%
    mutate(
      collection = as.character(!!sym(collection)),
      measure = !!sym(measure),
    )

  if(!within && annotation %in% c("length","unsat")) {
    key <- sort(unique(as.numeric(de_results$collection)))
    de_results$collection <- factor(de_results$collection,levels=as.character(key))
  }
  if(.publication()) {
    p <- ggplot(de_results,aes(collection,measure,colour=Enrichment)) +
      geom_hline(yintercept=0,linetype="dashed",colour="#71767C",linewidth=.34) +
      geom_boxplot(fill="white",linewidth=.49,width=.69,outlier.size=1.05) +
      facet_wrap(~contrast,scales="free_x") +
      scale_colour_manual(values=c("Significant"=.style()$high,"Not significant"=.style()$neutral),drop=FALSE) +
      labs(x=NULL,y=switch(measure,logFC="log2 fold change",P.Value="P value",adj.P.Val="Adjusted P",measure))
    p <- p + labs(colour=NULL)
    if(annotation %in% .lm_names) p <- p + coord_flip()
    return(.as_plot(.paper(p,!annotation %in% .lm_names)))
  }
  p <- ggplot(de_results, aes(collection, measure, color = Enrichment)) +
    geom_boxplot(linewidth=.48,width=.65,outlier.size=1.1) + geom_hline(yintercept = 0, lty = 2,linewidth=.3,colour="#81919B") +
    facet_wrap(~contrast, scales = "free_x") +
    scale_color_manual(values = c(`Not significant`="#71818E", `Significant`=.style()$high), drop=FALSE) +
    labs(x=x_label, y=switch(measure,logFC="log2 fold change",P.Value="P value",adj.P.Val="Adjusted P",measure)) +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5))

  if(annotation %in% .lm_names)
    return(.display_plot(p + coord_flip() + labs(colour=NULL) +
      theme(axis.text.x=element_text(angle=0)), "Lipid set enrichment", "hierarchy"))
  .display_plot(p + labs(colour=NULL), "Lipid set enrichment", "set")
}

#' Generate lipid sets from lipid molecule names
#'
#' @param molecules Lipid names or an annotated table.
#' @param within_class Create length and unsaturation sets within classes.
#'   Sets covering the entire class are excluded.
#' @param collections Set families as described in [lsea()].
#' @param min_size Minimum number of molecules in a set to be included
#'   in enrichment. Use one integer or a named vector by selected collection.
#'
#' @return List of lipid sets
#' @export
#' @importFrom tidyr gather unite
#' @examples
#' data(data_normalized)
#' molecules <- rowData(data_normalized)$Molecule
#' gen_lipidsets(molecules)
#' @param db_convention Use shorthand counts (default) or chain C=C including
#' vinyl bonds. Unknown counts are omitted from unsaturation groups.
#' @param stratify_linkage Split Class by linkage. Length and unsaturation sets
#' remain pooled. Stratified trends are faceted by class and linkage.
gen_lipidsets <- function(molecules, min_size=2, collections=c("Class","total_cl","total_cs"),
  db_convention=c("shorthand","chain_cc"), stratify_linkage=FALSE,within_class=FALSE) {
  db_convention <- match.arg(db_convention)
  .flag(within_class)
  if(within_class && missing(collections)) collections <- c("total_cl","total_cs")
  collections <- .collections(collections)
  limits <- .set_limits(min_size,collections,within_class)
  if (is.data.frame(molecules) &&
    all(c( "Molecule", "Class", "total_cl", "total_cs") %in% colnames(molecules))
    ) {
    df <- molecules
  } else {
    df <- annotate_lipids(molecules)
  }
  if (!'istd' %in% names(df)) stop('Missing istd column')
  if (!is.logical(df$istd) || anyNA(df$istd)) stop("Invalid standard flags")
  if(any(collections %in% .lm_names)) df <- .with_lm(df)
  df <- .composition_view(df,db_convention,stratify_linkage)
  ann <- unique(as.data.frame(df)[unique(c("Molecule","Class","total_cl","total_cs","istd",collections))])
  if (anyDuplicated(ann$Molecule)) stop("Conflicting molecule annotations across rows")
  if ("status" %in% names(df) && any(!df$istd & !df$status %in% "parsed"))
    warning("Review incomplete annotations before interpreting lipid sets")
  clean_df <- ann[!ann$istd,,drop=FALSE]
  if(within_class && (anyNA(clean_df$Class) || any(!nzchar(trimws(clean_df$Class)))))
    stop("Resolve missing classes before within-class enrichment")
  sets <- list()
  for (field in collections) {
    v <- as.character(clean_df[[field]])
    ok <- !is.na(v) & nzchar(trimws(v))
    if (!any(ok)) next
    if(within_class) v[ok] <- paste(clean_df$Class[ok],v[ok],sep=":")
    members <- split(as.character(clean_df$Molecule[ok]),paste0(field,"_",v[ok]))
    if(within_class) {
      sizes <- table(clean_df$Class)
      members <- Filter(function(p) {
        cls <- as.character(clean_df$Class[match(p[1],clean_df$Molecule)])
        length(p)<sizes[[cls]]
      },members)
    }
    sets <- c(sets,members[lengths(members)>=limits[[field]]])
  }
  if(length(sets)) sets <- sets[order(names(sets))]
  lens <- lengths(sets) == length(unique(clean_df$Molecule))
  if (any(lens)) {
    warning(
      'These sets contained all molecules, and were excluded: ',
      paste(names(sets[lens]), collapse = ", ")
    )
    sets <- sets[!lens]
  }
  sets
}

# colnames used internally in gen.lipidset
utils::globalVariables(c("collection", "value", "set"))

# colnames output by fgsea
utils::globalVariables(c("padj", "size", "pathway", "Significant", "Enrichment"))
