#' Differential analysis of lipids between sample groups
#'
#' `de_analysis` and `de_design` perform differential analysis of measured
#' lipids that are associated with a sample group (annotation). `de_analysis`
#' accepts a list of contrasts, while `de_design` allows users to define a
#' design matrix, useful for complex experimental designs or for adjusting
#' possible confounding variables.
#'
#' @param data LipidomicsExperiment object,
#'   should be normalized and log2 transformed.
#' @param ... Expressions, or character strings which can be parsed to
#'   expressions, specifying contrasts. These are passed to
#'   `limma::makeContrasts`.
#' @param measure Which measure to use as intensity, usually Area (default).
#' @param exclude_istd Exclude internal standards before fitting and adjustment.
#' @param trend Allow the empirical Bayes prior variance to vary with intensity.
#' @param robust Robust empirical Bayes moderation. Requires statmod.
#' @param keep_model Retain sample-level log intensities and contrasts for
#'   CAMERA and FRY. Disabled by default. Do not share this attribute inadvertently.
#' @param group_col Name of the column containing sample groups. If not
#'   provided, defaults to first sample annotation column.
#'
#' @importFrom forcats fct_drop
#' @importFrom rlang quos
#' @importFrom stats model.matrix setNames
#' @return TopTable as returned by limma package
#' @export
#'
#' @examples
#' # type ?normalize_pqn to see how to normalize and log2-transform your data
#' data(data_normalized)
#'
#' # Specifying contrasts
#' de_results <- de_analysis(
#'   data_normalized,
#'   HighFat_water - NormalDiet_water,
#'   measure = "Area"
#' )
de_analysis <- function(data, ..., measure = "Area", group_col = NULL,
                        exclude_istd=TRUE, trend=FALSE, robust=FALSE, keep_model=FALSE) {
  if (is.null(group_col)) {
    if (ncol(colData(data)) > 0) {
      group_col <- names(colData(data))[[1]]
    } else {
      stop("Please add clinical data or specify a group column")
    }
  }

  expressions <- .contrast_text(substitute(list(...)))
  symbols <- unique(unlist(lapply(expressions,function(x) all.vars(rlang::parse_expr(x)))))
  if (length(symbols) == 0) {
    stop("No contrasts provided")
  }
  
  if (!is.character(group_col) || length(group_col)!=1 || !group_col %in% names(colData(data)))
    stop("Unknown sample group column")
  group <- colData(data)[[group_col]]
  if (!all(symbols %in% as.character(group))) {
    stop(
      "These contrast variables are not present in ", group_col, " column: ",
      paste(symbols[!symbols %in% as.character(group)], collapse=", ")
    )
  }
  omitted <- colnames(data)[!group %in% symbols]
  .report_samples(omitted)
  data <- data[, group %in% symbols]

  group <- fct_drop(colData(data)[[group_col]])
  design <- model.matrix(~ 0 + group)
  colnames(design) <- sub("^group", "", colnames(design))
  rownames(design) <- colnames(data)
  result <- de_design(data, design, ..., measure=measure, exclude_istd=exclude_istd,
                      trend=trend, robust=robust, keep_model=keep_model)
  attr(result,"excluded_samples") <- omitted
  result
}

#' @param design Design matrix generated from [model.matrix()],
#'   or a design formula.
#' @param coef Column number or column name specifying which coefficient of
#'   the linear model is of interest.
#'
#' @importFrom rlang is_formula
#' @importFrom limma topTable lmFit makeContrasts contrasts.fit eBayes
#' @export
#' @rdname de_analysis
#' @examples
#' # Using formula
#' de_results_formula <- de_design(
#'   data = data_normalized,
#'   design = ~group,
#'   coef = "groupHighFat_water",
#'   measure = "Area"
#' )
#'
#' # Using design matrix
#' design <- model.matrix(~group, data = colData(data_normalized))
#' de_results_design <- de_design(
#'   data = data_normalized,
#'   design = design,
#'   coef = "groupHighFat_water",
#'   measure = "Area"
#' )
de_design <- function(data, design, ..., coef = NULL, measure = "Area",
                        exclude_istd=TRUE, trend=FALSE, robust=FALSE, keep_model=FALSE) {
  .ready(data,measure)
  if (!is_logged(data,measure)) stop("Differential analysis requires log2 intensities")
  if (!is_normalized(data,measure)) warning("Input not marked as normalized")
  if (!is_summarized(data)) stop("Resolve transitions before differential analysis")
  .ids(rownames(data),"feature")
  .ids(colnames(data),"sample")
  for (option in list(exclude_istd,trend,robust,keep_model)) .flag(option)
  if (robust && !requireNamespace("statmod",quietly=TRUE))
    stop("Install statmod to use robust empirical Bayes moderation")
  standards <- rowData(data)$istd
  if (!is.logical(standards) || length(standards)!=nrow(data) || anyNA(standards))
    stop("Provide a complete logical istd flag for every feature")
  excluded <- rownames(data)[standards & exclude_istd]
  if (length(excluded)) {
    if (all(standards)) stop("No analytes remain after excluding internal standards")
    message("Excluded ",length(excluded)," internal standards before fitting")
    data <- data[!standards,]
  }
  samples <- colnames(data)
  if (is_formula(design)) {
    design <- model.matrix(design, data = colData(data))
    if (!identical(colnames(data), rownames(design))) {
      warning(
        'These samples are not present in the design matrix: ',
        paste(colnames(data) [!colnames(data) %in% rownames(design)], collapse = ", "),
        '. Possibly because the grouping columns have missing values.'
      )
      data <- data[, rownames(design)]
    }
  }
  if (!is.matrix(design)) {
    stop("design should be a matrix or formula")
  }
  .ids(colnames(design),"design coefficient")
  if (!identical(rownames(design),colnames(data))) stop("Design sample IDs or order differ")
  if (!is.numeric(design) || any(!is.finite(design)) || nrow(design)<=ncol(design))
    stop("A finite numeric design with residual degrees of freedom is required")
  if (any(is.infinite(assay(data,measure)))) stop("Infinite intensities")
  if (!limma::is.fullrank(design)) {
    stop("Tested variables are redundant (Design matrix is not full rank).")
  }

  intensities <- assay(data,measure)
  vfit <- lmFit(intensities, design)
  contr.matrix <- NULL

  if (is.null(coef)) {
    if (length(quos(...)) == 0) {
      if (colnames(design)[1]!="(Intercept)" || ncol(design)<2 ||
          !all(design[,1]==1)) stop("Specify contrasts or coefficients for this design")
      warning(
        "No contrasts or coefficients are provided. ",
        "ANOVA-style analysis will be performed using all group."
      )
      # Exclude the first column (intercept)
      coef <- list("ANOVA" = seq(2, ncol(design)))
    } else {
      contr.matrix <- limma::makeContrasts(
        contrasts=.contrast_text(substitute(list(...))), levels=colnames(design))
      vfit <- limma::contrasts.fit(vfit, contrasts = contr.matrix)
      coef <- setNames(seq_len(ncol(contr.matrix)), colnames(contr.matrix))
    }
  } else {
    if (length(quos(...))) stop("Choose either coef or contrasts")
    if (is.numeric(coef)) {
      if (anyNA(coef) || any(!coef %in% seq_len(ncol(design)))) stop("Invalid coefficient index")
      coef <- colnames(design)[coef]
    }
    .ids(coef,"coefficient")
    if (!all(coef %in% colnames(design))) {
      stop(
        "One or more coefficients is not in the design matrix.",
        " Allowed values are ", colnames(design)
      )
    }
    names(coef) <- coef
    contr.matrix <- diag(ncol(design))
    dimnames(contr.matrix) <- list(colnames(design),colnames(design))
    contr.matrix <- contr.matrix[,coef,drop=FALSE]
  }

  efit <- eBayes(vfit,trend=trend,robust=robust)
  dimname_x <- metadata(data)$dimnames[[1]]

  top <- lapply(
    coef, function(x)
      topTable(efit, number = Inf, coef = x) %>% rownames_to_column(dimname_x)
  ) %>%
    bind_rows(.id = "contrast")

  top <- to_df(data, dim = "row") %>%
    select(
      one_of("Molecule", "Class", "total_cl", "total_cs", "istd", dimname_x),
      dplyr::any_of(c(.composition_fields,.name_fields,"subclass","resolution","status","possible_overlap","adduct","linkage"))
    ) %>%
    .left_join_silent(top)
  if (nrow(top)!=nrow(data)*length(coef) || anyNA(top$contrast) ||
      anyNA(top$P.Value)) stop("Missing or unestimable differential results. Check missingness by group.")
  top <- .with_lm(top)
  attr(top,"design") <- design
  attr(top, 'measure') <- measure
  attr(top,"excluded_samples") <- setdiff(samples,colnames(data))
  attr(top,"fit_settings") <- list(exclude_istd=exclude_istd,excluded_standards=excluded,
                                    robust=robust,trend=trend)
  if (keep_model && !is.null(contr.matrix)) {
    attr(top,"set_model") <- list(x=intensities, design=design, contrasts=contr.matrix,
      id=dimname_x, molecules=as.character(rowData(data)$Molecule))
  }
  return(top)
}

#' @describeIn de_analysis gets a list of significantly changed lipids for
#' each contrast.
#'
#' @param de.results Output of [de_analysis()].
#' @param p.cutoff Upper bound (exclusive) on adjusted p values, greater than 0 and at most 1. Default is `0.05`.
#' @param logFC.cutoff Nonnegative lower bound (exclusive) on absolute log2 fold change.  Default is `1`.
#'   Ignored in multi-group (ANOVA-style) comparisons.
#'
#' @return `significant_molecules` returns a list by contrast with names of
#'   significantly differentially changed lipids.
#' @export
#'
#' @examples
#' significant_molecules(de_results)
significant_molecules <- function(de.results, p.cutoff = 0.05,
                                  logFC.cutoff = 1) {
  if (!"logFC" %in% colnames(de.results)) {
    message(
      "de.results contains ANOVA-style comparison.",
      " LogFC cutoff will be ignored"
    )
    ret <- de.results %>%
      filter(adj.P.Val < p.cutoff) %>%
      (function(x) split(x$Molecule, x$contrast))
    return(ret)
  }

  de.results %>%
    filter(adj.P.Val < p.cutoff, abs(logFC) > logFC.cutoff) %>%
    (function(x) split(x$Molecule, x$contrast))
}

#' @describeIn de_analysis plots a volcano chart for differential analysis
#' results.
#'
#' @param show.labels Whether labels should be displayed for
#'   significant lipids.  Default is `TRUE`.
#' @param highlight One or more classes, e.g. TG or SM. Other features remain
#' grey. Open and filled points distinguish threshold status. Requires logFC
#' and color_by = "direction". See also [volcano_summary()].
#' @param color_by Use direction relative to both thresholds, Class or a full LIPID MAPS name.
#' @param top.labels Maximum labels per direction and contrast, sorted by
#' adjusted p value and absolute effect. Use Inf for all selected features.
#'
#' @return `plot_results_volcano` returns a ggplot object.
#' @export
#' @examples
#' plot_results_volcano(de_results, show.labels = FALSE,
#'     logFC.cutoff = 0.5)
plot_results_volcano <- function(de.results, show.labels = TRUE,
                                 logFC.cutoff = 1, p.cutoff = 0.05,
                                 color_by=c("direction","Class","Category","Main_class","Subclass"),top.labels=3,
                                 highlight=NULL) {
  paper <- .publication()
  .flag(show.labels)
  if (!is.numeric(p.cutoff) || length(p.cutoff)!=1L || !is.finite(p.cutoff) ||
      p.cutoff<=0 || p.cutoff>1) stop("p.cutoff must be in (0, 1]")
  if ("logFC" %in% names(de.results) &&
      (!is.numeric(logFC.cutoff) || length(logFC.cutoff)!=1L ||
       !is.finite(logFC.cutoff) || logFC.cutoff<0))
    stop("logFC.cutoff must be a finite nonnegative number")
  color_by <- match.arg(color_by)
  if(!is.numeric(top.labels)||length(top.labels)!=1||is.na(top.labels)||top.labels<0||
     top.labels!=floor(top.labels)) stop("Invalid top.labels")
  d <- as.data.frame(de.results)
  has <- "logFC" %in% names(d)
  if(any(!is.finite(d$adj.P.Val)) || any(d$adj.P.Val<0 | d$adj.P.Val>1))
    stop("Check adjusted probabilities")
  d$.prob <- d$adj.P.Val
  if(any(d$.prob==0)) {
    warning("Zero adjusted probabilities capped for display only.")
    d$.prob[d$.prob==0] <- min(c(d$.prob[d$.prob>0],max(.Machine$double.xmin,p.cutoff/10)))
    if(all(d$adj.P.Val==0)) d$.prob <- .Machine$double.xmin
  }
  d$.effect <- if(has) d$logFC else d$AveExpr
  if(any(!is.finite(d$.effect))) stop("Non-finite volcano coordinates")
  sig <- d$adj.P.Val<p.cutoff
  if(has) sig <- sig & abs(d$logFC)>logFC.cutoff
  d$.group <- if(has) ifelse(sig,ifelse(d$logFC>0,"Higher","Lower"),"Outside criteria") else
    ifelse(sig,"Selected","Outside criteria")
  if(color_by %in% .lm_names) d <- .with_lm(d)
  st <- .style()
  p <- ggplot(d,aes(.effect,-log10(.prob),label=Molecule))
  if(!is.null(highlight)) {
    if(!has || color_by!="direction") stop("Highlight requires logFC and color_by = direction")
    h <- .focus_check(d,highlight)
    p <- .focus_points(p,d,h,sig)
  } else if(color_by!="direction") {
    p <- .series(p + geom_point(aes(colour=!!sym(color_by)),size=2.1,alpha=.87),color_by,"colour")
  } else {
    pal <- if(has) c(Lower=st$low,"Outside criteria"=st$neutral,Higher=st$high) else
      c("Outside criteria"=st$neutral,Selected=st$high)
    if(paper) p$data <- d[order(sig),,drop=FALSE]
    key <- names(pal)
    leg <- if(length(unique(d$contrast))==1L) paste0(key," (",as.integer(table(factor(d$.group,key))),")") else key
    p <- p + geom_point(aes(fill=.group),shape=21,colour="white",stroke=if(paper).12 else .24,size=if(paper)2.25 else 2.5,alpha=if(paper)1 else .93) +
      scale_fill_manual(values=pal,limits=key,labels=leg,name=NULL,drop=FALSE)
  }
  if(has) p <- p + geom_vline(xintercept=unique(c(-logFC.cutoff,logFC.cutoff)),linetype="22",colour="#748795",linewidth=.35)
  else message("ANOVA: average expression replaces logFC.")
  p <- p + geom_hline(yintercept=-log10(p.cutoff),linetype="22",colour="#748795",linewidth=.35) +
    facet_wrap(~contrast) + scale_y_continuous(expand=expansion(mult=c(.02,.22))) +
    scale_x_continuous(expand=expansion(mult=.14)) +
    labs(x=if(has) "log2 fold change" else "Average expression",y="-log10 adjusted P",
       caption=paste0(if(has) sprintf("Absolute log2 fold change > %g     |     ",logFC.cutoff) else "",
          sprintf("Adjusted P < %g",p.cutoff)))
  if(show.labels) {
    ii <- if(is.null(highlight)) which(sig) else which(sig & .focus_classes(d$Class) %in% h)
    if(length(ii)) {
      groups <- split(ii,interaction(d$contrast[ii],d$.group[ii],drop=TRUE))
      ii <- sort(unlist(lapply(groups,function(j) {
        o <- order(d$adj.P.Val[j],-abs(d$.effect[j]),as.character(d$Molecule[j]))
        j[utils::head(o,min(length(j),top.labels))]
      })))
    }
    lab <- d[ii,,drop=FALSE]
    if(nrow(lab) && !.myDataEnv$interactive) {
      key <- paste(lab$contrast,sprintf("%.17g/%.17g",lab$.effect,lab$.prob))
      lab$Molecule <- stats::ave(as.character(lab$Molecule),key,FUN=function(v) paste(unique(v),collapse="\n"))
      lab <- lab[!duplicated(key),,drop=FALSE]
    }
    if(!.myDataEnv$interactive && requireNamespace("ggrepel",quietly=TRUE))
      p <- p + (if(paper) ggrepel::geom_label_repel else ggrepel::geom_text_repel)(data=lab,seed=42,max.overlaps=Inf,
        family=st$font,box.padding=.52,point.padding=.36,
        nudge_y=max(-log10(d$.prob))*.095,colour="#1C3445",size=st$size*.29,
        segment.color="#687F8B",segment.size=.28,show.legend=FALSE)
    else p <- p + geom_text(data=lab,vjust=-.55,size=st$size*.28,show.legend=FALSE)
  }
  if(!is.null(highlight)){
    tab <- volcano_summary(d,highlight,logFC.cutoff,p.cutoff)
    if(nrow(tab)<=4) {
      desc <- sprintf("%s%s   n = %d    median log2 FC %+.2f    lower %d    higher %d",
        if(length(unique(d$contrast))>1)paste0(tab$contrast,"   /   ") else "",
        tab$Class,tab$n,tab$median_logFC,tab$lower,tab$higher)
      p <- p + labs(caption=paste(c(desc,p$labels$caption),collapse="\n"))
    }
  }
  if(paper) return(.as_plot(.paper(p)))
  .display_plot(p,if(has) "Differential lipid abundance" else "Omnibus differential test")
}

# colnames used in topTable
utils::globalVariables(c("AveExpr", "logFC", "Average Intensity", "P.Value", "adj.P.Val", "contrast"))

utils::globalVariables(c(".prob",".effect",".group"))
