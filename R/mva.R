# colnames used internally in top.lipids
utils::globalVariables(c("molrank"))


#' Perform multivariate analyses to investigate sample clustering
#'
#' `mva` performs multivariate analysis using several possible methods.
#' The available methods are PCA, PCoA, PLS-DA, OPLS and OPLS-DA. The OPLS method
#' requires a numeric y-variable, whilst OPLS-DA requires two groups for
#' comparison. By default, for OPLS and OPLS-DA the number of predictive and
#' orthogonal components are set to 1.
#' The default blank filter uses sample metadata.
#' For out-of-fold validation of supervised predictions starting from raw
#' data, use [validate_mva()]. The metrics here are internal to the fitted model.
#' Missing data are imputed using average lipid intensity across selected samples.
#'
#' @param data LipidomicsExperiment object.
#' @param measure Which measure to use as intensity, usually Area (default).
#'   The measure should be already summarized and normalized.
#' @param method Either PCA, PCoA, PLS-DA, OPLS or OPLS-DA.  Default is `PCA`.
#' @param group_col Sample annotation to use as grouping column. If not
#'   provided, the first annotation is used if present. A supervised
#'   response vector must follow sample order, including any names.
#'   OPLS and OPLS-DA require at least one orthogonal component.
#' @param groups A numeric grouping (OPLS) or two groups to be used for
#'   supervised analysis (OPLS-DA). For PLS-DA specify two or more groups,
#'   or leave NULL to use every retained group. Exclude QC samples explicitly.
#'   PLS-DA defaults to predI=2 and requires orthoI=0. One component supports
#'   VIP but needs a second component for a two-dimensional score or loading plot.
#'   Imputation precedes validation. Diagnostics are exploratory.
#' @param exclude Default "blank" excludes only samples labelled blank (case insensitive).
#'   Use the first nonempty value per sample in sample_type, type, then group
#'   in colData. Low total signal alone triggers a warning. Use NULL to keep
#'   all samples, or supply sample IDs or a complete logical mask in sample order.
#'   Use a mask to target a sample named blank.
#' @param ... Extra arguments to be passed to [ropls::opls()] for ropls models,
#'   ignored in other methods.
#'
#' @return Multivariate analysis results in `mvaresults` object.
#'   The object contains the following:\itemize{
#'     \item preprocessing    Excluded samples and standards, missing values and input scale
#'     \item scores    Sample scores
#'     \item loadings   Feature or component loadings (not for PCoA)
#'     \item method   Multivariate method that was used
#'     \item row_data   Lipid molecule annotations
#'     \item col_data   Sample annotations
#'     \item metrics   Model summary table from ropls (except PCoA)
#'     \item original_object   Attribute with original output returned by
#'         corresponding analysis methods
#'   }
#'
#' @importFrom stats cmdscale prcomp
#' @importFrom ropls opls
#' @importFrom forcats fct_drop
#'
#' @export
mva <- function(data, measure = "Area",
                method = c("PCA", "PCoA", "OPLS", "OPLS-DA", "PLS-DA"),
                group_col = NULL, groups = NULL, ..., exclude="blank") {
  stopifnot(inherits(data, "LipidomicsExperiment"))
  validObject(data)
  method <- match.arg(method)
  .ready(data,measure)
  .ids(rownames(data),"feature")
  if (any(is.nan(assay(data,measure)))) stop("Resolve NaN before multivariate analysis")
  .ids(colnames(data),"sample")
  standards <- rowData(data)$istd
  if(!is.logical(standards)||anyNA(standards)) stop("Check rowData istd flags")
  omit <- .sample_exclusions(data,measure,exclude)
  data_f <- data[!standards,!omit]
  if(!is_logged(data,measure) || !is_normalized(data,measure))
    message("Check input scale for ",method,". Logged: ",is_logged(data,measure),
            ". Normalized: ",is_normalized(data,measure),". No automatic transformation.")
  if (is.null(group_col)) {
    if (ncol(colData(data)) > 0) {
      group_col <- names(colData(data))[[1]]
    } else {
      group_col <- NULL
    }
  }
  if (method %in% c("OPLS","OPLS-DA","PLS-DA")) {
    if (length(group_col)>1) {
      if (length(group_col)!=ncol(data)) stop("Response length mismatch")
      if (!is.null(names(group_col)) && !identical(names(group_col),colnames(data)))
        stop("Response sample IDs or order differ")
      group_col <- group_col[match(colnames(data_f),colnames(data))]
    }
    group_vector <- get_group_vector_opls(data_f, group_col, groups, method)
    if (!is.null(groups)) {
      keep <- group_vector %in% groups
      data_f <- data_f[,keep]
      group_vector <- group_vector[keep]
    }
    if (length(group_col)>1) {
      key <- make.unique(c(names(colData(data_f)), "Response"))
      group_col <- key[length(key)]
      data_f[[group_col]] <- group_vector
    }
    if (length(group_vector)!=ncol(data_f) || anyNA(group_vector)) stop("Invalid response")
    if (method %in% c("OPLS-DA","PLS-DA")) {
      if(any(!nzchar(trimws(as.character(group_vector))))) stop("Empty group labels")
      group_vector <- factor(group_vector)
      if (nlevels(group_vector)<2 || min(table(group_vector))<2 ||
          (method=="OPLS-DA" && nlevels(group_vector)!=2)) stop("Need replicated groups (exactly two for OPLS-DA)")
      data_f[[group_col]] <- group_vector
    } else if (!all(is.finite(group_vector)) || !is.finite(sd(group_vector)) || sd(group_vector)==0)
      stop("Invalid continuous response")
  }
  raw <- assay(data_f,measure)
  if(ncol(raw)<3) stop("Need at least three retained samples. Found ",ncol(raw))
  if(nrow(raw)<2) stop("Need at least two retained features. Found ",nrow(raw))
  if(any(is.infinite(raw))) stop("Resolve infinite measurements before mva()")
  if(any(rowSums(!is.na(raw))==0)) stop("Entirely missing features: ",
    paste(rownames(raw)[rowSums(!is.na(raw))==0],collapse=", "))
  if(any(colSums(!is.na(raw))==0)) stop("Entirely missing sample. Check the selected samples.")
  preprocessing <- list(excluded_samples=setdiff(colnames(data),colnames(data_f)),
    excluded_by_filter=colnames(data)[omit],
    excluded_by_group=setdiff(colnames(data)[!omit],colnames(data_f)),
    excluded_standards=rownames(data)[standards],imputed=sum(is.na(raw)),
    imputed_positions=which(is.na(raw),arr.ind=TRUE),measure=measure,
    logged=is_logged(data,measure),normalized=is_normalized(data,measure))
  .report_samples(preprocessing$excluded_samples)
  message("Excluded ",sum(standards)," internal standards. Row-mean imputation: ",
          preprocessing$imputed," values.")
  d <- t(.replace_na_rowmean(raw))
  if (method == "PCoA") {
    return(structure(list(
      scores = cmdscale(dist(d)),
      method = "PCoA", preprocessing=preprocessing,
      row_data = rowData(data_f),
      col_data = colData(data_f),
      group_col = group_col
    ),
    class = c("mvaResults", "pcoa")
    ))
  }

  if (method == "PCA") {
    object <- run_pca(d, ...)
    scores <- as.data.frame(object@scoreMN)
    loadings <- as.data.frame(object@loadingMN)
    class_name <- "pca"
  } else if(method=="PLS-DA") {
    object <- .run_plsda(d,y=group_vector,...)
    scores <- as.data.frame(object@scoreMN)
    loadings <- as.data.frame(object@loadingMN)
    class_name <- "plsda"
  } else {
    object <- run_opls(d, y = group_vector, ...)
    scores <- data.frame(p1=object@scoreMN[, 1], o1=object@orthoScoreMN[, 1])
    loadings <- data.frame(p1=object@loadingMN[, 1], o1=object@orthoLoadingMN[, 1])
    class_name <- "opls"
  }

  if(method %in% c("OPLS-DA","PLS-DA") && !identical(rownames(scores),colnames(data_f)))
    stop("Unexpected sample order or unsupported training subset")
  return(structure(list(
    scores = scores,
    loadings = loadings,
    summary = object@modelDF,
    metrics = object@summaryDF, preprocessing=preprocessing,
    method = method,
    row_data = rowData(data_f),
    col_data = colData(data_f),
    group_col = group_col
  ),
  class = c("mvaResults", class_name),
  original_object = object
  ))
}

get_group_vector_opls <- function(data_f, group_col, groups, method) {
  # method either "OPLS" or "OPLS-DA"
  if (is.null(group_col)) {
    stop("Please add clinical data or specify a group column")
  }

  if (length(group_col) == 1) {
    # group_col is the name of the grouping column
    group_vector <- colData(data_f)[[group_col]]
  } else {
    # group_col is a vector with grouping
    group_vector <- group_col
  }

  if (is.null(group_vector)) stop("Unknown grouping column")
  if (method %in% c("OPLS-DA","PLS-DA") && !is.null(groups) &&
      (anyNA(groups) || anyDuplicated(groups) || length(groups)<2 ||
       !all(groups %in% group_vector) || (method=="OPLS-DA" && length(groups)!=2)))
    stop("Invalid groups for ",method)
  if (method=="PLS-DA") return(group_vector)
  if (method == "OPLS-DA") {
    # group_vector should either have 2 values,
    # or a subset should be provided in groups
    if (length(unique(group_vector)) != 2) {
      if (length(unique(groups)) != 2) {
        stop("Please provide 2 groups for comparison in OPLS-DA")
      }
      # all groups in the subset should be present in the vector
      if (!all(groups %in% group_vector)) {
        stop("Provided groups are not in the grouping column.")
      }
    }
  } else {
    # This is OPLS
    # group_vector should be numeric
    if (!is.numeric(group_vector)) {
      stop("Please provide a numeric y-variable for comparison in OPLS")
    }
    # if group subset is provided, it should be numeric,
    # and values should be present in group_vector
    if (!is.null(groups)) {
      if (!is.numeric(groups)) {
        stop(
          "Please provide a numeric groups variable for comparison in OPLS"
        )
      }
    }
    if (!all(groups %in% group_vector)) {
      stop("Provided groups are not in the grouping column.")
    }
  }
  group_vector
}

run_opls <- function(data, y,
  predI = 1, orthoI = 1,
  scaleC = "standard", crossvalI=min(nrow(data),7),
  fig.pdfC = 'none', info.txtC='none', ...) {
  if (length(orthoI)!=1L || !is.numeric(orthoI) || !is.finite(orthoI) ||
      orthoI < 1 || orthoI != floor(orthoI))
    stop("OPLS requires a positive integer orthoI")
  opls(
    data,
    y = y,
    predI = predI, orthoI = orthoI,
    scaleC = scaleC,
    fig.pdfC = fig.pdfC,
    crossvalI=crossvalI,
    info.txtC=info.txtC, ...
  )
}

run_pca <- function(data,
  predI = NA,
  scaleC = "standard", crossvalI=min(nrow(data),7),
  fig.pdfC = 'none', info.txtC='none', ...) {
  opls(
    data,
    predI = if (is.na(predI)) min(dim(data)) else predI,
    scaleC = scaleC,
    fig.pdfC = fig.pdfC,
    info.txtC=info.txtC,
    crossvalI=crossvalI, ...
  )
}

#' @importFrom stats var qf median dist
plot_ropls_results <- function(mvaresults, components,
  color_by, ellipse = TRUE, hotelling = TRUE, paper=FALSE, metrics=FALSE) {
  ret <- .get_mds_matrix(mvaresults, components, color_by)
  d <- ret$mds_matrix
  color_by <- ret$color_by

  N <- nrow(d)
  pscores <- d[, 2]
  oscores <- d[, 3]

  hotFisN <- (N - 1) * 2 * (N^2 - 1) / (N^2 * (N - 2)) * qf(0.95, 2, N - 2)


  p <- ggplot(d, aes(
    !!sym(names(d)[2]), !!sym(names(d)[3]),
    label = Sample, color = !!sym(color_by)
  ))

  if (ellipse) {
    p <- p + stat_ellipse(
      geom = "polygon", alpha = if(paper) .21 else .13, linetype = "blank",
      aes(!!sym(names(d)[2]), !!sym(names(d)[3]), fill=!!sym(color_by), color=!!sym(color_by)),
      inherit.aes=FALSE, type = "norm"
    )
  }
  if (hotelling) {
    p <- p + .score_boundary(
      rx = sqrt(var(pscores) * hotFisN),
      ry = sqrt(var(oscores) * hotFisN),
      xc = 0, yc = 0
    )
  }
  sm <- mvaresults$summary

  if (inherits(mvaresults, "pca")) {
    x_comp <- paste0("PC", components[[1]], ":")
    x_lab <- paste(x_comp, sm[components[[1]], "R2X"] * 100, "%")
    y_comp <- paste0("PC", components[[2]], ":")
    y_lab <- paste(y_comp, sm[components[[2]], "R2X"] * 100, "%")
  } else if(inherits(mvaresults,"plsda")) {
    x_lab <- .pls_axis(sm,components[1])
    y_lab <- .pls_axis(sm,components[2])
  } else {
    x_lab <- paste("p1:", sm["p1", "R2X"] * 100, "%")
    y_lab <- paste("o1:", sm["o1", "R2X"] * 100, "%")
  }

  p <- p + geom_hline(yintercept = 0, color = "#B7C4CC",linewidth=.33) +
    geom_vline(xintercept = 0, color = "#B7C4CC",linewidth=.33) +
    geom_point(size = 3) +
    xlab(x_lab) +
    ylab(y_lab) +
    labs(color = "Group", fill = "Group") +
    theme_grey(base_size = 10)

  supervised <- !inherits(mvaresults,"pca")
  if(supervised && !is.null(mvaresults$metrics)) sm <- mvaresults$metrics
  note <- if(!supervised)
    sprintf("Cumulative R2X through PC%d: %.3f",max(components),sm[max(components),"R2X(cum)"]) else
    sprintf("Exploratory model    /    R2X %.3f     R2Y %.3f     Q2 %.3f",sm[nrow(sm),"R2X(cum)"],sm[nrow(sm),"R2Y(cum)"],sm[nrow(sm),if("Q2(cum)" %in% names(sm)) "Q2(cum)" else "Q2"])
  note <- sub("     Q2 NA$","",note)
  aes_names <- if(ellipse)c("colour","fill") else "colour"
  p <- .series(p,color_by,aes_names)
  if(paper) p <- .paper(p + labs(colour=NULL,fill=NULL))
  else p <- .present(p,paste(mvaresults$method,"scores"),subtitle=if(!metrics)note)
  if(metrics) p <- p + scale_y_continuous(expand=expansion(mult=c(.065,.29)))
  .score_metrics(p,mvaresults,metrics)
}

#' @describeIn mva plots a multivariate scatterplot of sample scores to investigate
#' sample clustering.
#'
#' @param mvaresults Results obtained from [mva()].
#' @param components Which components to plot. Ignored for PCoA, OPLS and
#'   OPLS-DA results. Default is first 2 components.
#' @param color_by Sample annotation (or lipid annotation in case of
#'   `plot_mva_loadings`) to use as color. Defaults to individual samples /
#'   lipids
#' @param ellipse Whether to plot ellipses around groups
#' @param metrics Show cumulative R2X, R2Y and internal Q2 in supervised
#' score plots. Defaults to TRUE in publication mode for supervised models.
#' @param hotelling Whether to plot Hotelling T2. Off by default in publication mode.
#'
#' @return `plot_mva` returns a ggplot of the sample scores.
#' @export
#' @examples
#' data(data_normalized)
#'
#' # PCA
#' mvaresults <- mva(data_normalized, measure = "Area", method = "PCA")
#' plot_mva(mvaresults, color_by = "group")
#' # NOT RUN
#' # plot_mva(mvaresults, color_by = "Diet", components = c(2, 3))
#'
#' # PCoA
#' mvaresults <- mva(data_normalized, measure = "Area", method = "PCoA")
#' # NOT RUN
#' # plot_mva(mvaresults, color_by = "group")
#'
#' # OPLS-DA
#' mvaresults <- mva(
#'   data_normalized,
#'   method = "OPLS-DA", group_col = "Diet", groups = c("HighFat",
#'     "Normal")
#' )
#' plot_mva(mvaresults, color_by = "group")
plot_mva <- function(mvaresults, components = c(1, 2), color_by = NULL,
  ellipse = TRUE, hotelling = TRUE, metrics=NULL) {
  stopifnot(inherits(mvaresults, "mvaResults"))
  paper <- .publication()
  supervised <- mvaresults$method %in% c("OPLS-DA","PLS-DA","OPLS")
  if(missing(hotelling) && paper) hotelling <- FALSE
  if(is.null(metrics)) metrics <- paper && supervised
  .flag(metrics)
  if(metrics && !supervised) stop("Model metrics require PLS-DA, OPLS-DA or OPLS")
  if (!inherits(mvaresults, "pcoa")) {
    return(
      plot_ropls_results(mvaresults, components, color_by, ellipse, hotelling,paper,metrics)
    )
  }

  ret <- .get_mds_matrix(mvaresults, components, color_by)
  mds_matrix <- ret$mds_matrix
  color_by <- ret$color_by
  cols <- colnames(mds_matrix)

  p <- ggplot(mds_matrix, aes(
    !!sym(cols[2]), !!sym(cols[3]),
    label = Sample, color = !!sym(color_by)
  )) + geom_point(size = 3, pch = 16) +
    (if(nrow(mds_matrix)<=24 && !.myDataEnv$interactive && requireNamespace("ggrepel",quietly=TRUE))
      ggrepel::geom_text_repel(seed=42,size=2.7,colour="#243D49",show.legend=FALSE) else
      geom_text(vjust=-.7,size=2.55,colour="#243D49",check_overlap=TRUE))

  p <- p + labs(x="PCoA 1",y="PCoA 2",colour=color_by) + scale_y_continuous(expand=expansion(mult=.09))
  if(paper) return(.as_plot(.paper(.series(p,color_by,"colour"))))
  .display_plot(.series(p,color_by,"colour"),"Principal coordinates")
}


#' @describeIn mva Plot a multivariate scatterplot of feature loadings
#' to investigate feature importance.
#'
#' @param top.n Number of top ranked features to highlight in the plot.
#'   If omitted, returns top 10 lipids.
#'
#' @return `plot_mva_loadings` returns a ggplot of the loadings.
#' @export
#'
#' @examples
#' plot_mva_loadings(mvaresults, color_by = "Class", top.n = 10)
plot_mva_loadings <- function(mvaresults, components = c(1, 2),
  color_by = NULL,
  top.n = 10) {
  stopifnot(inherits(mvaresults, "mvaResults"))
  stopifnot(inherits(mvaresults, c("opls","plsda")))
  .two_axes(mvaresults$loadings,components)
  ret <- .get_loading_matrix(mvaresults, components, color_by)
  mds_matrix <- ret$mds_matrix
  mds_matrix$molrank <- rank(-abs(mds_matrix[, 2]),ties.method="first")

  color_by <- ret$color_by
  sm <- mvaresults$summary

  p <- ggplot(mds_matrix, aes(
    !!sym(names(mds_matrix)[2]), !!sym(names(mds_matrix)[3]),
    color = !!(if(!is.null(color_by)) sym(color_by))
  )) +
    geom_hline(yintercept = 0, color = "#B7C4CC",linewidth=.33) +
    geom_vline(xintercept = 0, color = "#B7C4CC",linewidth=.33) +
    xlab(if(inherits(mvaresults,"plsda")) .pls_axis(sm,components[1]) else paste("p1:", sm["p1", "R2X"] * 100, "%")) +
    ylab(if(inherits(mvaresults,"plsda")) .pls_axis(sm,components[2]) else paste("o1:", sm["o1", "R2X"] * 100, "%")) +
    theme_grey(base_size = 10) +
    geom_point(size = 3, pch = 16, aes(alpha = molrank > top.n)) +
    scale_alpha_manual(values = c(1, 0.5))

  if (!.myDataEnv$interactive && requireNamespace("ggrepel", quietly = TRUE)) {
    xlimits <- max(abs(mds_matrix[[2]])) * 2
    ylimits <- max(abs(mds_matrix[[3]])) * 1.5

    p <- p + xlim(-xlimits, xlimits) + ylim(-ylimits, ylimits) + 
      ggrepel::geom_label_repel(
        aes(label = ifelse(molrank > top.n, "", as.character(Molecule))),
        seed=42,size = 2.65, direction = "both", segment.alpha = 0.6,
        label.padding = 0.15, force = 1.5, box.padding=.5,
        max.overlaps = 1000, show.legend = FALSE
      ) 
  } else {
    p <- p + geom_text(
      vjust = -.5, size = 3, color = "black",
      aes(label = ifelse(molrank > top.n, "", as.character(Molecule)))
    )
  }

  .display_plot(.series(p,color_by,"colour") + guides(alpha="none"),paste(mvaresults$method,"loadings"),subtitle=paste("Top",min(top.n,nrow(mds_matrix)),"by absolute loading on the first displayed axis"))
}

#' @describeIn mva extracts top lipids by first absolute loading from PLS-DA or OPLS results
#'
#' @return `top_lipids` returns s dataframe of `top.n` lipids with
#'   their annotations.
#' @export
#'
#' @examples
#' top_lipids(mvaresults, top.n = 10)
top_lipids <- function(mvaresults, top.n = 10) {
  stopifnot(inherits(mvaresults, "mvaResults"))
  stopifnot(inherits(mvaresults, c("opls","plsda")))

  ret <- .get_loading_matrix(mvaresults, c(1, min(2,ncol(mvaresults$loadings))), "Molecule")
  mds_matrix <- ret$mds_matrix
  mds_matrix$molrank <- rank(-abs(mds_matrix[[2]]),ties.method="first")
  mds_matrix <- mds_matrix[, -c(1, 2, 3)]
  mds_matrix %>%
    filter(molrank <= top.n) %>%
    arrange(molrank)
}

# Axis-aligned Hotelling contour in the orthogonal score basis.
.score_boundary <- function(rx,ry,xc,yc) {
  unit <- exp(2i * pi * (0:256)/256)
  boundary <- data.frame(horizontal=xc+rx*Re(unit),vertical=yc+ry*Im(unit))
  geom_path(data=boundary,aes(!!sym("horizontal"),!!sym("vertical")),
            inherit.aes=FALSE,colour="#71808B",linewidth=.5)
}

.get_loading_matrix <- function(mvaresults, components = c(1, 2),
  color_by = NULL) {
  stopifnot(inherits(mvaresults, "mvaResults"))
  mds_matrix <- mvaresults$loadings[, components,drop=FALSE]
  mds_matrix <- mds_matrix %>%
    as.data.frame() %>%
    rownames_to_column("LipidID")

  row_data <- mvaresults$row_data %>%
    as.data.frame() %>%
    rownames_to_column("LipidID")

  mds_matrix <- mds_matrix %>%
    .left_join_silent(row_data) %>%
    fix_all_na()
  return(list(mds_matrix = mds_matrix, color_by = color_by))
}

.get_mds_matrix <- function(mvaresults, components = c(1, 2), color_by = NULL) {
  stopifnot(inherits(mvaresults, "mvaResults"))
  mds_matrix <- mvaresults$scores
  if (mvaresults$method %in% c("PCA","PLS-DA")) {
    .two_axes(mds_matrix,components)
    mds_matrix <- mds_matrix[, components]
  }

  mds_matrix <- mds_matrix %>%
    as.data.frame() %>%
    rownames_to_column("Sample")

  if (is.null(color_by)) {
    if (!is.null(mvaresults$group_col)) {
      color_by <- mvaresults$group_col
    } else {
      color_by <- "Sample"
    }
  }
  col_data <- mvaresults$col_data %>%
    as.data.frame() %>%
    rownames_to_column("Sample")

  mds_matrix <- mds_matrix %>%
    .left_join_silent(col_data)
  mds_matrix <- mds_matrix %>% fix_all_na()
  return(list(mds_matrix = mds_matrix, color_by = color_by))
}

.pls_axis <- function(sm,i) sprintf("PLS %d (%.1f%% X)",i,100*sm[i,"R2X"])
.two_axes <- function(x,k) {
  if(!is.numeric(k)||length(k)!=2||anyNA(k)||anyDuplicated(k)||!all(k %in% seq_len(ncol(x))))
    stop("Select two distinct available components for this plot.")
}
.run_plsda <- function(data,y,predI=2L,orthoI=0L,scaleC="standard",
                       crossvalI=min(nrow(data),7L),fig.pdfC="none",info.txtC="none",...) {
  if (!is.numeric(orthoI)||length(orthoI)!=1L||is.na(orthoI)||orthoI!=0)
    stop("PLS-DA requires orthoI=0")
  if(!is.numeric(predI)||length(predI)!=1L||!is.finite(predI)||predI<1||
     predI!=floor(predI)||predI>min(nrow(data)-1,ncol(data)))
    stop("Invalid predI for PLS-DA")
  obj <- opls(data,y=y,predI=predI,orthoI=0L,scaleC=scaleC,crossvalI=crossvalI,
              fig.pdfC=fig.pdfC,info.txtC=info.txtC,...)
  if(obj@typeC!="PLS-DA" || ncol(obj@scoreMN)!=predI ||
     any(!is.finite(obj@scoreMN)) || any(!is.finite(obj@loadingMN)))
    stop("PLS-DA did not return all requested finite components")
  obj
}
