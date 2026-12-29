#' Informative plots to investigate samples
#'
#' `easyLipidomics` supports two types of plots for sample quality checking.\cr\cr
#' `tic` plots a bar chart for total sample intensity.\cr\cr
#' `boxplot` plots a boxplot chart to examine the distribution of values
#' per sample.
#' @param data LipidomicsExperiment object.
#' @param type plot type, either `tic` or `boxplot`. Default is `tic`.
#' @param measure Which measure to use as intensity, usually Area,
#'   Area Normalized or Height. Default is `Area`
#' @param log Whether values should be log2 transformed. Default is `TRUE`
#' @param qc Optional QC sample IDs or complete mask in sample order.
#' @param color The column name of a sample annotation to be used as color
#'
#' @return A ggplot object.
#' @export
#' @examples
#' data(data_normalized)
#'
#' plot_samples(data_normalized, type = "tic", "Area", log = TRUE)
#' plot_samples(data_normalized, type = "tic", "Background", log = FALSE)
#' plot_samples(
#'   data_normalized[, data_normalized$group == "QC"],
#'   type = "boxplot",
#'   measure = "Retention Time", log = FALSE
#' )
plot_samples <- function(data, type = c("tic", "boxplot"),
  measure = "Area", log = TRUE, color=NULL, qc=NULL) {
  stopifnot(inherits(data, "LipidomicsExperiment"))
  validObject(data)
  type <- match.arg(type)
  .flag(log)
  if (!is.null(qc)) {
    ids <- .qc_ids(data,qc)
    data <- data[,ids]
  }
  dlong <- to_long_format(data, measure)
  original_measure <- measure <- sym(measure)
  if (log && type!="tic") {
    measure <- .check_log(data, measure)
  }
  if (!is.null(color)) {
    color <- sym(color)
  }
  #color <- sym(color)
  if (type == "tic") {
    # Sum on the linear scale, transform the total only for display.
    raw <- .linear_signal(data,as_name(original_measure),dlong[[as_name(original_measure)]])
    dlong$.linear <- raw
    dlong <- group_by(dlong, filename, Sample) %>%
      mutate(.total=if (all(is.na(.linear))) NA_real_ else sum(.linear,na.rm=TRUE)) %>%
      slice(1L) %>% ungroup()
    if (any(!is.finite(dlong$.total)) || (log && any(dlong$.total<=0)))
      stop("TIC unavailable or non-positive on log scale. Check missing samples or use log=FALSE.")
    measure <- if (log) quo(log2(.total)) else sym(".total")
    return(.display_plot(.series(.plot_sample_tic(dlong, measure, color), if(!is.null(color)) as_name(color), "fill"), "Total signal by sample", "sample"))
  }

  .display_plot(.series(.plot_sample_boxplot(dlong, measure, color) + ylab(.intensity_label(data,as_name(original_measure),log)), if(!is.null(color)) as_name(color), "fill"), "Intensity distributions by sample", "sample")
}

.plot_sample_tic <- function(dlong, measure, color) {
  ggplot(dlong, aes(Sample, !!measure, fill = !!color)) +
    geom_col(width=.8, alpha=.94) + ylab(if (rlang::is_quosure(measure)) "log2 total intensity" else "Total intensity") +
    facet_wrap(~filename, ncol = 1, scales = "free_y") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5)) +
    guides(size = "none")
}

.plot_sample_boxplot <- function(dlong, measure, color) {
  ggplot(dlong, aes(Sample, !!measure, fill = !!color)) + geom_boxplot(linewidth=.36, width=.67,alpha=.82,outlier.size=.65,outlier.alpha=.48) +
    facet_wrap(~filename, ncol = 1, scales = "free_y") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5)) +
    guides(size = "none")
}

#' Informative plots to investigate lipid classes
#'
#' `easyLipidomics` supports two types of plots for to visualize at lipid classes.\cr\cr
#' `sd` plots a bar chart for standard deviation of a certain measure in each
#' class. This plot type is usually used to look at standard deviations of
#' intensity in each class, but can also be used to look at different measures
#' such as `Retention Time`, to ensure all lipids are eluted within the expected
#' range. To assess instrumental variation apply the function to technical
#' quality control samples. \cr\cr
#' `boxplot` Plots a boxplot chart to examine the distribution of values per
#' class. This plot type is usually used to look at the intensity distribution
#' in each class, but can also be used to look at different measures, such as
#' `Retention Time` or `Background`.
#'
#' @param data LipidomicsExperiment object.
#' @param type plot type, either `boxplot` or `sd`. Default is `boxplot`.
#' @param measure Which measure to plot the distribution of: usually Area,
#'   Area Normalized, Height or Retention Time. Default is `Area`
#' @param log Whether values should be log2 transformed. Default is `TRUE`
#'   (Set FALSE for retention time).
#'
#' @return A ggplot object.
#' @export
#' @examples
#' data(data_normalized)
#'
#' d_qc <- data_normalized[, data_normalized$group == "QC"]
#' plot_lipidclass(d_qc, "sd", "Area", log = TRUE)
#' plot_lipidclass(d_qc, "sd", "Retention Time", log = FALSE)
#' plot_lipidclass(d_qc, "boxplot", "Area", log = TRUE)
#' plot_lipidclass(d_qc, "boxplot", "Retention Time", log = FALSE)
plot_lipidclass <- function(data, type = c("boxplot", "sd"),
  measure = "Area", log = TRUE) {
  stopifnot(inherits(data, "LipidomicsExperiment"))
  validObject(data)
  type <- match.arg(type)
  dlong <- to_long_format(data, measure) %>% fix_all_na() 
  
  original_measure <- measure
  measure <- sym(measure)
  if (log) {
    measure <- .check_log(data, measure)
  }
  if (type == "sd") {
    return(.display_plot(.series(.plot_class_sd(dlong, measure) + ylab(.intensity_label(data,original_measure,log,TRUE)), "Class", "fill"), "Variation within lipid classes", "class"))
  }

  .display_plot(.series(.plot_class_boxplot(dlong, measure) + ylab(.intensity_label(data,original_measure,log,FALSE)), "Class", "fill"), "Intensity distributions by lipid class", "class")
}

.plot_class_sd <- function(dlong, measure) {
  ggplot(dlong, aes(Class, !!measure, fill = Class)) +
    stat_summary(fun = sd, geom = "bar",width=.74) +
    facet_wrap(~filename, scales = "free_x") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5)) +
    ylab(paste("SD of", as_label(measure)))
}

.plot_class_boxplot <- function(dlong, measure) {
  ggplot(dlong, aes(Class, !!measure, fill = Class)) +
    geom_boxplot(linewidth=.36, width=.67,alpha=.82,outlier.size=.65,outlier.alpha=.48) +
    facet_wrap(~filename, scales = "free_x") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5))
}

#' Plot logFC of lipids per class showing chain information
#'
#' Plot a chart of (log2) fold changes of lipids per class showing chain
#' lengths and unsaturations. If multiple molecules with the same total chain
#' length and unsaturation are present in the dataset, the `measure` is averaged,
#' and the number of molecules is indicated on the plot.
#'
#' @param de_results Output of [de_analysis()].
#' @param measure Which measure to plot the distribution of: logFC, P.Value,
#'   adj.P.Val. Default is `logFC`
#' @param contrast Which comparison to plot. if not provided, defaults to the
#'   the first comparison.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' data(data_normalized)
#' de_results <- de_analysis(
#'   data_normalized,
#'   HighFat_water - NormalDiet_water,
#'   measure = "Area"
#' )
#' plot_chain_distribution(de_results)
#' @param db_convention Use shorthand counts (default) or chain C=C including
#' vinyl bonds. Unknown counts are omitted from unsaturation groups.
#' @param stratify_linkage Split Class by linkage. Length and unsaturation sets
#' remain pooled. Stratified trends are faceted by class and linkage.
plot_chain_distribution <- function(de_results, contrast = NULL,
                                    measure = "logFC",
  db_convention=c("shorthand","chain_cc"), stratify_linkage=FALSE) {
  db_convention <- match.arg(db_convention)
  if (measure=="Adj.P.Val") measure <- "adj.P.Val"
  if (is.null(contrast)) {
    use_contrast <- de_results$contrast[[1]]
  } else {
    use_contrast <- contrast
  }
  measure <- sym(measure)

  if (length(use_contrast)!=1L || is.na(use_contrast) || !use_contrast %in% de_results$contrast) stop("Unknown contrast")
  fields <- c("Class","total_cl","total_cs","istd")
  if (!all(fields %in% names(de_results))) stop("Missing differential annotations")
  de_results <- de_results %>% filter(!istd, contrast==use_contrast)
  de_results <- .composition_view(de_results,db_convention,stratify_linkage)
  incomplete <- !stats::complete.cases(de_results[fields])
  if (any(incomplete)) warning("Omitting ",sum(incomplete)," unannotated rows from composition plot")
  de_results <- de_results[!incomplete,,drop=FALSE]
  if (!nrow(de_results)) stop("No annotated features for this contrast")

  de_results <- de_results %>%
    select(total_cl, total_cs, !!measure, Class) %>%
    mutate_at(vars(total_cl, total_cs), factor) %>%
    group_by(Class, total_cl, total_cs) %>%
    summarise(!!measure := mean(!!measure), nmolecules = n())

  p <- ggplot(de_results, aes(total_cs, total_cl, fill = !!measure)) + geom_tile(colour="white",linewidth=.22) +
    facet_wrap(~Class,scales="free_y") +
    xlab(.db_label(db_convention)) + ylab("Total chain length") +
    (if(as_name(measure)=="logFC") scale_fill_gradient2(low=.style()$low,mid="#F2F1EC",high=.style()$high,midpoint=0,name="Mean log2 FC") else
      scale_fill_gradient(low="#F1F4F6",high=.style()$low,name=paste("Mean",as_name(measure)))) +
    labs(caption="Numbers indicate multiple features per cell. Length labels vary by panel.") +
    geom_text(aes(label = ifelse(nmolecules > 1, nmolecules, "")),size=2.55,colour="#162D3D")

  .display_plot(p,"Chain composition","tiles",as.character(use_contrast))
}

#' Plot a regulation trend line  between logFC and chain annotation
#'
#' Fit and plot a regression line of (log2) fold changes and total chain
#' lengths or unsaturations. If multiple comparisons are included, one
#' regression is plotted for each.
#'
#' @param de_results Output of [de_analysis]().
#' @param annotation Whether to fit trend line against chain `length` or `unsat`.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' data(data_normalized)
#' de_results <- de_analysis(
#'   data_normalized,
#'   HighFat_water - NormalDiet_water,
#'   NormalDiet_DCA - NormalDiet_water,
#'   measure = "Area"
#' )
#' plot_trend(de_results, "length")
#' @param db_convention Use shorthand counts (default) or chain C=C including
#' vinyl bonds. Unknown counts are omitted from unsaturation groups.
#' @param stratify_linkage Split Class by linkage. Length and unsaturation sets
#' remain pooled. Stratified trends are faceted by class and linkage.
plot_trend <- function(de_results, annotation = c("length", "unsat"),
  db_convention=c("shorthand","chain_cc"), stratify_linkage=FALSE) {
  db_convention <- match.arg(db_convention)
  if("istd" %in% names(de_results)) de_results <- de_results[!de_results$istd,,drop=FALSE]
  de_results <- .composition_view(de_results,db_convention,stratify_linkage)
  annotation <- match.arg(annotation)
  x <- rlang::sym(ifelse(annotation == "length", "total_cl", "total_cs"))
  x_lab <- ifelse(
    annotation == "length", "Total chain length", .db_label(db_convention)
  )
  x_breaks <- if (annotation == "length") seq(10, 80, 2) else seq(0, 12, 1)


  column <- rlang::as_string(x)
  de_results <- de_results[is.finite(de_results[[column]]) & is.finite(de_results$logFC),,drop=FALSE]
  if(!nrow(de_results)) stop("No finite observations for trend")
  groups <- if(stratify_linkage) interaction(de_results$Class,de_results$contrast,drop=TRUE) else de_results$contrast
  # A number of distinct values alone does not guarantee a stable local
  # quadratic fit when many lipids share the same composition.
  enough <- stats::ave(seq_len(nrow(de_results)),groups,FUN=function(i) {
    v <- de_results[[column]][i]
    if(length(unique(v))<6L) return(FALSE)
    if(length(i)>=1000L) return(TRUE)
    tryCatch({
      fit <- stats::loess(y ~ v,data=data.frame(v=v,y=de_results$logFC[i]))
      band <- stats::predict(fit,data.frame(v=seq(min(v),max(v),length.out=80)),se=TRUE)
      all(is.finite(c(band$fit,band$se.fit))) && band$df>0
    },warning=function(w) FALSE,error=function(e) FALSE)
  }) == 1
  enough[is.na(enough)] <- FALSE
  p <- ggplot(de_results, aes(!!x, logFC, color = contrast)) +
    geom_hline(color = "#84959F", yintercept = 0, lty = 2,linewidth=.32) +
    geom_smooth(aes(fill=contrast),data=de_results[enough,,drop=FALSE],alpha = 0.14,linewidth=.95) +
    labs(x = x_lab, y = "log2 fold change",colour=NULL,fill=NULL) +
    scale_x_continuous(breaks = x_breaks) +
    theme(legend.position = "bottom")
  if(stratify_linkage) p <- p + facet_wrap(~Class)
  if(stratify_linkage || any(!enough)) p <- p + geom_point(alpha=.55)
  caption <- if(all(enough)) "Smoothed log2 fold change with 95% confidence band" else
    "Sparse or unstable groups show observations only"
  .display_plot(.series(p,"contrast",c("colour","fill")),"Lipid abundance trend",subtitle=caption)
}

#' Informative plots to investigate individual lipid molecules
#'
#' `easyLipidomics` supports three types of plots for to visualize at lipid molecules.
#' \cr\cr
#' `cv` plots a bar chart for coefficient of variation of lipid molecules. This
#' plot type is usually used to investigate the CV in lipid intensity or
#' retention time, in QC samples. \cr\cr
#' `sd` plots a bar chart for standard deviations of a certain measure in each
#' lipid. This plot type is usually used to look at standard deviation of
#' intensity for each lipid, but can also be used to look at different
#' measures such as `Retention Time`, to ensure all lipids elute within
#' expected range. \cr\cr
#' `boxplot` plots a boxplot chart to examine the distribution of values per
#' lipid. This plot type is usually used to look at intensity distribution
#' for each lipid, but can also be used to look at different measures, such as
#' `Retention Time` or `Background`.
#'
#' @param data LipidomicsExperiment object.
#' @param type plot type, either `cv`, `sd` or `boxplot`. Default is `cv`.
#' @param measure Which measure to plot the distribution of: usually Area,
#'   Area Normalized or Height. Default is `Area`
#' @param qc Optional QC sample IDs or complete logical mask in sample order.
#' @param log Whether to log2-transform SD or boxplot input. For CV, the
#'   linear scale is always used, matching filter_by_cv.
#'   (Set FALSE for retention time). Default is `TRUE`
#' @param color The column name of a row annotation to be used as color
#'
#' @return A ggplot object.
#' @export
#' @examples
#' data(data_normalized)
#' d_qc <- data_normalized[, data_normalized$group == "QC"]
#'
#' # plot the variation in intensity and retention time of all measured
#' #   lipids in QC samples
#' plot_molecules(d_qc, "cv", "Area")
#' plot_molecules(d_qc, "cv", "Retention Time", log = FALSE)
#'
#' # plot the variation in intensity, RT of ISTD (internal standards)
#' #   in QC samples
#' d_istd_qc <- data_normalized[
#'   rowData(data_normalized)$istd,
#'   data_normalized$group == "QC"
#' ]
#' plot_molecules(d_istd_qc, "sd", "Area")
#' plot_molecules(d_istd_qc, "sd", "Retention Time", log = FALSE)
#'
#' plot_molecules(d_istd_qc, "boxplot")
#' plot_molecules(d_istd_qc, "boxplot", "Retention Time", log = FALSE)
plot_molecules <- function(data, type = c("cv", "sd", "boxplot"),
  measure = "Area", log = TRUE, color = "Class", qc=NULL) {
  stopifnot(inherits(data, "LipidomicsExperiment"))
  validObject(data)
  type <- match.arg(type)
  .flag(log)
  if (!is.null(qc)) {
    ids <- .qc_ids(data,qc)
    if(type!="boxplot" && length(ids)<2) stop("CV and SD require at least two QC samples")
    data <- data[,ids]
  }
  dlong <- to_long_format(data, measure)
  if (type=="cv") {
    .ready(data,measure)
    dlong[[measure]] <- .linear_signal(data,measure,dlong[[measure]])
  }
  original_measure <- measure
  measure <- sym(measure)
  if (log && type!="cv") {
    measure <- .check_log(data, measure)
  }
  if (!is.null(color)) {
    color <- sym(color)
  }
  mol_dimname = metadata(data)$dimnames[[1]]
  if (type == "cv") {
    return(.display_plot(.series(.plot_molecule_cv(dlong, measure, color, mol_dimname), if(!is.null(color)) as_name(color), c("fill","colour")), "Coefficient of variation by lipid", "feature"))
  }
  else if (type == "sd") {
    return(.display_plot(.series(.plot_molecule_sd(dlong, measure, color, mol_dimname) + ylab(.intensity_label(data,original_measure,log,TRUE)), if(!is.null(color)) as_name(color), c("fill","colour")), "Standard deviation by lipid", "feature"))
  }

  .display_plot(.series(.plot_molecule_boxplot(dlong, measure, color, mol_dimname) + ylab(.intensity_label(data,original_measure,log,FALSE)), if(!is.null(color)) as_name(color), c("fill","colour")), "Intensity distributions by lipid", "feature")
}

.plot_molecule_sd <- function(dlong, measure, color, mol_dimname) {
  molecule_names = setNames(dlong$Molecule, as.character(dlong[[mol_dimname]]))
  ggplot(
    dlong,
    aes(!!sym(mol_dimname), !!measure, fill = !!color, color = !!color)
  ) +
    stat_summary(fun = sd, geom = "bar",width=.74) +
    scale_x_discrete(breaks=.sparse,labels= ~ molecule_names[as.character(.x)]) +
    facet_wrap(~filename, scales = "free_y") + coord_flip() +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5)) +
    ylab(paste("SD of", as_label(measure)))
}

.plot_molecule_cv <- function(dlong, measure, color, mol_dimname) {
  molecule_names = setNames(dlong$Molecule, as.character(dlong[[mol_dimname]]))
  ggplot(
    dlong,
    aes(!!sym(mol_dimname), !!measure, fill = !!color, color = !!color)
  ) +
    stat_summary(fun = .cv, geom = "bar",width=.74) + coord_flip() +
    scale_x_discrete(breaks=.sparse,labels= ~ molecule_names[as.character(.x)]) +
    facet_wrap(~filename, scales = "free_y") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5)) +
    ylab(paste("CV (%) on linear scale:", as_label(measure)))
}

.plot_molecule_boxplot <- function(dlong, measure, color, mol_dimname) {
  molecule_names = setNames(dlong$Molecule, as.character(dlong[[mol_dimname]]))
  ggplot(
    dlong,
    aes(!!sym(mol_dimname), !!measure, fill = !!color, color = !!color)
  ) +
    geom_boxplot(linewidth=.32,alpha=.65,outlier.size = 0.5, outlier.alpha = 0.3) + coord_flip() +
    scale_x_discrete(breaks=.sparse,labels= ~ molecule_names[as.character(.x)]) +
    facet_wrap(~filename, scales = "free_y") +
    theme(axis.text.x = element_text(angle = -90, vjust = 0.5))
}

.display_plot <- function(p, title, kind="", subtitle=NULL) {
  if(kind %in% c("sample","feature","class")) {
    if(is.null(rlang::get_expr(p$mapping$fill))) p$layers[[1]]$aes_params$fill <- .style()$palette[1]
    if(.publication() && (kind=="class" || is.null(rlang::get_expr(p$mapping$fill)))) {
      if(inherits(p$layers[[1]]$geom,"GeomBoxplot")) {
        p$layers[[1]]$aes_params$fill <- "white"
        p$layers[[1]]$aes_params$colour <- .style()$neutral
      } else p$layers[[1]]$aes_params$fill <- .style()$neutral
    }
    if(kind=="class") p <- p + guides(fill="none")
    if(kind=="feature") p <- p + labs(x=NULL)
  }
  p <- .present(p,title,kind,subtitle)
  if (.myDataEnv$interactive) {
    p <- plotly::ggplotly(p)
  }
  return(p)
}



# colnames used in plot_chain_distribution
utils::globalVariables(c("nmolecules"))

.intensity_label <- function(data,measure,log,sd=FALSE) {
  paste0(if(sd) "SD of " else "",if(log || isTRUE(is_logged(data,measure))) "log2 " else "",measure)
}
