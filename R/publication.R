# Compact, monochrome panels for print. Retain the current font and base size.
.publication <- function() identical(.style()$theme,"publication")

#' Activate a session theme for all easyLipidomics graphics
#'
#' @param theme Named preset. Default restores the original styling.
#' @param ... Overrides for [lipid_style()], including size, font, titles, grid,
#' legend, low, high, neutral and palette.
#' @details Applies to subsequently created easyLipidomics plots only. The
#' publication theme highlights threshold hits and keeps a neutral background.
#' It uses group colours for scores, retains continuous scales and respects
#' explicit colour mappings. It does not alter thresholds or analyses.
#' @return set_lipid_theme returns previous options invisibly. Use options(old)
#' to restore them. theme_lipid returns a ggplot2 theme for other figures.
#' @examples
#' old <- set_lipid_theme("publication", size=11)
#' data(data_normalized)
#' plot_samples(data_normalized)
#' options(old)
#' @export
set_lipid_theme <- function(theme=c("default","publication"),...) {
  invisible(options(easyLipidomics.style=lipid_style(theme=match.arg(theme),...)))
}

#' @rdname set_lipid_theme
#' @export
theme_lipid <- function(theme=c("publication","default"),...) {
  a <- lipid_style(theme=match.arg(theme),...)
  if(a$theme=="default") return(theme_classic(base_size=a$size,base_family=a$font))
  .paper_theme(a)
}
.paper_theme <- function(a) {
  theme_bw(base_size=a$size,base_family=a$font) +
    theme(panel.border=element_rect(colour="#191C20",linewidth=.54),
      panel.grid.major=if(a$grid)element_line(colour="#DEE0E3",linewidth=.31) else element_blank(),
      panel.grid.minor=element_blank(), strip.background=element_blank(),
      strip.text=element_text(face="bold",size=rel(1.15),margin=margin(b=7,t=3)),
      plot.title=element_text(face="bold",size=rel(1.25)),plot.subtitle=element_text(size=rel(.94)),text=element_text(colour="#101215"),axis.text=element_text(colour="#16181A"),
      axis.title=element_text(face="bold"),axis.title.x=element_text(margin=margin(t=7)),
      axis.title.y=element_text(margin=margin(r=8)),plot.caption=element_text(colour="#414750",hjust=0),
      legend.position=a$legend,legend.title=element_text(face="bold"),legend.key.height=grid::unit(4,"mm"),
      legend.box.spacing=grid::unit(4,"pt"),plot.margin=margin(10,13,9,10))
}
.paper <- function(p,vertical=FALSE) {
  p <- p + .paper_theme(.style())
  if(!.style()$titles) p <- p + labs(title=NULL,subtitle=NULL)
  if(vertical) p <- p + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,face="bold"))
  p
}
.as_plot <- function(p) if(.myDataEnv$interactive) plotly::ggplotly(p) else p

.focus_classes <- function(x) {
  s <- chartr("\u00ed\u00cd","ii",as.character(x))
  s <- toupper(trimws(s))
  s[s %in% c("TAG","TRIGLYCERIDE","TRIGLYCERIDES","TRIACYLGLYCEROLS","TRIGLICERIDOS")] <- "TG"
  s[s %in% c("SPHINGOMYELINS","SPHINGOMYELIN","ESFINGOMIELINAS")] <- "SM"
  s
}
.focus_check <- function(d,highlight) {
  if(!"Class" %in% names(d)) stop("Missing Class column")
  k <- .focus_classes(d$Class)
  if(is.null(highlight)) return(sort(unique(k[!is.na(k)])))
  if(!is.character(highlight)||!length(highlight)||anyNA(highlight)||any(!nzchar(trimws(highlight))))
    stop("Supply lipid classes such as TG or SM")
  h <- unique(.focus_classes(highlight))
  if(!all(h %in% k)) stop("Class absent: ",paste(setdiff(h,k),collapse=", "),
                           ". Available: ",paste(sort(unique(k)),collapse=", "))
  h
}

#' Describe volcano effects by class and contrast
#' @param de.results Differential results with logFC and adj.P.Val.
#' @param highlight Optional Class values, e.g. TG or SM. NULL includes all classes.
#' @param logFC.cutoff,p.cutoff Strict absolute effect and adjusted P cutoffs.
#' @return One row per observed contrast and selected class. Median logFC uses
#' all rows in the class. Counts are measured rows, not unique structures.
#' No p values are recomputed and this is not a test of enrichment.
#' @examples
#' effects <- data.frame(contrast = "B - A", Class = c("PC", "PC", "PE"),
#'                       logFC = c(1.2, -0.3, -1.5),
#'                       adj.P.Val = c(0.01, 0.7, 0.02))
#' volcano_summary(effects)
#' @export
volcano_summary <- function(de.results,highlight=NULL,logFC.cutoff=1,p.cutoff=.05) {
  d <- as.data.frame(de.results)
  if(!all(c("contrast","Class","logFC","adj.P.Val") %in% names(d)) ||
     !nrow(d)||anyNA(d$contrast)||!is.numeric(d$logFC)||any(!is.finite(d$logFC)) ||
     !is.numeric(d$adj.P.Val)||any(!is.finite(d$adj.P.Val)|d$adj.P.Val<0|d$adj.P.Val>1))
    stop("Expected finite logFC and adjusted probabilities per contrast")
  if(!is.numeric(logFC.cutoff)||length(logFC.cutoff)!=1||!is.finite(logFC.cutoff)||logFC.cutoff<0||
     !is.numeric(p.cutoff)||length(p.cutoff)!=1||!is.finite(p.cutoff)||p.cutoff<=0||p.cutoff>1)
    stop("Invalid cutoffs")
  h <- .focus_check(d,highlight)
  k <- .focus_classes(d$Class)
  hit <- d$adj.P.Val<p.cutoff & abs(d$logFC)>logFC.cutoff
  rows <- lapply(unique(as.character(d$contrast)),function(ct) {
    dplyr::bind_rows(lapply(h,function(cl){
      i <- which(d$contrast==ct & k==cl)
      if(!length(i)) return(NULL)
      v <- d$logFC[i]
      data.frame(contrast=ct,Class=cl,n=length(v),median_logFC=stats::median(v),
        lower=sum(hit[i]&v<0),higher=sum(hit[i]&v>0),outside=sum(!hit[i]))
    }))
  })
  dplyr::bind_rows(rows)
}

.focus_points <- function(p,d,h,sig) {
  d$.focus <- .focus_classes(d$Class)
  chosen <- d$.focus %in% h
  d$.pass <- factor(ifelse(sig,"Meets cutoffs","Outside cutoffs"),
                    levels=c("Meets cutoffs","Outside cutoffs"))
  pal <- c("#007772","#A04C10","#514696","#A33466","#2564A8")
  if(length(h)>length(pal)) pal <- grDevices::colorRampPalette(pal)(length(h))
  p + geom_point(data=d[!chosen,,drop=FALSE],colour="#B8BEC4",alpha=.65,size=1.65) +
    geom_point(data=d[chosen & !sig,,drop=FALSE],aes(colour=.focus,shape=.pass),size=2.25,stroke=.73) +
    geom_point(data=d[chosen & sig,,drop=FALSE],aes(colour=.focus,shape=.pass),size=2.65) +
    scale_colour_manual(values=setNames(pal[seq_along(h)],h),name=NULL) +
    scale_shape_manual(values=c("Meets cutoffs"=16,"Outside cutoffs"=1),name=NULL,drop=FALSE) +
    guides(colour=guide_legend(order=1,override.aes=list(shape=16)),
           shape=guide_legend(order=2,override.aes=list(colour="#24262A")))
}

.score_metrics <- function(p,model,show) {
  if(!show) return(.as_plot(p))
  sm <- model$metrics
  keys <- c("R2X(cum)","R2Y(cum)","Q2(cum)")
  if(!all(keys %in% names(sm))) stop("Cumulative model metrics unavailable")
  val <- as.numeric(sm[nrow(sm),keys])
  lab <- paste(c("R\u00b2X","R\u00b2Y","Q\u00b2"),ifelse(is.finite(val),sprintf("%.3f",val),"NA"),sep="  ")
  if(.myDataEnv$interactive) {
    w <- plotly::ggplotly(p)
    return(plotly::layout(w,annotations=list(list(x=.99,y=.99,xref="paper",yref="paper",
      xanchor="right",yanchor="top",align="left",showarrow=FALSE,
      text=paste(lab,collapse="<br>"),bgcolor="white",borderpad=4))))
  }
  label_args <- list(geom="label",x=Inf,y=Inf,label=paste(lab,collapse="\n"),
    hjust=1.04,vjust=1.06,fill="white",colour="#16181A",
    family=.style()$font,size=.style()$size*.32,lineheight=1.08)
  # ggplot2 3.5 uses label.size, while newer releases support linewidth.
  border <- if ("linewidth" %in% ggplot2::GeomLabel$aesthetics()) "linewidth" else "label.size"
  label_args[[border]] <- 0
  p + do.call(ggplot2::annotate, label_args)
}
utils::globalVariables(c(".focus",".pass"))
