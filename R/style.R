#' Shared figure style for all easyLipidomics plots
#'
#' Set options(easyLipidomics.style=lipid_style(...)) for the current session.
#' Restore defaults with options(easyLipidomics.style=NULL). Output remains editable
#' with ggplot2 in static mode. Plotly uses the same source but may differ.
#' @param theme Session preset, either default or publication.
#' @param palette Discrete series colours. Supply a named vector to fix colours across subsets.
#' @param low,high Colours for negative and positive effects.
#' @param neutral Colour for observations outside the volcano criteria.
#' @param font Base font family.
#' @param size Base font size in points.
#' @param titles Include informative plot titles.
#' @param grid Show subtle reference lines.
#' @param legend Position of legends.
#' @param max_labels Maximum axis labels on dense categorical axes. All values
#' remain in the plot. Use Inf to show every label.
#' @return A list for the easyLipidomics.style option.
#' @examples
#' style <- lipid_style(theme = "publication", legend = "right")
#' style$legend
#' @export
lipid_style <- function(palette=c("#226696","#C45A30","#158273","#845A99",
  "#B6821E","#B44D70","#497C50","#4B537D","#918776","#447F96","#775040","#68717E"),
  low="#176AA1",high="#C44A23",neutral="#AAB8C4",font="sans",size=10,
  titles=TRUE,grid=TRUE,legend="bottom",max_labels=28,theme=c("default","publication")) {
  theme <- match.arg(theme)
  if(theme=="publication"){
    if(missing(low)) low <- "#1249D5"
    if(missing(high)) high <- "#DA311C"
    if(missing(neutral)) neutral <- "#17191B"
    if(missing(palette)) palette <- c("#E96358","#009D9F","#465D89","#A97429","#665288","#687379")
  }
  .flag(titles); .flag(grid)
  if(!is.numeric(size)||length(size)!=1||!is.finite(size)||size<=0 ||
     !is.numeric(max_labels)||length(max_labels)!=1||is.na(max_labels)||max_labels<2 ||
     !is.character(font)||length(font)!=1||is.na(font) ||
     length(legend)!=1||!legend %in% c("top","bottom","right","left","none"))
    stop("Invalid style settings")
  if(!is.character(palette)||!length(palette)||anyNA(palette)||
     !all(vapply(list(low,high,neutral),function(x)is.character(x)&&length(x)==1&&!is.na(x),TRUE)))
    stop("Invalid colours")
  grDevices::col2rgb(c(palette,low,high,neutral))
  list(theme=theme,palette=palette,low=low,high=high,neutral=neutral,font=font,size=size,
       titles=titles,grid=grid,legend=legend,max_labels=max_labels)
}
.style <- function() getOption("easyLipidomics.style",lipid_style())
.sparse <- function(x) {
  n <- .style()$max_labels
  if(length(x)<=n) return(x)
  x[unique(round(seq(1,length(x),length.out=n)))]
}
.series <- function(p,field,aes_name) {
  s <- .style()
  if(is.null(field) || !length(field)) return(p)
  v <- p$data[[field]]
  if(is.null(v)) return(p)
  if(is.numeric(v)) return(p + scale_colour_viridis_c(aesthetics=aes_name,end=.9))
  vals <- if(is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))
  if(!length(vals)) return(p)
  pal <- if(length(vals)<=length(s$palette)) s$palette[seq_along(vals)] else
    grDevices::colorRampPalette(s$palette)(length(vals))
  names(pal) <- vals
  if(.publication() && length(vals)==1 && is.null(names(s$palette))) pal[] <- s$neutral
  if (!is.null(names(s$palette))) {
    same <- intersect(vals,names(s$palette))
    pal[same] <- s$palette[same]
  }
  p + scale_colour_manual(aesthetics=aes_name,values=pal,na.value="#88939F",
    guide=if(length(vals)>18) "none" else "legend")
}
.present <- function(p,title,kind="",subtitle=NULL) {
  s <- .style()
  ink <- "#1A3346"
  line <- element_line(colour="#E2E8EB",linewidth=.3)
  grid <- s$grid && kind!="tiles"
  flip <- kind=="feature"
  single <- "filename" %in% names(p$data) && length(unique(p$data$filename))==1
  if(kind %in% c("sample","class","set","feature")) {
    n <- if(kind=="set") length(unique(p$data$collection)) else if(kind=="class")
      length(unique(p$data$Class)) else length(unique(p$data$Sample))
    angle <- if(flip||n<=10) 0 else if(n<=24) 45 else 90
    if(!flip) p <- p + scale_x_discrete(breaks=.sparse)
  }
  if(kind=="feature" && length(unique(p$data$Molecule))>s$max_labels)
    p <- p + labs(caption="Selected axis labels shown. All plotted features retained.")
  if(!s$titles) {title <- NULL; subtitle <- NULL}
  if(.publication()) {
    p <- .paper(p + labs(title=title,subtitle=subtitle))
    if(single) p <- p + theme(strip.text=element_blank())
    if(kind=="tiles") p <- p + theme(panel.grid=element_blank())
    if(kind %in% c("sample","class","set","feature"))
      p <- p + theme(axis.text.x=element_text(angle=angle,hjust=if(angle) 1 else .5,vjust=.5))
    return(p)
  }
  p <- p + labs(title=title,subtitle=subtitle) +
    theme_classic(base_size=s$size,base_family=s$font) +
    theme(text=element_text(colour=ink),axis.text=element_text(colour=ink,size=rel(.87)),
      panel.grid.major.y=if(grid&&!flip) line else element_blank(),
      panel.grid.major.x=if(grid&&flip) line else element_blank(),
      axis.line=element_line(linewidth=.34,colour=ink),axis.ticks=element_line(linewidth=.3,colour=ink),
      axis.title.x=element_text(margin=margin(t=6)),axis.title.y=element_text(margin=margin(r=6)),
      plot.title.position="plot",plot.caption.position="plot",
      plot.title=element_text(face="bold",size=rel(1.36),margin=margin(b=5)),
      plot.subtitle=element_text(colour="#486171",size=rel(.98),margin=margin(b=9)),
      plot.caption=element_text(hjust=0,colour="#486171",size=rel(.82),margin=margin(t=9)),
      legend.position=s$legend,legend.title=element_text(face="bold",size=rel(.9)),
      legend.key.size=grid::unit(4.6,"mm"),legend.text=element_text(size=rel(.85)),
      legend.box.spacing=grid::unit(2,"mm"),legend.margin=margin(2,0,0,0),
      strip.background=element_rect(fill="#ECF2F4",colour=NA),
      strip.text=if(single) element_blank() else element_text(face="bold",colour=ink),
      panel.spacing=grid::unit(4,"mm"),plot.margin=margin(11,13,10,12))
  if(kind %in% c("sample","class","set","feature"))
    p <- p + theme(axis.text.x=element_text(angle=angle,hjust=if(angle) 1 else .5,vjust=if(angle) .5 else 1))
  p
}
