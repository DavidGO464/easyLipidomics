#' PLS-DA and OPLS-DA diagnostics
#'
#' @param modelo Classification result from mva().
#' @param positivo Positive group. Defaults to the second sorted group for
#' binary models. Omit for multiclass models. OPLS-DA uses the oriented
#' score and PLS-DA VIP colours reflect group means.
#' @param annotation Optional full LIPID MAPS label or Class for VIP rows.
#' @param top Maximum labels or rows per ranking.
#' @param corte VIP reference line, not a filter or significance test.
#' @param tipo VIP ranking, orthogonal comparison or heatmap. For permutations,
#' select the null distribution, label agreement or binary SIMCA-style plot.
#' @param recta Trend anchored at the original point or unconstrained OLS.
#' @details VIP values are extracted from ropls. Only binary OPLS-DA provides
#' the S-plot and orthogonal VIP. Heatmap cells average within-feature z scores
#' across samples in each group. Set permI above zero during fitting to obtain
#' permutations. p_mc uses (1 + exceedances)/(B+1), ties included. p_ropls
#' keeps the engine estimate. The original observation is excluded from the
#' null. Binary absolute correlation is derived from agreement and proportions.
#' The SIMCA-style plot is an independent visualization. Internal diagnostics
#' assume exchangeable samples and do not establish external performance.
#' @return Data functions return data frames. Plot functions return ggplot
#' objects or plotly widgets in interactive mode.
#' @name da_diagnostics
#' @examples
#' data(data_normalized)
#' set.seed(2601)
#' fit <- mva(data_normalized, method="PLS-DA", group_col="group",
#'            groups=c("HighFat_water","NormalDiet_water"), permI=0)
#' head(datos_vip(fit))
#' plot_vip(fit,top=8)
NULL
.check_da <- function(modelo) {
  o <- attr(modelo,"original_object")
  if(!inherits(modelo,"mvaResults") || !modelo$method %in% c("PLS-DA","OPLS-DA") ||
     !methods::is(o,"opls") || !identical(o@typeC,modelo$method))
    stop("A PLS-DA or OPLS-DA model is required")
  o
}
.da_x <- function(o) {
  x <- o@suppLs$xModelMN
  y <- o@suppLs$yMCN
  if(!is.matrix(x)||!is.matrix(y)||!identical(rownames(x),rownames(y))||
     !identical(rownames(x),rownames(o@scoreMN))||!identical(colnames(x),rownames(o@loadingMN))||
     any(!is.finite(x))||anyNA(y)) stop("Cannot align model matrix and labels")
  .ids(rownames(x),"sample")
  .ids(colnames(x),"variable")
  x
}
.da_positive <- function(o,positivo) {
  gr <- sort(unique(as.character(o@suppLs$yMCN[,1])))
  if(length(gr)!=2L){
    if(!is.null(positivo)) stop("Omit positivo for multiclass PLS-DA")
    return(NULL)
  }
  if(is.null(positivo)) return(gr[2])
  if(length(positivo)!=1L||!positivo %in% gr) stop("Unknown positive group")
  as.character(positivo)
}
.da_finish <- function(p) {
  if(.publication()) p <- .paper(p) + theme(legend.title=element_blank())
  if(!.style()$titles) p <- p + labs(title=NULL,subtitle=NULL)
  if(.myDataEnv$interactive) plotly::ggplotly(p) else p
}
.da_text <- function(...) {
  if(!.myDataEnv$interactive && requireNamespace("ggrepel",quietly=TRUE))
    return(ggrepel::geom_text_repel(...))
  args <- list(...)
  args <- args[names(args) %in% c("data","mapping","colour","size")]
  do.call(geom_text,c(args,list(check_overlap=TRUE,vjust=-.65)))
}
#' @rdname da_diagnostics
#' @export
datos_vip_heatmap <- function(modelo){
  o <- .check_da(modelo)
  X <- .da_x(o)
  y <- as.character(o@suppLs$yMCN[,1])
  Z <- scale(X)
  if(any(!is.finite(Z))) stop("Cannot standardize constant features")
  do.call(rbind,lapply(sort(unique(y)),function(gr)
    data.frame(id=colnames(Z),group=gr,mean_z=unname(colMeans(Z[y==gr,,drop=FALSE])))))
}
.vip_heat <- function(modelo,a,desc,corte){
  h <- datos_vip_heatmap(modelo)
  h <- h[h$id %in% a$id,]
  h$label <- factor(a$label[match(h$id,a$id)],levels=levels(a$label))
  gr <- unique(h$group)
  span <- max(corte,a$VIP,.01)
  step <- span*.18
  pos <- span*1.22+seq_along(gr)*step
  h$at <- pos[match(h$group,gr)]
  lim <- max(abs(h$mean_z),.01)
  br <- pretty(c(0,span),4)
  br <- br[br>=0 & br<=span]
  g <- ggplot(a,aes(y=label))+
    geom_col(aes(x=VIP),fill=if(.publication()) .style()$neutral else .style()$palette[1],width=.63,orientation="y")+
    geom_text(aes(x=VIP,label=sprintf("%.2f",VIP)),hjust=-.2,size=2.8)+
    geom_vline(xintercept=corte,linetype=2,linewidth=.36)+
    geom_tile(data=h,aes(x=at,fill=mean_z),width=step*.92,height=.9)+
    scale_fill_gradient2(low=.style()$low,mid="#F3F2EE",high=.style()$high,
      limits=c(-lim,lim),name="Mean z score")+
    scale_x_continuous(breaks=c(br,pos),labels=c(format(br,trim=TRUE),paste0("G",seq_along(gr))),
      expand=expansion(mult=c(0,.04)))+
    .tema_da()+theme(panel.grid.major.y=element_blank(),legend.title=element_text())+
    labs(title=paste(modelo$method,"  /   VIP and relative abundance"),subtitle=desc,
       y=NULL,x="Predictive VIP and group means",
       caption=paste(strwrap(paste(paste0("G",seq_along(gr)," = ",gr),collapse="     "),width=83),collapse="\n"))
  .da_finish(g)
}
#' @rdname da_diagnostics
#' @export
datos_vip <- function(modelo,positivo=NULL){
  o <- .check_da(modelo)
  X <- .da_x(o)
  y <- as.character(o@suppLs$yMCN[,1])
  positivo <- .da_positive(o,positivo)
  id <- colnames(X)
  idx <- match(id,rownames(modelo$row_data))
  if(anyNA(idx)) stop("Unmatched feature IDs")
  groups <- sort(unique(y))
  if(modelo$method=="OPLS-DA") {
    d <- datos_splot(modelo,positivo)
  } else {
    d <- data.frame(id=id,Molecule=as.character(modelo$row_data$Molecule[idx]),
        Class=as.character(modelo$row_data$Class[idx]),p=NA_real_,pcorr=NA_real_,
        covariance=NA_real_,positive=NA_character_,negative=NA_character_)
    if(length(groups)==2) {
      d$positive <- positivo
      d$negative <- setdiff(groups,positivo)
    }
  }
  d$side <- NA_character_
  if(length(groups)==2) {
    direction <- if(modelo$method=="OPLS-DA") d$p else
       colMeans(X[y==positivo,,drop=FALSE])-colMeans(X[y!=positivo,,drop=FALSE])
    d$side <- ifelse(direction>0,d$positive,ifelse(direction<0,d$negative,"Neutral"))
  }
  d$loading1 <- unname(o@loadingMN[,1])
  for(k in intersect(c(.name_fields,.lm_fields,"total_cl","total_cs"),names(modelo$row_data)))
    d[[k]] <- modelo$row_data[[k]][idx]
  extraer <- function(ortho){
    v <- ropls::getVipVn(o,orthoL=ortho)
    if(anyDuplicated(names(v)) || !all(d$id %in% names(v)) || any(!is.finite(v[d$id])) ||
       any(v[d$id]<0)) stop("VIP no disponible o sin correspondencia de identificadores.")
    unname(v[d$id])
  }
  d <- .with_lm(d)
  d$VIP <- extraer(FALSE)
  d$VIP_ortho <- if(modelo$method=="OPLS-DA") extraer(TRUE) else NA_real_
  d$label <- d$Molecule
  dup <- duplicated(d$label)|duplicated(d$label,fromLast=TRUE)
  d$label[dup] <- sprintf("%s [%s]",d$label[dup],d$id[dup])
  d$label <- make.unique(d$label)
  d <- d[order(-d$VIP,d$id),]
  rownames(d) <- NULL
  d
}
#' @rdname da_diagnostics
#' @export
plot_vip <- function(modelo,positivo=NULL,top=15,corte=1,tipo=c("ranking","ortogonal","heatmap"),annotation=NULL){
  tipo <- match.arg(tipo)
  d <- datos_vip(modelo,positivo)
  if(!is.null(annotation)) {
    annotation <- match.arg(annotation,c(.lm_names,"Class"))
    nm <- as.character(d[[annotation]])
    nm[is.na(nm)] <- "Unassigned"
    d$label <- paste(d$label,nm,sep="  |  ")
  }
  if(!is.numeric(top)||length(top)!=1||!is.finite(top)||top<1||top!=floor(top)||
     !is.numeric(corte)||length(corte)!=1||!is.finite(corte)||corte<0) stop("Revisa top y corte.")
  if (tipo=="ortogonal" && modelo$method!="OPLS-DA") stop("Orthogonal VIP requires OPLS-DA")
  binary <- !all(is.na(d$side))
  if(!binary) d$side <- "Predictive"
  pal <- if(!binary) c(Predictive=.style()$palette[1]) else setNames(c(.style()$low,.style()$high,.style()$neutral),c(d$negative[1],d$positive[1],"Neutral"))
  desc <- sprintf("%d of %d features with predictive VIP > %g",sum(d$VIP>corte),nrow(d),corte)
  if(tipo!="ortogonal"){
    a <- head(d,top)
    a$label <- factor(a$label,levels=rev(a$label))
    if(tipo=="heatmap") return(.vip_heat(modelo,a,desc,corte))
    return(.da_finish(ggplot(a,aes(VIP,label))+
      geom_col(aes(fill=side),width=.64)+
      geom_vline(xintercept=corte,linetype="22",linewidth=.45,colour="#182D3B")+
      geom_text(aes(label=sprintf("%.2f",VIP)),hjust=-.23,size=3.05,colour="#182D3B")+
      scale_fill_manual(values=pal)+
      scale_x_continuous(expand=expansion(mult=c(0,.12)))+
      .tema_da()+theme(panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour="#E4EAEE",linewidth=.25))+
      labs(title=paste(modelo$method,"  /   Predictive VIP"),subtitle=sprintf("Top %d     |     %s",nrow(a),desc),
           x="Variable importance in projection",y=NULL,
           caption=if(!binary) "Multiclass VIP has no unique direction." else if(modelo$method=="PLS-DA") "Colour indicates the group with the higher mean signal." else "Colour indicates the side of the predictive component.")))
  }
  # Select up to top distinct positions from the union of both rankings.
  idx <- unique(c(head(order(-d$VIP),top),head(order(-d$VIP_ortho),top)))
  lab <- d; lab$label[-idx] <- ""
  g <- ggplot(d,aes(VIP,VIP_ortho))+
    geom_vline(xintercept=corte,linetype="22",colour="#728699",linewidth=.4)+
    geom_hline(yintercept=corte,linetype="22",colour="#728699",linewidth=.4)+
    geom_point(aes(fill=side),shape=21,size=2.45,alpha=.8,colour="white",stroke=.2)+
    scale_fill_manual(values=pal)+
    .da_text(data=lab,mapping=aes(label=label),seed=46,size=2.9,colour="#193449",box.padding=.5,point.padding=.32,
                             min.segment.length=0,max.overlaps=Inf,segment.colour="#788D9E")+
    scale_y_continuous(expand=expansion(mult=c(.04,.13)))+
    scale_x_continuous(expand=expansion(mult=c(.08,.15)))+
    .tema_da()+labs(title=paste(modelo$method,"  /   Predictive and orthogonal VIP"),subtitle=desc,
      x="Predictive VIP",y="Orthogonal VIP",caption="Dashed lines mark the reference on each axis. Colour indicates predictive direction.")
  .da_finish(g)
}
.modelo_da <- function(modelo) {
  obj <- attr(modelo,"original_object")
  if(!identical(modelo$method,"OPLS-DA") || !methods::is(obj,"opls") ||
     ncol(obj@scoreMN)!=1 || length(unique(obj@suppLs$y))!=2)
    stop("Se requiere un modelo binario OPLS-DA de easyLipidomics con objeto ropls.")
  obj
}
.tema_da <- function(){
 theme_classic(base_size=.style()$size,base_family=.style()$font)+
 theme(plot.title=element_text(size=15,face="bold",colour="#142F44",margin=margin(b=5)),
       plot.title.position="plot",plot.caption.position="plot",
       plot.subtitle=element_text(size=10,colour="#3D5D70",margin=margin(b=9)),
       plot.caption=element_text(hjust=0,size=8.5,colour="#425D70",margin=margin(t=9)),
       axis.title=element_text(colour="#1A3448"),axis.text=element_text(colour="#263F50",size=9),
       panel.grid.major.y=if(!.style()$grid) element_blank() else element_line(colour="#E4EAEE",linewidth=.28),
       axis.line=element_line(linewidth=.32,colour="#405B6E"),axis.ticks=element_line(linewidth=.28),
       strip.background=element_rect(fill="#EAF1F4",colour=NA),strip.text=element_text(face="bold"),
       panel.spacing=grid::unit(6,"mm"),legend.position=.style()$legend,legend.title=element_blank(),
       plot.margin=margin(12,16,10,13))
}
#' @rdname da_diagnostics
#' @export
datos_splot <- function(modelo, positivo=NULL) {
 o <- .modelo_da(modelo)
 positivo <- .da_positive(o,positivo)
 X <- o@suppLs$xModelMN
 t1 <- o@scoreMN[,1]
 y <- o@suppLs$yMCN
 ids <- colnames(X)
 if(!is.matrix(X)||is.null(ids)||anyDuplicated(ids)||is.null(rownames(X))||
    !identical(rownames(X),names(t1))||!identical(rownames(X),rownames(y))||
    !identical(ids,rownames(o@loadingMN))||any(!is.finite(X))||any(!is.finite(t1))||
    sd(t1)==0||any(apply(X,2,sd)==0)) stop("Revisa alineaci\u00f3n, varianza o valores ausentes.")
 y <- as.character(y[,1])
 if(length(positivo)!=1 || !positivo %in% y) stop("Indica el grupo del lado positivo.")
 idx <- match(ids,rownames(modelo$row_data))
 if(anyNA(idx)) stop("Identificadores de variables sin correspondencia.")
 signo <- sign(mean(t1[y==positivo])-mean(t1[y!=positivo]))
 if(!is.finite(signo)||signo==0) stop("No se puede orientar el eje por grupo.")
 t1 <- t1*signo
 p <- signo*o@loadingMN[,1]
 if(max(abs(p-as.vector(cov(X,t1)/var(t1))))>1e-6)
   stop("Las cargas no coinciden con la matriz escalada. Revisar este modelo.")
 data.frame(id=ids,Molecule=as.character(modelo$row_data$Molecule[idx]),
            Class=as.character(modelo$row_data$Class[idx]),p=unname(p),
            pcorr=as.vector(cor(X,t1)),covariance=as.vector(cov(X,t1)),
            positive=positivo,negative=setdiff(unique(y),positivo))
}
#' @rdname da_diagnostics
#' @export
plot_splot <- function(modelo,positivo=NULL,top=3) {
 d <- datos_splot(modelo,positivo)
 if(length(top)!=1 || !is.finite(top)||top<0||top!=floor(top)) stop("top debe ser entero no negativo")
 sc <- .modelo_da(modelo)@suppLs$scaleC
 if(identical(sc,"standard")) message("Con varianza unitaria la relaci\u00f3n puede ser lineal.")
 # Una etiqueta por posici\u00f3n. Orden de las etiquetas por carga absoluta.
 d$tag <- d$Molecule
 key <- sprintf("%.12g/%.12g",d$p,d$pcorr)
 d$tag <- ave(d$tag,key,FUN=function(x)paste(unique(x),collapse=" / "))
 a <- d[!duplicated(key),]
 a <- a[order(-abs(a$p)),]
 lab <- rbind(head(a[a$p<0,],top),head(a[a$p>0,],top))
 mx <- max(abs(d$p))
 g <- ggplot(d,aes(p,pcorr))+
   geom_hline(yintercept=0,linewidth=.35,colour="#94A5AF")+
   geom_vline(xintercept=0,linewidth=.35,colour="#94A5AF")+
   geom_point(aes(fill=pcorr),shape=21,size=2.6,stroke=.24,colour="white",alpha=.94)+
   scale_fill_gradient2(low=.style()$low,mid=if(.publication()) "#EEEEEE" else .style()$neutral,high=.style()$high,limits=c(-1,1),guide="none")+
   scale_y_continuous(breaks=seq(-1,1,.5),limits=c(-1.08,1.08))+
   scale_x_continuous(expand=expansion(mult=.21))+
   labs(title="OPLS-DA   /   S-plot",subtitle=sprintf("%s  (\u2212)     vs.     %s  (+)",d$negative[1],d$positive[1]),
        x="Predictive loading  p[1]",y="Correlation  p(corr)[1]",
        caption=sprintf("%s scaling     |     %d features     |     Labels ranked by absolute loading per side",sc,nrow(d)))+
   .tema_da()
 if(nrow(lab)) g <- g + .da_text(data=lab,mapping=aes(label=tag),
    seed=31,colour="#1C3549",size=2.9,segment.color="#6E8491",segment.size=.3,
    box.padding=.55,point.padding=.4,nudge_y=-sign(lab$p)*.42,nudge_x=sign(lab$p)*mx*.055,
    max.overlaps=Inf,min.segment.length=0)
 .da_finish(g)
}
#' @rdname da_diagnostics
#' @export
datos_perm <- function(modelo){
 o <- .check_da(modelo)
 m <- o@suppLs$permMN
 cols <- c("R2Y(cum)","Q2(cum)")
 if(!is.matrix(m)||nrow(m)<2) stop("Vuelve a ajustar mva() con permI > 0.")
 if(!all(c(cols,"sim")%in%colnames(m))||any(!is.finite(m[,c(cols,"sim")]))||
    m[1,"sim"]!=1 || !isTRUE(all.equal(as.numeric(m[1,cols]),as.numeric(o@summaryDF[1,cols]),tolerance=1e-7))||
    !is.character(o@suppLs$yMCN)||any(m[,"sim"]<0|m[,"sim"]>1))
    stop("No se reconoce la salida de permutaciones o hay valores no finitos.")
 b <- nrow(m)-1
 do.call(rbind,lapply(seq_along(cols),function(i){
   x <- m[,cols[i]]
   k <- sum(x[-1]>=x[1])
   data.frame(iter=0:b,metric=c("R\u00b2Y","Q\u00b2")[i],value=x,agreement=m[,"sim"],
              exceed=k,p_mc=(k+1)/(b+1),p_ropls=o@summaryDF[[c("pR2Y","pQ2")[i]]][1])
 }))
}
#' @rdname da_diagnostics
#' @export
plot_permutaciones <- function(modelo,tipo=c("distribucion","similitud","simca"),recta=c("anclada","libre")){
 tipo <- match.arg(tipo)
 if(tipo=="simca") return(plot_perm_simca(modelo,match.arg(recta)))
 d <- datos_perm(modelo)
 d$metric <- factor(d$metric,levels=c("R\u00b2Y","Q\u00b2"))
 obs <- subset(d,iter==0)
 nul <- subset(d,iter>0)
 b <- nrow(nul)/2
 txt <- paste(sprintf("%s = %.3f    (P = %.4g)",obs$metric,obs$value,obs$p_mc),collapse="        ")
 pal <- c("R\u00b2Y"="#196C96","Q\u00b2"="#B74821")
 if(.publication()) pal[] <- c(.style()$low,.style()$high)
 g <- ggplot(nul)+.tema_da()+labs(title=paste(modelo$method,"  /   Label permutations"),subtitle=txt,
    caption=sprintf("%d permutations     |     Upper-tail P = (1 + exceedances) / %d",b,b+1))
 out <- if(tipo=="distribucion") {
   g + geom_histogram(aes(value,fill=metric),bins=28,colour="white",linewidth=.24)+
     geom_vline(data=obs,aes(xintercept=value),colour="#152F45",linewidth=.7,linetype="22")+
     facet_wrap(~metric,scales="free_x",nrow=1)+scale_fill_manual(values=pal,guide="none")+
     scale_y_continuous(expand=expansion(mult=c(0,.08)))+
     labs(x="Model statistic     /     Dashed line: observed model",y="Permutation count")
 } else {
   g + facet_wrap(~metric,ncol=1) + geom_hline(yintercept=0,colour="#8196A1",linewidth=.32)+
     geom_point(aes(agreement,value,colour=metric),alpha=.19,size=1.7)+
     geom_point(data=obs,aes(agreement,value,fill=metric),shape=23,colour="#163042",size=4)+
     scale_colour_manual(values=pal,guide="none")+scale_fill_manual(values=pal,guide="none")+
     scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2))+
     labs(x="Fraction of unchanged labels     /     Diamonds: observed model",y="Cumulative statistic")
 }
 .da_finish(out)
}
# Pearson correlation for binary labels with fixed margins.
.corr_binaria <- function(acuerdo,prop) {
  if(!is.finite(prop)||prop<=0||prop>=1) stop("Se requieren dos clases.")
  r <- 1-(1-acuerdo)/(2*prop*(1-prop))
  if(any(!is.finite(r))||any(abs(r)>1+1e-8)) stop("Similitud incompatible con etiquetas binarias.")
  pmax(-1,pmin(1,r))
}
#' @rdname da_diagnostics
#' @export
datos_simca <- function(modelo,recta=c("anclada","libre")){
  recta <- match.arg(recta)
  d <- datos_perm(modelo)
  y <- .check_da(modelo)@suppLs$yMCN[,1]
  if(length(unique(y))!=2 || anyNA(y)) stop("Se requieren dos grupos completos.")
  d$r <- .corr_binaria(d$agreement,mean(y==y[1]))
  d$x <- abs(d$r)
  d$metric <- factor(d$metric,levels=c("R\u00b2Y","Q\u00b2"))
  d$intercept <- d$slope <- NA_real_
  for (k in levels(d$metric)) {
    i <- d$metric==k
    x <- d$x[i]; z <- d$value[i]
    if(length(unique(x))<2) stop("Variaci\u00f3n insuficiente para la regresi\u00f3n.")
    if(recta=="anclada") {
      b <- sum((x-1)*(z-z[1]))/sum((x-1)^2)
      a <- z[1]-b
    } else {
      f <- coef(lm(z~x)); a <- f[1]; b <- f[2]
    }
    d$intercept[i] <- a
    d$slope[i] <- b
  }
  d
}
#' @rdname da_diagnostics
#' @export
plot_perm_simca <- function(modelo,recta=c("anclada","libre")){
  recta <- match.arg(recta)
  d <- datos_simca(modelo,recta)
  o <- subset(d,iter==0)
  a <- subset(d,iter>0)
  pal <- c("R\u00b2Y"="#158354","Q\u00b2"="#2558A9")
  if(.publication()) pal[] <- c(.style()$low,.style()$high)
  g <- ggplot(a,aes(x,value,colour=metric))+
    geom_hline(yintercept=0,linewidth=.32,colour="#8495A3")+
    geom_point(aes(shape=metric),size=1.85,alpha=.22,stroke=.1)+
    geom_segment(data=o,aes(x=0,xend=1,y=intercept,yend=intercept+slope),
                 linewidth=.69,linetype="32",show.legend=FALSE)+
    geom_point(data=o[1,,drop=FALSE],shape=1,size=5.1,stroke=1.2,show.legend=FALSE)+
    geom_point(data=o[2,,drop=FALSE],shape=15,size=2.7,show.legend=FALSE)+
    scale_colour_manual(values=pal)+scale_shape_manual(values=c(16,15))+
    guides(colour=guide_legend(override.aes=list(alpha=1,size=3)))+
    scale_x_continuous(breaks=seq(0,1,.2),labels=function(x)paste0(round(x*100),"%"),
                       expand=expansion(mult=c(.018,.04)))+
    scale_y_continuous(breaks=seq(-2,1,.5),expand=expansion(mult=c(.045,.08)))+
    .tema_da()+theme(legend.position=.style()$legend,legend.justification="left",legend.margin=margin(0,0,0,0))+
    labs(title=paste(modelo$method,"  /   Permutation test"),
      subtitle=sprintf("Intercepts     R\u00b2Y = %.3f       Q\u00b2 = %.3f                   Observed     R\u00b2Y = %.3f       Q\u00b2 = %.3f",
         o$intercept[1],o$intercept[2],o$value[1],o$value[2]),
      x="Absolute correlation with original class labels",y="Cumulative R\u00b2Y and Q\u00b2",
      caption=sprintf("%d permutations    |    %s    |    Monte Carlo P: R\u00b2Y %.3g, Q\u00b2 %.3g",
       nrow(a)/2,if(recta=="anclada")"Lines anchored at observed scores" else "Unconstrained regression",o$p_mc[1],o$p_mc[2]))
  .da_finish(g)
}
utils::globalVariables(c("tag","pcorr","p","iter","metric","value","agreement","x","intercept",
  "slope","VIP","VIP_ortho","label","side","mean_z","at"))
