# Local crosswalk v1.1. Source: https://www.lipidmaps.org/data/classification/LM_classification.php
.lm_categories <- c(FA="Fatty Acyls",GL="Glycerolipids",GP="Glycerophospholipids",
  SP="Sphingolipids",ST="Sterol Lipids",PR="Prenol Lipids",SL="Saccharolipids",PK="Polyketides")
.lm_classes <- c(FA01="Fatty Acids and Conjugates",GL02="Diradylglycerols",
  GL03="Triradylglycerols",GP01="Glycerophosphocholines",GP02="Glycerophosphoethanolamines",
  GP03="Glycerophosphoserines",GP04="Glycerophosphoglycerols",GP06="Glycerophosphoinositols",
  GP10="Glycerophosphates",GP12="Glycerophosphoglycerophosphoglycerols",
  SP01="Sphingoid bases",SP02="Ceramides",SP03="Phosphosphingolipids",
  SP05="Neutral glycosphingolipids",ST01="Sterols")
.lm_map <- c(FA="FA01",DG="GL02",TG="GL03",PC="GP01",PCO="GP01",PCP="GP01",LPC="GP01",
  PE="GP02",PEO="GP02",PEP="GP02",LPE="GP02",PS="GP03",LPS="GP03",PG="GP04",LPG="GP04",
  PI="GP06",LPI="GP06",PA="GP10",LPA="GP10",CL="GP12",Sa="SP01",So="SP01",
  Sa1P="SP01",So1P="SP01",Cer="SP02",Cer1P="SP02",SM="SP03",HexCer="SP05",
  GlucCer="SP05",LacCer="SP05",CE="ST01")
.lm_subclasses <- c(GL0201="Diacylglycerols",GL0301="Triacylglycerols",
  GP0102="1-alkyl,2-acylglycerophosphocholines",
  GP0103="1-(1Z-alkenyl),2-acylglycerophosphocholines",
  GP0202="1-alkyl,2-acylglycerophosphoethanolamines",
  GP0203="1-(1Z-alkenyl),2-acylglycerophosphoethanolamines",
  GP0101="Diacylglycerophosphocholines",GP0201="Diacylglycerophosphoethanolamines",
  GP0301="Diacylglycerophosphoserines",GP0401="Diacylglycerophosphoglycerols",
  GP0601="Diacylglycerophosphoinositols",GP1001="Diacylglycerophosphates",
  GP0105="Monoacylglycerophosphocholines",GP0205="Monoacylglycerophosphoethanolamines",
  GP0305="Monoacylglycerophosphoserines",GP0405="Monoacylglycerophosphoglycerols",
  GP0605="Monoacylglycerophosphoinositols",GP1005="Monoacylglycerophosphates",
  SP0105="Sphingoid base 1-phosphates",SP0205="Ceramide 1-phosphates",
  SP0201="N-acylsphingosines (ceramides)",SP0301="Ceramide phosphocholines (sphingomyelins)",
  ST0102="Steryl esters")
.lm_annotate <- function(z) {
  key <- as.character(z$subclass)
  code <- unname(.lm_map[key])
  conflict <- if ("class_conflict" %in% names(z)) z$class_conflict else rep(FALSE,nrow(z))
  code[z$status=="review" | conflict] <- NA_character_
  catcode <- substr(code,1,2)
  sub <- unname(c(SM="SP0301",Cer1P="SP0205",So1P="SP0105",Sa1P="SP0105",CE="ST0102")[key])
  explicit <- z$resolution=="chains" & is.na(z$linkage) & is.na(z$oxygen) &
    !grepl("[OP]-",z$Molecule) & is.na(z$base_prefix)
  di <- explicit & key %in% c("DG","TG","PC","PE","PS","PG","PI","PA")
  lyso <- explicit & key %in% c("LPC","LPE","LPS","LPG","LPI","LPA")
  if (any(di)) sub[di] <- paste0(code[di],"01")
  if (any(lyso)) sub[lyso] <- paste0(code[lyso],"05")
  ether <- z$resolution %in% "chains" & is.na(z$oxygen) & is.na(z$base_prefix) &
    key %in% c("PCO","PCP","PEO","PEP") & z$linkage %in% c("P-","O-") &
    grepl("^[0-9]+:",z$notation2)
  if (any(ether)) sub[ether] <- paste0(code[ether],ifelse(z$linkage[ether]=="P-","03","02"))
  cer <- key %in% "Cer" & z$notation1 %in% c("d18:1","d18:1(4E)") & z$separator %in% "/" &
    is.na(z$oxygen) & grepl("^C?[0-9]+:[0-9]+$",sub("[(].*$","",z$notation2))
  sub[cer] <- "SP0201"
  sub[is.na(code) | z$status!="parsed"] <- NA_character_
  z$LM_category <- unname(.lm_categories[catcode])
  z$LM_category_code <- catcode
  z$LM_main_class <- unname(.lm_classes[code])
  z$LM_class_code <- code
  z$LM_subclass <- unname(.lm_subclasses[sub])
  z$LM_subclass_code <- sub
  z$LM_level <- ifelse(is.na(code),"unassigned",ifelse(is.na(sub),"main_class","subclass"))
  z$LM_source <- rep("LIPID MAPS",nrow(z))
  z$LM_mapping_version <- rep("local-1.2",nrow(z))
  z$Category <- z$LM_category
  z$Main_class <- z$LM_main_class
  z$Subclass <- z$LM_subclass
  z$Category_code <- z$LM_category_code
  z$Main_class_code <- z$LM_class_code
  z$Subclass_code <- z$LM_subclass_code
  z$total_carbons <- z$total_cl
  z$total_double_bonds <- z$total_cs
  z <- .composition(z)
  first <- c("Molecule",.name_fields,"clean_name","Class",.lm_names,"total_carbons","total_double_bonds",
    "linkage_name",.lm_codes,"total_cl","total_cs",paste0("chain",1:4),
    "resolution","status","possible_overlap","LM_level")
  z[,c(first,setdiff(names(z),first)),drop=FALSE]
}

.lm_names <- c("Category","Main_class","Subclass")
.lm_codes <- paste0(.lm_names,"_code")
.lm_fields <- c(.lm_names,.lm_codes,"total_carbons","total_double_bonds","linkage_name",
                "LM_category","LM_main_class","LM_subclass","LM_category_code","LM_class_code","LM_subclass_code")

# Also handle experiments saved by older releases.
.with_lm <- function(x) {
  missing <- setdiff(c(.lm_fields,.composition_fields),names(x))
  if (length(missing) && nrow(x)) {
    a <- annotate_lipids(x$Molecule,"ignore",TRUE)
    for (k in missing) x[[k]] <- a[[k]]
  }
  x
}

#' Count measured features by LIPID MAPS name
#' @param data A character vector, an annotation table or a LipidomicsExperiment.
#' @param level Classification level. Unassigned features are shown separately.
#' @return A bar chart counting rows, including repeats and standards.
#' @examples
#' plot_lipid_counts(c("PC 34:1", "PE 36:2", "PC 36:1"), level = "Class")
#' @export
plot_lipid_counts <- function(data,level=c("Category","Main_class","Subclass","Class")) {
  level <- match.arg(level)
  a <- if(is.data.frame(data)) .with_lm(data) else annotate_lipids(data,"ignore",TRUE)
  v <- as.character(a[[level]])
  if(!length(v)) stop("Missing classification")
  v[is.na(v)] <- "Unassigned"
  counts <- sort(table(v))
  d <- data.frame(label=factor(names(counts),levels=names(counts)),n=as.integer(counts))
  p <- ggplot(d,aes(y=label,x=!!sym("n"))) +
    geom_col(fill=if(.publication()) .style()$neutral else .style()$palette[[1]],width=.66) +
    geom_text(aes(label=!!sym("n")),hjust=-.25,size=3.3) +
    scale_x_continuous(expand=expansion(mult=c(0,.16))) +
    labs(x="Measured features",y=NULL)
  .display_plot(p,paste("Features by",tolower(sub("_"," ",level))),"counts")
}
