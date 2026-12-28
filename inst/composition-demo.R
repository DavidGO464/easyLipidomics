# easyLipidomics 1.8.0. Run in a fresh session from a writable directory.
library(easyLipidomics)
stopifnot(packageVersion("easyLipidomics") >= "1.8.0")
folder <- system.file("extdata",package="easyLipidomics")
raw <- read_skyline(list.files(folder,"data.csv$",full.names=TRUE))
raw <- add_sample_annotation(raw,file.path(folder,"clin.csv"))
lipids <- standardize_lipids(summarize_transitions(raw,"average"))
old <- set_lipid_theme("publication",size=12,palette=c(
  PC="#245DBD",PE="#009178",Cer="#D26928",SM="#8555AA",LPC="#CF3868",
  PI="#009DC5",LPE="#C19A23",PG="#6D879D",SPH="#424963"))
classes <- c("PC","PE","Cer")
p <- plot_lipid_composition(lipids,duplicates="exclude",metric="both")
q <- plot_lipid_bubble(lipids,duplicates="exclude",metric="both",classes=classes)
r <- plot_lipid_composition(lipids,duplicates="exclude",metric="both",type="stacked",group_col="group")
s <- plot_lipid_bubble(lipids,duplicates="exclude",metric="relative_signal",classes=classes,group_col="group")
figures <- list(composition=p,bubbles=q,groups=r,group_bubbles=s)
for(nm in names(figures)) {
  fig <- figures[[nm]]
  if(interactive()) print(fig)
  ggplot2::ggsave(paste0(nm,".png"),fig,width=12,
    height=switch(nm,composition=5,bubbles=7,groups=5,group_bubbles=11),dpi=180)
  write.csv(fig$data,paste0(nm,".csv"),row.names=FALSE)
}
audit <- attr(p,"audit")
print(audit$excluded_rows)
print(audit$review_rows)
options(old)
