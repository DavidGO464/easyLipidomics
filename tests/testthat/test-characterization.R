.profile_example <- function() {
  x <- as_lipidomics_experiment(matrix(c(9,0,1,0,10,90,4,1,5,1,5,4,9,9,9,1,1,1),
    3,dimnames=list(c("PC 34:1","PC 36:2","PE 32:0"),paste0("S",1:6))))
  x$group <- c("A","A","B","B","QC","blank")
  x
}

test_that("richness counts the union and signal weights samples equally",{
  x <- .profile_example()
  d <- plot_lipid_composition(x,"both",group_col="group",return_data=TRUE)
  a <- subset(d,metric=="Richness" & group=="A" & label=="PC")
  expect_equal(a$count,2)
  expect_equal(a$richness_pct,200/3)
  expect_equal(a$relative_signal,50)
  expect_equal(attr(d,"audit")$samples,paste0("S",1:4))
  expect_equal(nrow(d),8)
  b <- plot_lipid_bubble(x,"both",group_col="group",return_data=TRUE)
  expect_equal(subset(b,Class=="PC" & group=="B" & db==1 & metric=="Relative signal")$value,
               50*(4/5+1/6))
  expect_true(all(subset(b,Class=="PE")$relative_signal==100))
  expect_equal(nrow(plot_lipid_composition(x,top_n=1,return_data=TRUE)),2)
  expect_error(plot_lipid_bubble(x,classes="TG"),"eligible")
  expect_error(plot_lipid_composition(x,group_col="other"),"group_col")
})

test_that("measurement scale, missing data and zero denominators are guarded",{
  x <- .profile_example()
  assay(x,"Area") <- assay(x,"Area")+1
  orig <- plot_lipid_composition(x,"both",return_data=TRUE)
  assay(x,"Area") <- log2(assay(x,"Area"))
  x <- set_logged(x,"Area",TRUE)
  expect_error(plot_lipid_composition(x),"Logged")
  expect_equal(plot_lipid_composition(x,"both",backtransform=TRUE,return_data=TRUE),orig)
  x <- .profile_example()
  assay(x,"Area")[1,2] <- NA_real_
  expect_error(plot_lipid_composition(x),"Missing")
  expect_equal(sum(plot_lipid_composition(x,missing_values="exclude",return_data=TRUE)$count),2)
  assay(x,"Area")[1,2] <- -1
  expect_error(plot_lipid_composition(x),"nonnegative")
  assay(x,"Area")[1,2] <- Inf
  expect_error(plot_lipid_composition(x),"finite")
  assay(x,"Area")[,2] <- 0
  expect_error(plot_lipid_bubble(x,"both"),"Undefined")
  expect_error(plot_lipid_composition(x,backtransform=TRUE),"logged")
})

test_that("overlap, standards, and vinyl count are explicit",{
  x <- as_lipidomics_experiment(matrix(1:10,5,dimnames=list(c("PC 34:1","PC 16:0/18:1",
    "PC P-16:0/14:0","PE 36:0","PI 36:0"),c("s1","s2"))))
  rowData(x)$istd[5] <- TRUE
  expect_error(plot_lipid_composition(x),"overlapping")
  b <- plot_lipid_bubble(x,duplicates="exclude",return_data=TRUE)
  expect_equal(b$db[b$Class=="PC"],0)
  expect_equal(attr(b,"audit")$excluded_rows,c(1L,2L,5L))
  y <- plot_lipid_bubble(x,duplicates="exclude",db_convention="chain_cc",return_data=TRUE)
  expect_equal(y$db[y$Class=="PC"],1)
})

test_that("both presets and all layouts build with paired metrics",{
  x <- .profile_example()
  old <- options("easyLipidomics.style")
  on.exit(options(old))
  for(style in c("publication","default")){
    set_lipid_theme(style)
    for(type in c("bar","stacked","pie","donut")){
      p <- plot_lipid_composition(x,"both",type,group_col="group")
      expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout),if(type=="stacked") 2 else 4)
    }
    p <- plot_lipid_bubble(x,"both",group_col="group")
    expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout),8)
  }
})
