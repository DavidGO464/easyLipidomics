test_that("reported and inferred bonds are separate and native stays default", {
  x <- c("PC P-16:0/14:0","PE(P-34:1)","PC(P-36:2)","PE(P-40:6)",
         "PE O-36:5","PC O-16:0/18:1","LPC P-16:0","DG P-16:0/18:1",
         "TG O-16:0_18:1_18:2","PC 34:1p","PC 34:1;O")
  a <- annotate_lipids(x,"ignore",TRUE)
  expect_identical(a,annotate_lipids(x,"ignore",TRUE,"native"))
  expect_equal(a$db_shorthand,c(0,1,2,6,5,1,0,1,3,1,1))
  expect_equal(a$db_shorthand,a$total_cs)
  expect_equal(a$db_chain_cc,c(1,2,3,7,5,1,1,2,3,NA,NA))
  expect_equal(a$db_vinyl,c(1,1,1,1,NA,0,1,1,0,NA,0))
  expect_equal(a$linkage_type[5:6],c("unresolved_ether","plasmanyl"))
  expect_equal(which(a$requires_review),c(5,10,11))
  expect_equal(lipid_report(x,"requires_review")$input_row,c(5,10,11))
  expect_true(all(is.na(a$Subclass[7:9])))
  testthat::local_mocked_bindings(.has_rgoslin=function() FALSE,.package="easyLipidomics")
  expect_error(annotate_lipids(x,engine="consensus"),"optional rgoslin")
  expect_identical(a,annotate_lipids(x,"ignore",TRUE))
})

test_that("external and consensus retain provenance, uncertainty and repeats", {
  skip_if_not_installed("rgoslin")
  x <- c("PE(P-34:1)","PC(P-36:2)","PE(P-40:6)","PC P-16:0/14:0","PC 34:1",
         "PC 34:1","PGE2","18:1",NA,"","PC 34:1p")
  a <- annotate_lipids(x,"ignore",TRUE,"consensus")
  expect_equal(a$Molecule,x)
  expect_equal(a$comparison[1:6],c(rep("convention_harmonized",4),rep("agreement",2)))
  expect_equal(a$goslin_db[1:4],c(2,3,7,1))
  expect_equal(a$db_chain_cc[1:4],a$goslin_db[1:4])
  expect_equal(a$comparison[8],"rgoslin_only")
  expect_equal(a$Class[8],"FA")
  expect_true(all(is.na(a$db_chain_cc[c(7,9:11)])))
  expect_true(all(a$requires_review[7:11]))
  b <- annotate_lipids(x,"remove",TRUE,"rgoslin")
  expect_equal(b$input_row,c(1:6,8))
  expect_equal(b$goslin_formula[1],rgoslin::parseLipidNames(x[1])$Sum.Formula)
  mock <- easyLipidomics:::.goslin_table(c("PC 36:2","PC 34:1"))
  mock$goslin_name[2] <- NA_character_
  testthat::local_mocked_bindings(.goslin_table=function(ids) mock,.package="easyLipidomics")
  r <- annotate_lipids(c("PC 34:1","PC 34:2"),"ignore",TRUE,"consensus")
  expect_equal(r$comparison,c("conflict","native_only"))
  expect_true(is.na(r$total_cs[1]))
  expect_equal(r$native_db[1],1)
})

test_that("sets, ranks and figures use the chosen convention", {
  x <- c("PC P-16:0/14:0","PC P-18:0/14:0","PC 34:0","PC 36:0","PE 34:1",
         "PE 36:1","PE 38:2","PE 40:2","PC 38:0")
  d <- as.data.frame(annotate_lipids(x,"ignore",TRUE))
  d$istd[9] <- TRUE
  d$contrast <- "A"
  d$logFC <- c(4,3,-3,-4,1,-2,2,-1,10)
  expect_equal(gen_lipidsets(d)$total_cs_0,x[1:4])
  s <- gen_lipidsets(d,db_convention="chain_cc",stratify_linkage=TRUE)
  expect_equal(s[["Class_PC P-"]],x[1:2])
  expect_equal(s$total_cs_1,x[c(1,2,5,6)])
  expect_false(any(x[9] %in% unlist(s)))
  expect_false("Class_PC P-" %in% names(gen_lipidsets(d,3,stratify_linkage=TRUE)))
  set.seed(43)
  en <- lsea(d,db_convention="chain_cc",stratify_linkage=TRUE,BPPARAM=BiocParallel::SerialParam())
  expect_equal(attr(en,"sets"),s)
  expect_equal(en$size[en$set=="total_cs_1"],4)
  expect_equal(en$padj,stats::p.adjust(en$pval,"BH"))
  expect_equal(attr(en,"de.results")$total_cs,d$total_cs)
  sig <- significant_lipidsets(en)
  expect_error(plot_enrichment(d,sig,"unsat",db_convention="shorthand"),"disagree")
  plots <- list(plot_enrichment(d,sig,"unsat"),
                plot_chain_distribution(d,db_convention="chain_cc",stratify_linkage=TRUE),
                plot_trend(d,"unsat",db_convention="chain_cc",stratify_linkage=TRUE))
  for(p in plots) {
    expect_match(p$labels$x,"including vinyl")
    expect_true(length(suppressMessages(ggplot2::ggplot_build(p))$data)>0L)
  }
})

test_that("base oxygen and vinyl constraints survive projection", {
  a <- annotate_lipids(c("PC P-1:0/18:0","PC O-30:0"),"ignore",TRUE)
  expect_equal(a$status[1],"review")
  expect_equal(a$db_vinyl[2],0)
  data(data_normalized)
  b <- annotate_lipids(data_normalized,"ignore",TRUE)
  expect_true(any(b$Class %in% "SPH"))
  expect_true(all(b$linkage_type[b$Class %in% "SPH"]=="sphingoid_base"))
  skip_if_not_installed("rgoslin")
  x <- c("SM d18:0/16:0","Cer d18:0/C16:0","Cer d18:1/16:0")
  z <- annotate_lipids(x,"ignore",TRUE,"rgoslin")
  expect_equal(z$comparison,rep("agreement",3))
  expect_equal(z$db_chain_cc,c(0,0,1))
})

test_that("concentrated trends do not draw unstable loess curves", {
  d <- data.frame(contrast="A",total_cs=c(rep(0,40),1:5),logFC=sin(1:45))
  p <- plot_trend(d,"unsat")
  expect_equal(nrow(p$layers[[2]]$data),0)
  expect_equal(nrow(p$data),45)
  d$total_cs <- seq_len(nrow(d))
  expect_equal(nrow(plot_trend(d,"unsat")$layers[[2]]$data),45)
})
