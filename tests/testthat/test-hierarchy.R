test_that("full LIPID MAPS names and legacy columns coexist", {
  x <- c("PC P-16:0/14:0","plasmenylPC (16:0/14:0)","plasmanylPC(16:0/14:0)",
         "PE O-16:0/18:1","plasmenylPE (16:0/18:1)","PC 16:0/14:0","PC O-30:0","bad")
  a <- annotate_lipids(x,"ignore",TRUE)
  expect_identical(a$Molecule,x)
  expect_identical(a$Subclass_code,c("GP0103","GP0103","GP0102","GP0202","GP0203","GP0101",NA,NA))
  expect_identical(a$Category,a$LM_category)
  expect_identical(a$Main_class,a$LM_main_class)
  expect_identical(a$Subclass,a$LM_subclass)
  expect_identical(a$Subclass[1],"1-(1Z-alkenyl),2-acylglycerophosphocholines")
  expect_equal(a$total_carbons[1:3],rep(30,3))
  expect_equal(a$total_double_bonds[1:3],rep(0,3))
  expect_equal(a$linkage_name[1:3],c("Plasmenyl","Plasmenyl","Plasmanyl"))
  expect_identical(a$Class[1:3],rep("PC",3))
  expect_equal(sum(plot_lipid_counts(a,"Subclass")$data$n),8)
  b <- gen_lipidsets(x[1:6],1,collections="Main_class")
  expect_length(b[["Main_class_Glycerophosphocholines"]],4)
  data(data_normalized)
  expect_true(all(.lm_names %in% names(rowData(data_normalized))))
  expect_identical(rowData(data_normalized)$Category,rowData(data_normalized)$LM_category)
})
test_that("rank resolution isolates contrasts, handles ties and exposes conflicts",{
  d <- data.frame(contrast=c("a","a","a","b","b","c","c"),
    Molecule="PC 30:0",logFC=c(-5,1,2,-3,-1,-4,4),P.Value=.2)
  cases <- list(max=c(2,-1,4),max_abs=c(-5,-3,-4),mean=c(-2/3,-2,0),median=c(1,-2,0))
  for(m in names(cases)){
    expect_warning(x <- .rank_rows(d,m,"logFC"),"opposite")
    expect_equal(x$data$logFC,cases[[m]])
    expect_equal(sum(x$audit$opposite),2)
    expect_equal(sum(x$audit$abs_tie),1)
    expect_false("P.Value" %in% names(x$data))
  }
  expect_error(.rank_rows(d,"error","logFC"),"duplicate")
  expect_error(.rank_rows(d,"mean","P.Value"),"logFC")
  expect_error(lsea(d,duplicates="ma"),"strategy")
})
test_that("enrichment uses one resolved ranking per name with named collections",{
  d <- annotate_lipids(c("PC 30:1","PC 32:1","PE 34:2","PE 36:3","TG 52:2","TG 54:4"))
  d$contrast <- "A"
  d$logFC <- c(-5,2,1,-1,3,-2)
  d <- rbind(d,transform(d[1,],logFC=-1))
  expect_error(lsea(d),"duplicate")
  set.seed(13)
  fit <- suppressWarnings(lsea(d,duplicates="median",collections="Main_class",
      nperm=100,BPPARAM=BiocParallel::SerialParam()))
  expect_identical(attr(fit,"de.results"),d)
  expect_equal(attr(fit,"duplicate_report")$resolved,-3)
  expect_equal(nrow(attr(fit,"ranked_data")),6)
  expect_true("Main_class_Glycerophosphocholines" %in% fit$set)
  expect_equal(nrow(plot_enrichment(attr(fit,"ranked_data"),list(),annotation="Main_class")$data),6)
  d$Main_class[7] <- "other"
  expect_error(lsea(d,duplicates="mean"),"Conflicting")
})
