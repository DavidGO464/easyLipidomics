test_that("pivoted and long Skyline exports map the same samples and transitions",{
  ids <- c("PC 34:1","PC 34:1","PE 32:0")
  wide <- data.frame(Peptide=ids,Product.Mz=1:3,
    "S1 Area"=c(3,5,9),"S2 Area"=c(2,4,8),check.names=FALSE)
  long <- data.frame(Peptide=rep(ids,2),Product.Mz=rep(1:3,2),
    Replicate=rep(c("S1","S2"),each=3),Area=c(3,5,9,2,4,8))
  x <- read_skyline(wide)
  y <- read_skyline(long)
  expect_equal(assay(x),assay(y))
  meta <- data.frame(Sample=c("S2","S1"),diet=c("B","A"))
  x <- add_sample_annotation(x,meta)
  expect_equal(as.character(x$diet),c("A","B"))
  expect_error(add_sample_annotation(x,meta[1,,drop=FALSE]),"sample")
  expect_equal(unname(assay(summarize_transitions(x,"average"))),matrix(c(4,9,3,8),2))
  expect_equal(unname(assay(summarize_transitions(y,"max"))),matrix(c(5,9,4,8),2))
  wide[1:2,"S1 Area"] <- NA_real_
  expect_true(is.na(assay(summarize_transitions(read_skyline(wide),"average"))[1,1]))
})

test_that("ellipse stays on the requested contour and closes",{
  z <- .score_boundary(4,2,1,-3)$data
  expect_equal(((z$horizontal-1)/4)^2+((z$vertical+3)/2)^2,rep(1,nrow(z)))
  expect_equal(range(z$horizontal),c(-3,5))
  expect_equal(range(z$vertical),c(-5,-1))
})

test_that("mva records imputation and sample identities",{
  data(data_normalized)
  d <- data_normalized[,1:10]
  assay(d,"Area")[1,2] <- NA_real_
  fit <- mva(d,method="PCoA",exclude=colnames(d)[1])
  expect_identical(fit$preprocessing$excluded_samples,colnames(d)[1])
  expect_equal(fit$preprocessing$imputed,1)
  expect_equal(nrow(fit$scores),9)
  expect_equal(nrow(mva(d,method="PCoA",exclude=NULL)$scores),10)
})

test_that("both diagnostic interfaces agree",{
  data(data_normalized)
  set.seed(2601)
  g <- c("HighFat_water","NormalDiet_water")
  fit <- mva(data_normalized,method="OPLS-DA",group_col="group",groups=g,permI=9)
  expect_equal(vip_data(model=fit,positive_class=g[1]),datos_vip(modelo=fit,positivo=g[1]))
  expect_equal(splot_data(fit),datos_splot(modelo=fit))
  expect_equal(simca_data(fit,"free"),datos_simca(fit,recta="libre"))
  expect_equal(plot_permutation(fit,"similarity")$data,plot_permutaciones(fit,"similitud")$data)
  expect_equal(plot_vip(fit,type="orthogonal")$data,plot_vip(modelo=fit,tipo="ortogonal")$data)
  expect_error(plot_vip(fit,cutoff=1,corte=2),"only cutoff")
})
