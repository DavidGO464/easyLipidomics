test_that("shared styling preserves computations and respects user options",{
  data(data_normalized)
  d <- data_normalized[1:10,1:10]
  old <- options(easyLipidomics.style=lipid_style(titles=FALSE,low="purple",max_labels=6))
  on.exit(options(old))
  p <- plot_samples(d)
  expect_null(p$labels$title)
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]),10)
  expect_length(.sparse(1:100),6)
  expect_error(lipid_style(size=-1))
  expect_error(lipid_style(legend="wrong"))
  expect_equal(nrow(ggplot2::ggplot_build(plot_molecules(d))$data[[1]]),10)
  r <- de_analysis(data_normalized,HighFat_water-NormalDiet_water)
  z <- ggplot2::ggplot_build(plot_results_volcano(r,top.labels=2))$data
  expect_equal(z[[1]]$x,r$logFC)
  expect_equal(z[[1]]$y,-log10(r$adj.P.Val))
  expect_equal(sum(lengths(strsplit(z[[4]]$label,"\n"))),4)
  expect_equal(sum(lengths(strsplit(ggplot2::ggplot_build(plot_results_volcano(r,top.labels=Inf))$data[[4]]$label,"\n"))),
               sum(abs(r$logFC)>1 & r$adj.P.Val<.05))
})
