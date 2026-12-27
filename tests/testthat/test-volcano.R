test_that("volcano thresholds control lines and labels across contrasts", {
  d <- data.frame(Molecule=letters[1:6],contrast=rep(c("A","B"),each=3),
    logFC=c(-.8,.5,.7,-.5,1.4,0),adj.P.Val=c(.001,.002,.01,.001,.004,.1),Class="PC")
  g <- ggplot2::ggplot_build(plot_results_volcano(d,logFC.cutoff=.5,p.cutoff=.01))$data
  expect_setequal(g[[2]]$xintercept,c(-.5,.5))
  expect_equal(unique(g[[3]]$yintercept),2)
  expect_setequal(g[[4]]$label,c("a","e"))
  expect_setequal(g[[4]]$label,unname(unlist(significant_molecules(d,.01,.5))))
  g <- ggplot2::ggplot_build(plot_results_volcano(d))$data
  expect_setequal(g[[2]]$xintercept,c(-1,1))
  expect_equal(unique(g[[3]]$yintercept),-log10(.05))
  expect_equal(g[[4]]$label,"e")
  expect_length(ggplot2::ggplot_build(plot_results_volcano(d,FALSE))$data,3)
  expect_error(plot_results_volcano(d,logFC.cutoff=-1),"logFC.cutoff")
  expect_error(plot_results_volcano(d,logFC.cutoff=NA_real_),"logFC.cutoff")
  expect_error(plot_results_volcano(d,p.cutoff=0),"p.cutoff")
  expect_error(plot_results_volcano(d,p.cutoff=1.1),"p.cutoff")
  d$AveExpr <- d$logFC
  d$logFC <- NULL
  g <- suppressMessages(ggplot2::ggplot_build(plot_results_volcano(d,p.cutoff=.01)))$data
  expect_equal(unique(g[[2]]$yintercept),2)
  expect_setequal(g[[3]]$label,c("a","b","d","e"))
})
