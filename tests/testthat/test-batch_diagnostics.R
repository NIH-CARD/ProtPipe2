test_that("batch diagnosis distinguishes categorical and continuous associations", {
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(matrix(1:12,3)),
    colData=S4Vectors::DataFrame(Batch=c("A","A","B","B"), Disease=c("X","X","Y","Y"), Age=c(20,30,20,30)))
  out <- ProtPipe2::diagnose_batch(se,"Batch",c("Disease","Age"))
  expect_equal(out$association_table$association,c(1,0))
  expect_false(out$design_diagnostics$full_rank)
  expect_s3_class(out$heatmap,"ggplot")
  expect_equal(matrix(as.integer(out$count_tables[[1]]),2), matrix(c(2L,0L,0L,2L),2))
  SummarizedExperiment::colData(se)$Disease <- c("X","Y","X","Y")
  expect_true(ProtPipe2::diagnose_batch(se,"Batch","Disease")$design_diagnostics$full_rank)
})

test_that("batch composition and PCA comparison are available", {
  m <- matrix(c(1,3,2,4,5,2,4,7,8,6,9,5),3)
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m),
    colData=S4Vectors::DataFrame(Batch=c("A","A","B","B"),Group=c("X","Y","X","Y")))
  out <- ProtPipe2::diagnose_batch(se,"Batch","Group")
  expect_s3_class(out$composition_plots[[1]],"ggplot")
  expect_equal(out$design_diagnostics$condition_number,1)
  p <- ProtPipe2::compare_batch_pca(se,se,"Batch","Group")
  expect_s3_class(p$before,"ggplot")
  expect_equal(p$pca_before$x,p$pca_after$x)
})
