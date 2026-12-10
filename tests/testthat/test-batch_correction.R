test_that("batch correction rejects confounded and missing designs", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(matrix(seq_len(12), 3)))
  SummarizedExperiment::colData(se)$Batch <- c("A", "A", "B", "B")
  SummarizedExperiment::colData(se)$Group <- c("X", "X", "Y", "Y")
  expect_error(ProtPipe2::batch_correct(se, "Batch", "Group"), "confounded")
  SummarizedExperiment::colData(se)$Group[1] <- NA_character_
  expect_error(ProtPipe2::batch_correct(se, "Batch", "Group"), "complete")
  expect_error(ProtPipe2::batch_correct(se[, 1:2], "Batch", NULL), "two batches")
})

test_that("balanced batch correction matches limma and preserves group effects", {
  group <- factor(rep(c("C","T"),each=4))
  batch <- factor(rep(c("A","A","B","B"),2))
  m <- rbind(10+3*(group=="T")+5*(batch=="B"),
             20+2*(group=="T")-4*(batch=="B"))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m),
    colData=S4Vectors::DataFrame(Group=group,Batch=batch))
  result <- SummarizedExperiment::assay(ProtPipe2::batch_correct(se,"Batch","Group"))
  expected <- limma::removeBatchEffect(m,batch=batch,design=stats::model.matrix(~group))
  expect_equal(result,unname(expected),tolerance=1e-10)
  expect_equal(rowMeans(result[,group=="T"])-rowMeans(result[,group=="C"]),c(3,2))
  expect_equal(rowMeans(result[,batch=="B"])-rowMeans(result[,batch=="A"]),c(0,0),tolerance=1e-10)
})
