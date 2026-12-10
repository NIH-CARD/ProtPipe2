test_that("missingness tracking survives preprocessing and export", {
  m <- matrix(c(10,20,30,40, 12,NA,33,42, 15,25,36,45,
                17,27,39,48, 20,30,42,51, 22,32,45,54), 4,
              dimnames=list(paste0("P",1:4),paste0("S",1:6)))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(abundance=m),
    colData=S4Vectors::DataFrame(Group=rep(c("C","T"),each=3),
      Batch=c("A","B","A","B","A","B")))
  mask <- function(x) SummarizedExperiment::assays(x)[["protpipe_missing_mask"]]
  out <- ProtPipe2::impute_mean(se)
  expect_equal(mask(out),is.na(m))
  expect_equal(mask(out[c(2,4),c(2,5)]),is.na(m[c(2,4),c(2,5)]))
  expect_equal(mask(ProtPipe2::impute(out,0)),mask(out))
  expect_equal(mask(ProtPipe2::exclude_samples(out,"S2")),mask(out)[,-2,drop=FALSE])
  expect_equal(mask(ProtPipe2::filter_proteins_by_percent(out,100)),mask(out))
  logged <- ProtPipe2::log2_transform(out)
  expect_equal(mask(logged),mask(out))
  for (fun in list(ProtPipe2::mean_normalize,ProtPipe2::median_normalize,ProtPipe2::z_score)) {
    expect_equal(mask(fun(logged)),mask(out))
  }
  corrected <- ProtPipe2::batch_correct(logged,"Batch","Group")
  expect_equal(mask(corrected),mask(out))
  plain <- logged
  SummarizedExperiment::assays(plain) <- SummarizedExperiment::assays(plain)[1]
  expect_equal(ProtPipe2::get_PCs(logged,"Group"),ProtPipe2::get_PCs(plain,"Group"))
  de <- function(x) ProtPipe2::do_limma_binary(x,"Group","T","C",NULL)
  tracked <- de(logged)
  untracked <- de(plain)
  fields <- c("n_observed_control", "n_observed_treatment", "detection_rate_control",
              "detection_rate_treatment", "n_imputed_control", "n_imputed_treatment",
              "missingness_pattern", "imputation_dependent")
  expect_equal(tracked[, setdiff(names(tracked), fields)],
               untracked[, setdiff(names(untracked), fields)])
  expect_true(all(is.na(untracked[, fields])))
  folder <- tempfile("protpipe-mask-")
  dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  paths <- ProtPipe2::export_protpipe_results(logged,folder)
  expect_equal(mask(readRDS(paths[["analysis"]])),mask(out))
  tab <- utils::read.delim(paths[["abundance"]],check.names=FALSE)
  expect_identical(names(tab),colnames(m))
  expect_equal(unname(as.matrix(tab)),unname(SummarizedExperiment::assay(logged)))
})
