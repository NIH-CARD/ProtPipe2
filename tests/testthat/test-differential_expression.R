
test_that("binary limma returns expected columns and rejects identical groups", {
  se <- load_basic_imputed_se()

  expect_warning(
    de <- ProtPipe2::do_limma_binary(
      se,
      condition = "base_condition",
      treatment_group = "Day28",
      control_group = "Day0",
      covariates = NULL
    ),
    "Zero sample variances detected"
  )

  expect_true(all(c("logFC", "P.Value", "adj.P.Val") %in% names(de)))
  expect_error(
    ProtPipe2::do_limma_binary(
      se,
      condition = "base_condition",
      treatment_group = "Day0",
      control_group = "Day0",
      covariates = NULL
    )
  )
})

test_that("limma reports log2 fold changes and never double transforms Olink", {
  metadata <- data.frame(
    SampleID = c("C1", "C2", "T1", "T2"),
    Group = c("Control", "Control", "Treatment", "Treatment")
  )

  linear <- data.frame(
    Protein = c("P1", "P2"),
    C1 = c(99, 49), C2 = c(101, 51),
    T1 = c(199, 99), T2 = c(201, 101)
  )
  linear_se <- ProtPipe2::create_se(
    linear, sample_metadata = metadata, intensity_cols = 2:5,
    creation_method = "Standard Matrix"
  )
  linear_result <- ProtPipe2::do_limma_binary(
    linear_se,
    condition = "Group",
    treatment_group = "Treatment",
    control_group = "Control",
    covariates = NULL
  )
  expected_linear <- rowMeans(log2(as.matrix(linear[, 4:5]) + 1)) -
    rowMeans(log2(as.matrix(linear[, 2:3]) + 1))
  names(expected_linear) <- linear$Protein
  observed_linear <- stats::setNames(
    linear_result$logFC,
    linear_result$Protein
  )
  expect_equal(
    unname(observed_linear[names(expected_linear)]),
    unname(expected_linear),
    tolerance = 1e-10
  )

  olink_log2 <- data.frame(
    Protein = c("P1", "P2"),
    C1 = c(4, 6), C2 = c(4, 6),
    T1 = c(5, 7), T2 = c(5, 7)
  )
  olink_se <- ProtPipe2::create_se(
    olink_log2, sample_metadata = metadata, intensity_cols = 2:5,
    creation_method = "Olink"
  )
  olink_result <- ProtPipe2::do_limma_binary(
    olink_se,
    condition = "Group",
    treatment_group = "Treatment",
    control_group = "Control",
    covariates = NULL
  )
  expect_equal(olink_result$logFC, rep(1, nrow(olink_result)), tolerance = 1e-10)
})

test_that("binary t-tests match limma-style output columns", {
  se <- load_basic_imputed_se()

  de <- ProtPipe2::do_t_test_binary(
    se,
    condition = "base_condition",
    treatment_group = "Day28",
    control_group = "Day0",
    covariates = NULL
  )

  expect_true(all(c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B") %in% names(de)))
  expect_error(
    ProtPipe2::do_t_test_binary(
      se,
      condition = "base_condition",
      treatment_group = "Day0",
      control_group = "Day0",
      covariates = NULL
    )
  )
})

test_that("ANOVA runs across multiple groups and rejects 2-group conditions", {
  se <- load_basic_imputed_se()

  de <- ProtPipe2::do_anova(se, condition = "base_condition", covariates = NULL)

  expect_true(all(c("F", "P.Value", "adj.P.Val") %in% names(de)))

  two_group_keep <- SummarizedExperiment::colData(se)$base_condition %in% c("Day0", "Day28")
  se_two_groups <- se[, two_group_keep]

  expect_error(
    ProtPipe2::do_anova(se_two_groups, condition = "base_condition"),
    "do_limma_binary"
  )
})

test_that("continuous comparison works with bundled base-condition metadata", {
  se <- load_basic_imputed_se()
  SummarizedExperiment::colData(se)$day_num <- as.numeric(
    gsub("\\D", "", SummarizedExperiment::colData(se)$base_condition)
  )

  de <- ProtPipe2::do_comparison_continuous(se, "day_num")

  expect_true(all(c("rho", "P.Value", "adj.P.Val") %in% names(de)))
  expect_s3_class(ProtPipe2::plot_correlation_volcano(de, label_col = "PG.Genes"), "ggplot")
})

test_that("linear models support a numeric predictor and covariates", {
  se <- load_basic_imputed_se()
  meta <- SummarizedExperiment::colData(se)
  meta$day_num <- as.numeric(gsub("\\D", "", meta$base_condition))
  meta$technical_batch <- rep(c("A", "B"), length.out = nrow(meta))
  SummarizedExperiment::colData(se) <- meta

  result <- ProtPipe2::do_linear_model(
    se, predictor = "day_num", covariates = "technical_batch"
  )

  expect_true(all(c("logFC", "t", "P.Value", "adj.P.Val") %in% names(result)))
  expect_equal(nrow(result), nrow(se))
  expect_error(ProtPipe2::do_linear_model(se, predictor = "base_condition"), "numeric")
})

test_that("custom ontology wrappers work on simple local gene sets", {
  universe <- as.character(1:20)
  term2gene <- data.frame(
    term = rep(c("TERM_UP", "TERM_DOWN"), each = 10),
    gene = universe,
    stringsAsFactors = FALSE
  )
  term2name <- data.frame(
    term = c("TERM_UP", "TERM_DOWN"),
    name = c("Up genes", "Down genes"),
    stringsAsFactors = FALSE
  )

  ora <- ProtPipe2::enrich_terms(
    gene_id = as.character(1:10),
    all_gene_vector = universe,
    term2gene = term2gene,
    term2name = term2name
  )
  gsea <- ProtPipe2::gse_terms(
    gene_list = stats::setNames(c(seq(2, 1.1, length.out = 10), seq(-1.1, -2, length.out = 10)), universe),
    term2gene = term2gene,
    term2name = term2name
  )

  expect_false(is.null(ora))
  expect_false(is.null(gsea))
})

test_that("add_entrez maps gene symbols onto differential results", {
  skip_if_not_installed("org.Hs.eg.db")

  se <- load_basic_imputed_se()
  expect_warning(
    de <- ProtPipe2::do_limma_binary(
      se,
      condition = "base_condition",
      control_group = "Day0",
      treatment_group = "Day28",
      covariates = NULL
    ),
    "Zero sample variances detected"
  )

  mapped <- ProtPipe2::add_entrez(de, gene_col = "PG.Genes")

  expect_false(is.null(mapped))
  expect_true("ENTREZID" %in% names(mapped))
  expect_gt(nrow(mapped), 0)
})

test_that("GO and KEGG wrappers handle invalid IDs gracefully", {
  skip_if_not_installed("org.Hs.eg.db")

  invalid_genes <- c("not_a_gene", "still_not_a_gene")
  invalid_ranked <- stats::setNames(c(2, -2), invalid_genes)

  expect_null(ProtPipe2::enrich_go(invalid_genes, invalid_genes))
  expect_null(ProtPipe2::gse_go(invalid_ranked))
  expect_null(ProtPipe2::enrich_kegg(invalid_genes, invalid_genes))
  expect_null(ProtPipe2::gse_kegg(invalid_ranked))
})

test_that("enrich_pathways short-circuits on comparisons with no signal", {
  no_signal <- data.frame(
    PG.Genes = c("TP53", "EGFR", "BRCA1"),
    logFC = c(0, 0, 0),
    adj.P.Val = c(1, 1, 1),
    stringsAsFactors = FALSE
  )

  enrichment <- ProtPipe2::enrich_pathways(no_signal, gene_col = "PG.Genes")

  expect_true("message" %in% names(enrichment$results))
  expect_match(enrichment$results$message$message[[1]], "no effect-size signal")
})


test_that("DE rejects confounded or incomplete designs and invalid t-test adjustment", {
  m <- matrix(c(1,3,5,7, 2,5,6,9, 3,4,8,10, 4,6,9,12), nrow = 4,
              dimnames = list(paste0("P", 1:4), paste0("S", 1:4)))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(abundance = m),
    colData = S4Vectors::DataFrame(Group = c("C", "C", "T", "T"),
      Batch = c("A", "A", "B", "B"), Age = c(20, NA, 30, 40)))
  expect_error(ProtPipe2::do_limma_binary(se, "Group", "T", "C", "Batch"), "rank deficient")
  expect_error(ProtPipe2::do_limma_binary(se, "Group", "T", "C", "Age"), "missing")
  expect_error(ProtPipe2::do_t_test_binary(se, "Group", "T", "C", "Batch"), "do_limma_binary")
})


test_that("binary DE reports original detection independently of filled intensities", {
  m <- rbind(P1=c(10,12,14,20,22,24), P2=c(NA,NA,NA,30,32,34),
             P3=c(20,NA,24,NA,30,32), P4=c(40,42,44,NA,NA,NA))
  colnames(m) <- paste0("S", 1:6)
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(abundance=m),
    rowData=S4Vectors::DataFrame(Protein=rownames(m)),
    colData=S4Vectors::DataFrame(Group=rep(c("C","T"),each=3)))
  se <- ProtPipe2::impute(se, 1)
  for (fun in list(ProtPipe2::do_limma_binary, ProtPipe2::do_t_test_binary)) {
    d <- fun(se, "Group", "T", "C", NULL)
    d <- d[match(rownames(m), d$Protein), ]
    expect_equal(d$n_observed_control, c(3,0,2,3))
    expect_equal(d$n_observed_treatment, c(3,3,2,0))
    expect_equal(d$n_imputed_control, c(0,3,1,0))
    expect_equal(d$detection_rate_treatment, c(1,1,2/3,0))
    expect_equal(d$missingness_pattern, c("both_detected","treatment_only","both_detected","control_only"))
    expect_equal(d$imputation_dependent, c(FALSE,TRUE,FALSE,TRUE))
  }
})


test_that("enrichment filters on BH independently of q-values", {
  obj <- methods::new("enrichResult", result = data.frame(
    ID = c("A", "B", "C", "D"), pvalue = c(.001, .002, .003, .004),
    p.adjust = c(.01, .02, .2, NA_real_), qvalue = c(NA_real_, .9, .001, .001)),
    pvalueCutoff = 1, qvalueCutoff = 1)
  out <- ProtPipe2:::filter_enrichment_bh(obj, .05)
  expect_identical(out@result$ID, c("A", "B"))
  expect_equal(out@result$qvalue, c(NA_real_, .9))
  expect_equal(out@qvalueCutoff, 1)
  # Recent enrichit versions warn about NA q-values even with cutoff 1.
  # Muffle only that informational warning; verify both rows survive.
  converted <- withCallingHandlers(as.data.frame(out), warning = function(w) {
    if (grepl("bypass qvalueCutoff", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
  expect_identical(converted$ID, c("A", "B"))
  expect_equal(converted$qvalue, c(NA_real_, .9))
  expect_null(ProtPipe2:::filter_enrichment_bh(obj, .001))
  expect_error(ProtPipe2:::filter_enrichment_bh(obj, NA_real_), "between 0 and 1")
})


test_that("Olink mapping resolves only supported unique candidates", {
  expect_identical(unname(resolve_olink_entrez("4982", character())[1]), "4982")
  expect_identical(unname(resolve_olink_entrez(character(), "3538")[1]), "3538")
  expect_identical(unname(resolve_olink_entrez(c("1667", "728358"), "1667")[1]), "1667")
  expect_true(is.na(resolve_olink_entrez(c("1", "2"), character())[1]))
  expect_true(is.na(resolve_olink_entrez("1", "2")[1]))
  expect_true(is.na(resolve_olink_entrez(character(), character())[1]))
  d <- data.frame(Genes = c("OPG", "MCP-1", "not_a_gene"),
                  Protein_Group = c("O00300", "P13500", "not_an_accession"),
                  OlinkID = c("a", "b", "c"))
  m <- add_entrez(d)
  expect_identical(m$ENTREZID, c("4982", "6347", NA_character_))
  expect_identical(m$Genes, d$Genes)
  expect_identical(m$Protein_Group, d$Protein_Group)
  expect_identical(m$OlinkID, d$OlinkID)
})

test_that("protein mapping preserves features and rejects multi-target groups", {
  d <- data.frame(PG.Genes = c("ARF3;ARF1", "TP53", "TP53", ""),
    PG.ProteinGroups = c("P61204, P84077", "P04637 P04637", "", ""))
  m <- add_entrez(d, gene_col = "PG.Genes")
  expect_identical(m$ENTREZID, c(NA_character_, "7157", "7157", NA_character_))
  expect_identical(m$PG.Genes, d$PG.Genes)
  expect_identical(m$PG.ProteinGroups, d$PG.ProteinGroups)
  expect_equal(nrow(m), nrow(d))
})

test_that("pathway inputs collapse duplicate genes without directional bias", {
  d <- data.frame(Genes = c("TP53", "TP53", "EGFR", "EGFR", "BRCA1"),
    logFC = c(1, -3, 2, 4, -2), adj.P.Val = rep(.001, 5))
  out <- enrich_pathways(d, run_ora = FALSE, run_gsea = FALSE)$results
  expect_equal(out$gsea_gene_input$score[match(c("7157", "1956", "672"), out$gsea_gene_input$ENTREZID)], c(-1, 3, -2))
  expect_equal(out$ora_gene_input$direction[match(c("7157", "1956", "672"), out$ora_gene_input$ENTREZID)], c("conflict", "up", "down"))
  expect_equal(nrow(out$ora_direction_conflicts), 2)
  expect_equal(nrow(out$duplicate_gene_features), 4)
  expect_equal(nrow(out$gene_mapping), 5)
})

 test_that("ambiguous protein groups remain in PCA and DE but not pathway inputs", {
  ids <- paste0('P',1:5); samples <- paste0('S',1:8)
  m <- outer(1:5,1:8,function(i,j) 30+i*5+j+i*j+sin(i*j)*3)
  dimnames(m) <- list(ids,samples)
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(abundance=m),
    rowData=S4Vectors::DataFrame(Feature=ids, Genes=c('IGKV2-28;IGKV2-40;IGKV2D-40;IGKV2D-28','TP53','TP53','EGFR','BRCA1'),
      Protein_Group=c('A0A075B6P5;A0A087WW87;P01614;P01615','P04637','P04637','P00533','P38398')),
    colData=S4Vectors::DataFrame(Group=rep(c('C','T'),each=4), Age=c(20,30,25,42,33,21,45,38), Batch=rep(c('A','B'),4)))
  se <- ProtPipe2::log2_transform(se)
  se <- ProtPipe2::impute_mean(se)
  p <- ProtPipe2::get_PCs(se,condition='Group')
  ref <- stats::prcomp(t(SummarizedExperiment::assay(se)),scale.=TRUE)
  expect_equal(unname(as.matrix(p$components[,colnames(ref$x)])),unname(ref$x))
  d <- as.data.frame(ProtPipe2::do_limma_binary(se,'Group','T','C',c('Age','Batch')))
  expect_setequal(d$Feature,ids)
  expect_equal(d$adj.P.Val,p.adjust(d$P.Value,'BH'))
  mapped <- ProtPipe2::add_entrez(d)
  expect_identical(mapped[,names(d)],d)
  expect_true(is.na(mapped$ENTREZID[mapped$Feature=='P1']))
  e <- ProtPipe2::enrich_pathways(d,run_ora=FALSE,run_gsea=FALSE)$results
  expect_setequal(e$ora_gene_input$ENTREZID,c('7157','1956','672'))
  expect_setequal(e$gsea_gene_input$ENTREZID,c('7157','1956','672'))
  expect_equal(nrow(e$gene_mapping),5)
  expect_equal(nrow(e$ora_gene_input),3)
  expect_equal(nrow(e$gsea_gene_input),3)
})


test_that("Olink assay labels are not split into gene symbols", {
  d <- data.frame(Genes = c("LAP TGF-beta-1", "LAP TGF-beta-1", "TP53"),
    Protein_Group = c("P01137", "", ""), OlinkID = c("a", "b", "c"))
  m <- add_entrez(d)
  expect_identical(m$ENTREZID, c("7040", NA_character_, "7157"))
  expect_identical(m$symbol_entrez_candidates[1:2], c("", ""))
  expect_identical(m$Genes, d$Genes)
  d$VerifiedSymbol <- c("TGFB1", "TGFB1", "TP53")
  expect_identical(add_entrez(d, gene_col = "VerifiedSymbol")$ENTREZID,
    c("7040", "7040", "7157"))
  d$VerifiedSymbol[1] <- "TP53"
  expect_true(is.na(add_entrez(d, gene_col = "VerifiedSymbol")$ENTREZID[1]))
})


test_that("omnibus ORA uses valid mapped genes without direction", {
  d <- data.frame(Genes = c("TP53", "TP53", "EGFR", "BRCA1", "TNF", "IL6", "JUN", "ARF3;ARF1"),
    F = c(10, 2, 3, NA, 4, Inf, 2, 10),
    P.Value = c(.001, .2, .02, .001, NA, .001, .3, .001),
    adj.P.Val = c(.01, .4, .08, .01, NA, .01, .5, .01))
  out <- enrich_pathways(d, fdr_threshold = .05, run_ora = FALSE)$results
  expect_setequal(out$ora_gene_input$ENTREZID, c("7157", "1956", "3725"))
  expect_identical(out$ora_gene_input$ENTREZID[out$ora_gene_input$significant], "7157")
  expect_false(any(c("gsea_gene_input", "ora_direction_conflicts") %in% names(out)))
  raw <- enrich_pathways(d, adj = FALSE, fdr_threshold = .05,
    run_ora = FALSE, mode = "overall")$results
  expect_setequal(raw$ora_gene_input$ENTREZID[raw$ora_gene_input$significant], c("7157", "1956"))
  expect_equal(nrow(out$gene_mapping), nrow(d))
})
