# Mass spectrometry: neuronal differentiation

[Launch Shiny App](https://niacard.shinyapps.io/ProtPipe_shiny/) \|
[GitHub repository](https://github.com/NIH-CARD/ProtPipe2) \| [Project
home](https://nih-card.github.io/ProtPipe2/)

## Scientific question

How does protein abundance change between the initial and final time
points of neuronal differentiation? This tutorial uses the bundled
protein intensity and sample metadata tables.

``` r

library(ProtPipe2)
```

    ## Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
    ## 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'

``` r

library(SummarizedExperiment)
```

## Import protein intensities

``` r

inputs <- ProtPipe2::load_example_ms_inputs()
head(inputs$sample_metadata)
```

    ##                     SampleID differentiation_day
    ## 1 [1] Day0_1.raw.PG.Quantity               day_0
    ## 2 [2] Day0_2.raw.PG.Quantity               day_0
    ## 3 [3] Day0_3.raw.PG.Quantity               day_0
    ## 4 [4] Day0_4.raw.PG.Quantity               day_0
    ## 5 [5] Day0_5.raw.PG.Quantity               day_0
    ## 6 [6] Day0_6.raw.PG.Quantity               day_0

``` r

se <- ProtPipe2::create_se(inputs$intensities,
  sample_metadata = inputs$sample_metadata,
  intensity_cols = inputs$sample_metadata$SampleID)
SummarizedExperiment::colData(se)$differentiation_day <- factor(SummarizedExperiment::colData(se)$differentiation_day,
  levels = c("day_0", "day_3", "day_7", "day_10", "day_14", "day_21", "day_28"))
se <- se[, order(SummarizedExperiment::colData(se)$differentiation_day)]
```

## Inspect the imported data

``` r

dim(se)
```

    ## [1] 9119   42

``` r

head(as.data.frame(SummarizedExperiment::colData(se)))
```

    ##        differentiation_day base_condition
    ## Day0_1               day_0           Day0
    ## Day0_2               day_0           Day0
    ## Day0_3               day_0           Day0
    ## Day0_4               day_0           Day0
    ## Day0_5               day_0           Day0
    ## Day0_6               day_0           Day0

``` r

head(as.data.frame(rowData(se)))
```

    ##                          PG.ProteinGroups PG.Genes
    ## 1                A0A024QZ33;K7ERM9;Q9H0G5    NSRP1
    ## 2            A0A024QZX5;A0A087X1N8;P35237 SERPINB6
    ## 3                   A0A024R0Y4;A0A087WWR4   TADA2A
    ## 4  A0A024R3B9;E9PJL7;E9PNH7;E9PRA8;P02511    CRYAB
    ## 5                              A0A024R4E5    HDLBP
    ## 6 A0A024R4K9;A0A087WZA9;A0A087X266;Q9BXJ8 TMEM120A

``` r

assayNames(se)
```

    ## [1] "intensities"

``` r

ProtPipe2::plot_pg_counts(se)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-2-1.png)

``` r

ProtPipe2::plot_pg_intensities(se)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-2-2.png)

``` r

ProtPipe2::plot_correlation_heatmap(se)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-2-3.png)

Inspect sample counts and distributions before selecting exclusions.
Correlation alone does not establish sample quality. \## Detection rate
and intensity thresholds

MS detection means finite observed abundance. The zero threshold below
is an illustrative minimum, not an instrument LOD.

``` r

ProtPipe2::plot_CVs(se, condition = "differentiation_day")
```

    ## Insufficient observations in group day_0: 279 protein(s); CV set to NA.

    ## Insufficient observations in group day_3: 597 protein(s); CV set to NA.

    ## Insufficient observations in group day_7: 876 protein(s); CV set to NA.

    ## Insufficient observations in group day_10: 982 protein(s); CV set to NA.

    ## Insufficient observations in group day_14: 1013 protein(s); CV set to NA.

    ## Insufficient observations in group day_21: 1022 protein(s); CV set to NA.

    ## Insufficient observations in group day_28: 1143 protein(s); CV set to NA.

![](mass-spectrometry_files/figure-html/unnamed-chunk-3-1.png) CV uses
observed linear abundance, not log2 values.

``` r

head(ProtPipe2::get_detection_rates(se))
```

    ##     level id detection_rate
    ## 1 Feature  1       61.90476
    ## 2 Feature  2      100.00000
    ## 3 Feature  3       88.09524
    ## 4 Feature  4       14.28571
    ## 5 Feature  5      100.00000
    ## 6 Feature  6      100.00000

``` r

ProtPipe2::plot_detection_rates(se, feature_percent = 50, sample_percent = 50)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-4-1.png)

``` r

thresholded <- ProtPipe2::apply_min_intensity(se, lod = 0)
c(before = sum(is.na(assay(se))), after = sum(is.na(assay(thresholded))))
```

    ## before  after 
    ##  50601  50601

## Protein filtering and sample filtering

These permissive thresholds illustrate the workflow, not universal
recommendations. Sample detection is recalculated after feature
filtering.

``` r

features <- ProtPipe2::filter_by_detection_rate(thresholded, feature_percent = 50, sample_percent = 0)
ProtPipe2::plot_detection_rates(features, feature_percent = 0, sample_percent = 50)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-6-1.png)

``` r

filtered <- ProtPipe2::filter_by_detection_rate(features, feature_percent = 0, sample_percent = 50)
rbind(imported = dim(se), feature_filtered = dim(features), sample_filtered = dim(filtered))
```

    ##                  [,1] [,2]
    ## imported         9119   42
    ## feature_filtered 8056   42
    ## sample_filtered  8056   42

``` r

setdiff(colnames(features), colnames(filtered))
```

    ## character(0)

## Transformation and normalization

Transform linear abundance once using the package log2 transformation.

``` r

transformed <- ProtPipe2::log2_transform(filtered)
```

``` r

ProtPipe2::plot_pg_intensities(transformed)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-8-1.png)

``` r

mean_demo <- ProtPipe2::mean_normalize(transformed)
median_demo <- ProtPipe2::median_normalize(transformed)
ProtPipe2::plot_pg_intensities(mean_demo)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-8-2.png)

``` r

ProtPipe2::plot_pg_intensities(median_demo)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-8-3.png)

``` r

processed <- median_demo
```

Median normalization is used in this MS example. \## Missing-value
imputation

``` r

sum(!is.finite(assay(processed)))
```

    ## [1] 18602

``` r

before_imputation <- processed
processed <- ProtPipe2::impute_left_dist(processed, method = "sample", seed = 666)
c(before = sum(is.na(assay(before_imputation))), after = sum(is.na(assay(processed))))
```

    ## before  after 
    ##  18602      0

``` r

ProtPipe2::plot_pg_intensities(processed)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-9-1.png)
Sample-wise left shift illustrates a low-abundance missingness
assumption; it is not proof of that mechanism. See the [imputation
tutorial](https://nih-card.github.io/ProtPipe2/docs/articles/missing-value-imputation.md)
for other methods. \## Batch diagnostics and correction

The following batch labels are synthetic, alternating within each group.
They demonstrate the API only; no real batch effect is inferred or
removed in the main analysis.

``` r

condition <- "differentiation_day"
batch_demo <- processed
groups <- as.character(SummarizedExperiment::colData(batch_demo)[[condition]])
SummarizedExperiment::colData(batch_demo)$DemoBatch <- factor(ave(seq_along(groups), groups, FUN = function(i) rep(1:2, length.out = length(i))))
if (!anyNA(groups)) {
  diagnostic <- ProtPipe2::diagnose_batch(batch_demo, "DemoBatch", condition)
  print(diagnostic$association_table)
  print(diagnostic$design_diagnostics)
  print(diagnostic$heatmap)
  for (p in diagnostic$composition_plots) print(p)
  if (isTRUE(diagnostic$design_diagnostics$full_rank) && diagnostic$design_diagnostics$residual_df > 0) {
    corrected_demo <- ProtPipe2::batch_correct(batch_demo, "DemoBatch", bio_variables = condition)
    comparison <- ProtPipe2::compare_batch_pca(batch_demo, corrected_demo, "DemoBatch", condition)
    print(comparison$before)
    print(comparison$after)
  }
}
```

    ##       batch           covariate     method association  n n_missing label
    ## 1 DemoBatch differentiation_day Cramer's V           0 42         0  0.00
    ## $design_matrix
    ##         (Intercept) DemoBatch2 differentiation_dayday_10
    ## Day0_1            1          0                         0
    ## Day0_2            1          1                         0
    ## Day0_3            1          0                         0
    ## Day0_4            1          1                         0
    ## Day0_5            1          0                         0
    ## Day0_6            1          1                         0
    ## Day03_1           1          0                         0
    ## Day03_2           1          1                         0
    ## Day03_3           1          0                         0
    ## Day03_4           1          1                         0
    ## Day03_5           1          0                         0
    ## Day03_6           1          1                         0
    ## Day07_1           1          0                         0
    ## Day07_2           1          1                         0
    ## Day07_3           1          0                         0
    ## Day07_4           1          1                         0
    ## Day07_5           1          0                         0
    ## Day07_6           1          1                         0
    ## Day10_1           1          0                         1
    ## Day10_2           1          1                         1
    ## Day10_3           1          0                         1
    ## Day10_4           1          1                         1
    ## Day10_5           1          0                         1
    ## Day10_6           1          1                         1
    ## Day14_1           1          0                         0
    ## Day14_2           1          1                         0
    ## Day14_3           1          0                         0
    ## Day14_4           1          1                         0
    ## Day14_5           1          0                         0
    ## Day14_6           1          1                         0
    ## Day21_1           1          0                         0
    ## Day21_2           1          1                         0
    ## Day21_3           1          0                         0
    ## Day21_4           1          1                         0
    ## Day21_5           1          0                         0
    ## Day21_6           1          1                         0
    ## Day28_1           1          0                         0
    ## Day28_2           1          1                         0
    ## Day28_3           1          0                         0
    ## Day28_4           1          1                         0
    ## Day28_5           1          0                         0
    ## Day28_6           1          1                         0
    ##         differentiation_dayday_14 differentiation_dayday_21
    ## Day0_1                          0                         0
    ## Day0_2                          0                         0
    ## Day0_3                          0                         0
    ## Day0_4                          0                         0
    ## Day0_5                          0                         0
    ## Day0_6                          0                         0
    ## Day03_1                         0                         0
    ## Day03_2                         0                         0
    ## Day03_3                         0                         0
    ## Day03_4                         0                         0
    ## Day03_5                         0                         0
    ## Day03_6                         0                         0
    ## Day07_1                         0                         0
    ## Day07_2                         0                         0
    ## Day07_3                         0                         0
    ## Day07_4                         0                         0
    ## Day07_5                         0                         0
    ## Day07_6                         0                         0
    ## Day10_1                         0                         0
    ## Day10_2                         0                         0
    ## Day10_3                         0                         0
    ## Day10_4                         0                         0
    ## Day10_5                         0                         0
    ## Day10_6                         0                         0
    ## Day14_1                         1                         0
    ## Day14_2                         1                         0
    ## Day14_3                         1                         0
    ## Day14_4                         1                         0
    ## Day14_5                         1                         0
    ## Day14_6                         1                         0
    ## Day21_1                         0                         1
    ## Day21_2                         0                         1
    ## Day21_3                         0                         1
    ## Day21_4                         0                         1
    ## Day21_5                         0                         1
    ## Day21_6                         0                         1
    ## Day28_1                         0                         0
    ## Day28_2                         0                         0
    ## Day28_3                         0                         0
    ## Day28_4                         0                         0
    ## Day28_5                         0                         0
    ## Day28_6                         0                         0
    ##         differentiation_dayday_28 differentiation_dayday_3
    ## Day0_1                          0                        0
    ## Day0_2                          0                        0
    ## Day0_3                          0                        0
    ## Day0_4                          0                        0
    ## Day0_5                          0                        0
    ## Day0_6                          0                        0
    ## Day03_1                         0                        1
    ## Day03_2                         0                        1
    ## Day03_3                         0                        1
    ## Day03_4                         0                        1
    ## Day03_5                         0                        1
    ## Day03_6                         0                        1
    ## Day07_1                         0                        0
    ## Day07_2                         0                        0
    ## Day07_3                         0                        0
    ## Day07_4                         0                        0
    ## Day07_5                         0                        0
    ## Day07_6                         0                        0
    ## Day10_1                         0                        0
    ## Day10_2                         0                        0
    ## Day10_3                         0                        0
    ## Day10_4                         0                        0
    ## Day10_5                         0                        0
    ## Day10_6                         0                        0
    ## Day14_1                         0                        0
    ## Day14_2                         0                        0
    ## Day14_3                         0                        0
    ## Day14_4                         0                        0
    ## Day14_5                         0                        0
    ## Day14_6                         0                        0
    ## Day21_1                         0                        0
    ## Day21_2                         0                        0
    ## Day21_3                         0                        0
    ## Day21_4                         0                        0
    ## Day21_5                         0                        0
    ## Day21_6                         0                        0
    ## Day28_1                         1                        0
    ## Day28_2                         1                        0
    ## Day28_3                         1                        0
    ## Day28_4                         1                        0
    ## Day28_5                         1                        0
    ## Day28_6                         1                        0
    ##         differentiation_dayday_7
    ## Day0_1                         0
    ## Day0_2                         0
    ## Day0_3                         0
    ## Day0_4                         0
    ## Day0_5                         0
    ## Day0_6                         0
    ## Day03_1                        0
    ## Day03_2                        0
    ## Day03_3                        0
    ## Day03_4                        0
    ## Day03_5                        0
    ## Day03_6                        0
    ## Day07_1                        1
    ## Day07_2                        1
    ## Day07_3                        1
    ## Day07_4                        1
    ## Day07_5                        1
    ## Day07_6                        1
    ## Day10_1                        0
    ## Day10_2                        0
    ## Day10_3                        0
    ## Day10_4                        0
    ## Day10_5                        0
    ## Day10_6                        0
    ## Day14_1                        0
    ## Day14_2                        0
    ## Day14_3                        0
    ## Day14_4                        0
    ## Day14_5                        0
    ## Day14_6                        0
    ## Day21_1                        0
    ## Day21_2                        0
    ## Day21_3                        0
    ## Day21_4                        0
    ## Day21_5                        0
    ## Day21_6                        0
    ## Day28_1                        0
    ## Day28_2                        0
    ## Day28_3                        0
    ## Day28_4                        0
    ## Day28_5                        0
    ## Day28_6                        0
    ## attr(,"assign")
    ## [1] 0 1 2 2 2 2 2 2
    ## attr(,"contrasts")
    ## attr(,"contrasts")$DemoBatch
    ## [1] "contr.treatment"
    ## 
    ## attr(,"contrasts")$differentiation_day
    ## [1] "contr.treatment"
    ## 
    ## 
    ## $rank
    ## [1] 8
    ## 
    ## $full_rank
    ## [1] TRUE
    ## 
    ## $condition_number
    ## [1] 2.645751
    ## 
    ## $n_complete
    ## [1] 42
    ## 
    ## $n_excluded
    ## [1] 0
    ## 
    ## $residual_df
    ## [1] 34
    ## 
    ## $recommendation
    ## [1] "Design is full rank; assess imbalance and precision before correction"

![](mass-spectrometry_files/figure-html/unnamed-chunk-10-1.png)![](mass-spectrometry_files/figure-html/unnamed-chunk-10-2.png)

    ## Starting batch correction...

    ##   - Preserving biological variables: differentiation_day

![](mass-spectrometry_files/figure-html/unnamed-chunk-10-3.png)![](mass-spectrometry_files/figure-html/unnamed-chunk-10-4.png)
A full-rank design is necessary but does not establish absence of
confounding. For inference, consider including real batch covariates in
the statistical model.

## Explore and compare samples

``` r

stopifnot(all(is.finite(assay(processed))))
ProtPipe2::plot_PCs(processed, condition = "differentiation_day")
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-11-1.png)

``` r

ProtPipe2::plot_umap(processed, condition = "differentiation_day", seed = 666)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-11-2.png)

``` r

ProtPipe2::plot_hierarchical_cluster(processed)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-11-3.png)

``` r

table(SummarizedExperiment::colData(processed)[["differentiation_day"]])
```

    ## 
    ##  day_0  day_3  day_7 day_10 day_14 day_21 day_28 
    ##      6      6      6      6      6      6      6

``` r

stopifnot(all(c("day_0", "day_28") %in%
  as.character(SummarizedExperiment::colData(processed)[["differentiation_day"]])))
de <- ProtPipe2::do_limma_binary(processed,
  condition = "differentiation_day", control_group = "day_0",
  treatment_group = "day_28")
head(de[, c("PG.Genes", "logFC", "P.Value", "adj.P.Val")])
```

    ##      PG.Genes    logFC      P.Value    adj.P.Val
    ## 4497    CNTN1 7.224204 3.505737e-20 2.824222e-16
    ## 3728     GDI1 4.714180 3.771879e-19 1.519313e-15
    ## 601       DCX 8.103349 1.094422e-18 2.938889e-15
    ## 3345     ENO2 5.185223 1.551726e-18 3.125176e-15
    ## 2876    KIF5C 3.894557 2.465169e-18 3.971880e-15
    ## 2858    EDIL3 7.460727 3.351975e-18 4.500585e-15

``` r

sum(de$adj.P.Val <= 0.05, na.rm = TRUE)
```

    ## [1] 6354

``` r

ProtPipe2::plot_volcano(de, label_col = "PG.Genes")
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-11-4.png)

Positive logFC indicates higher abundance at day 28 (`day_28`) relative
to day 0 (`day_0`). Use BH-adjusted P-values for inference; these
example comparisons demonstrate the software, not validated biological
discoveries.

## Protein abundance visualization

Use unique feature labels to avoid selecting an ambiguous gene label.
The following plots use a small set of observed features, not a
validated biomarker panel.

``` r

labels <- as.character(rowData(processed)[["PG.Genes"]])
valid <- !is.na(labels) & nzchar(labels) & !duplicated(tolower(labels)) & !duplicated(tolower(labels), fromLast = TRUE)
selected <- head(labels[valid], 10)
if (length(selected)) {
  print(ProtPipe2::compare_protein(processed, selected[1], prot_meta_col = "PG.Genes", condition = "differentiation_day", selected_groups = c("day_0", "day_28")))
  print(ProtPipe2::plot_proteomics_heatmap(processed, protmeta_col = "PG.Genes", genes = selected, condition = "differentiation_day"))
}
```

    ## Warning: Computation failed in `stat_summary()`.
    ## Caused by error in `fun.data()`:
    ## ! The package "Hmisc" is required.

![](mass-spectrometry_files/figure-html/unnamed-chunk-12-1.png)

    ## Condition provided. Summarizing replicates into means...

![](mass-spectrometry_files/figure-html/unnamed-chunk-12-2.png) The
abundance plot uses processed values; the heatmap displays relative
standardized patterns. Plot-level comparisons are not substitutes for
the primary moderated model.

## Pathway interpretation

``` r

pathways <- ProtPipe2::enrich_pathways(de,
  gene_col = "PG.Genes", uniprot_col = "PG.ProteinGroups",
  lfc_threshold = 0.5, fdr_threshold = 0.05,
  source = "go", run_gsea = TRUE, run_kegg = FALSE)
```

    ## 

    ## 

    ## 'select()' returned 1:many mapping between keys and columns
    ## 'select()' returned 1:many mapping between keys and columns

    ## Processing GO
    ## Processing GO
    ## Processing GSEA GO

    ## Warning in gsea(geneList = geneList, gene_sets = geneSets, weight = weight, :
    ## For some pathways, in reality P-values are less than 1e-10. You can set the eps
    ## argument to zero for better estimation.

``` r

head(pathways$results$ora_gene_input)
```

    ##   ENTREZID direction
    ## 1     1272        up
    ## 2     2664        up
    ## 3     1641        up
    ## 4     2026        up
    ## 5     3800        up
    ## 6    10085        up

``` r

pathways$results$mapping_summary
```

    ##                     status Freq
    ## 1 ambiguous_or_conflicting   96
    ## 2          symbol_fallback  159
    ## 3          symbol_resolved   19
    ## 4                  uniprot 7764
    ## 5                 unmapped   18

``` r

head(pathways$results$gsea_gene_input)
```

    ##   ENTREZID     score
    ## 1     2869 11.284195
    ## 2     4137 10.803122
    ## 3     6623  9.288632
    ## 4     1995  9.205165
    ## 5     9118  8.913098
    ## 6     4684  8.752578

``` r

if (!is.null(pathways$plots$gsea_dotplot)) print(pathways$plots$gsea_dotplot)
```

![](mass-spectrometry_files/figure-html/unnamed-chunk-13-1.png)

``` r

for (nm in c("ora_up", "ora_down")) {
  print(head(pathways$results[[nm]]))
  if (!is.null(pathways$plots[[paste0(nm, "_dotplot")]]))
    print(pathways$plots[[paste0(nm, "_dotplot")]])
}
```

    ##                    ID                                  Description GeneRatio
    ## GO:0007268 GO:0007268               chemical synaptic transmission  234/2216
    ## GO:0098916 GO:0098916         anterograde trans-synaptic signaling  234/2216
    ## GO:0099537 GO:0099537                     trans-synaptic signaling  236/2216
    ## GO:0099536 GO:0099536                           synaptic signaling  242/2216
    ## GO:0007267 GO:0007267                          cell-cell signaling  285/2216
    ## GO:0050804 GO:0050804 modulation of chemical synaptic transmission  173/2216
    ##             BgRatio RichFactor FoldEnrichment oddsRatio   zScore       pvalue
    ## GO:0007268 339/7363  0.6902655       2.293513  5.669252 15.99868 8.765073e-52
    ## GO:0098916 339/7363  0.6902655       2.293513  5.669252 15.99868 8.765073e-52
    ## GO:0099537 344/7363  0.6860465       2.279495  5.561186 15.94725 1.785689e-51
    ## GO:0099536 359/7363  0.6740947       2.239783  5.270482 15.80249 1.286211e-50
    ## GO:0007267 462/7363  0.6168831       2.049689  4.144248 15.29084 7.744422e-48
    ## GO:0050804 240/7363  0.7208333       2.395079  6.420467 14.41713 2.790761e-42
    ##                p.adjust       qvalue
    ## GO:0007268 1.669308e-48 1.251099e-48
    ## GO:0098916 1.669308e-48 1.251099e-48
    ## GO:0099537 2.267229e-48 1.699224e-48
    ## GO:0099536 1.224795e-47 9.179487e-48
    ## GO:0007267 5.899700e-45 4.421657e-45
    ## GO:0050804 1.533830e-39 1.149562e-39
    ##                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          geneID
    ## GO:0007268                                                                                                                                                                                                                                                                                                                               STX1B/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/PPFIA3/SYT1/SYN1/AMPH/CASK/ABAT/TBC1D24/CDK5/SV2A/SEPTIN5/EPHB1/MAP1A/GSK3A/PTPRS/TRIO/PRKAR2A/RIMS3/EPHB2/CADPS/SDCBP/SV2B/PIP5K1C/RPS6KA3/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/PFN2/CAMK2G/KIF5A/SNCA/VPS35/MAPT/EFNB3/ABR/SYT5/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/SLC1A2/GSK3B/PTEN/P2RX3/CNP/UNC13B/TUBB2B/PPFIA2/EPHA4/DNAJC5/NRXN1/SYT7/GIT1/DLG3/SLC18A3/DLG4/FBXL20/PTPRN2/AP2B1/BAIAP2/EEA1/SYNJ1/CNRIP1/APBA2/FLOT1/CHRNB2/GRM2/NCDN/DLGAP4/ADAM22/CACNB3/SYN2/PICK1/RPS6KB1/DLGAP3/SYNGAP1/DTNA/NSG1/NEFH/SYN3/CACNA1E/PCDHB2/CACNB1/SYT2/UNC13A/LZTS1/MAPK1/EXOC4/STXBP5/NEFL/GABRA3/FXR2/PDE9A/GABRB3/PTN/KIF5B/AKAP12/VPS18/SNCG/CPEB3/MICU3/KCND2/GRM4/AKT1/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/KIF1B/FCHSD2/NAPB/GRIK2/STX2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/NAPA/ABL1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SNAP25/SLC12A2/NPR2/SLC17A6/CAMKV/CPLX1/PRRT2/PACSIN2/RPS6KA2/DGKE/NPTX1/SNPH/CYFIP1/DVL1/NGFR/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/ELFN1/FBXO2/BACE1/F2R/INA/RAP1A/AKAP9/KCNQ2/NPTN/HIP1/BSN/ARRB2/DLGAP1/CHAT/STX1A/CHRNA4/PXK/HOMER3/FYN/MET/CAMK2A/BRAF/CACNB4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SHANK2/DOC2A/CDH11/CLSTN2/ERC2/SNAPIN/SLC8A2/BRSK1/KCND3/PLCB1/SHANK1/RAPGEF2/VAMP1/SYT3/RAB3A/PCLO/SSH1/ARHGAP44/PLPPR4/CALB1/GABBR2/SYT11/FMR1/GRM7/PCDH8/ADCY8/OSBPL2/ELOVL4/SYNGR3/SORCS2/RIMBP2/MINK1/CLSTN3/SLC1A4/APBA1/LIN7C/KCNB1
    ## GO:0098916                                                                                                                                                                                                                                                                                                                               STX1B/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/PPFIA3/SYT1/SYN1/AMPH/CASK/ABAT/TBC1D24/CDK5/SV2A/SEPTIN5/EPHB1/MAP1A/GSK3A/PTPRS/TRIO/PRKAR2A/RIMS3/EPHB2/CADPS/SDCBP/SV2B/PIP5K1C/RPS6KA3/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/PFN2/CAMK2G/KIF5A/SNCA/VPS35/MAPT/EFNB3/ABR/SYT5/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/SLC1A2/GSK3B/PTEN/P2RX3/CNP/UNC13B/TUBB2B/PPFIA2/EPHA4/DNAJC5/NRXN1/SYT7/GIT1/DLG3/SLC18A3/DLG4/FBXL20/PTPRN2/AP2B1/BAIAP2/EEA1/SYNJ1/CNRIP1/APBA2/FLOT1/CHRNB2/GRM2/NCDN/DLGAP4/ADAM22/CACNB3/SYN2/PICK1/RPS6KB1/DLGAP3/SYNGAP1/DTNA/NSG1/NEFH/SYN3/CACNA1E/PCDHB2/CACNB1/SYT2/UNC13A/LZTS1/MAPK1/EXOC4/STXBP5/NEFL/GABRA3/FXR2/PDE9A/GABRB3/PTN/KIF5B/AKAP12/VPS18/SNCG/CPEB3/MICU3/KCND2/GRM4/AKT1/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/KIF1B/FCHSD2/NAPB/GRIK2/STX2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/NAPA/ABL1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SNAP25/SLC12A2/NPR2/SLC17A6/CAMKV/CPLX1/PRRT2/PACSIN2/RPS6KA2/DGKE/NPTX1/SNPH/CYFIP1/DVL1/NGFR/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/ELFN1/FBXO2/BACE1/F2R/INA/RAP1A/AKAP9/KCNQ2/NPTN/HIP1/BSN/ARRB2/DLGAP1/CHAT/STX1A/CHRNA4/PXK/HOMER3/FYN/MET/CAMK2A/BRAF/CACNB4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SHANK2/DOC2A/CDH11/CLSTN2/ERC2/SNAPIN/SLC8A2/BRSK1/KCND3/PLCB1/SHANK1/RAPGEF2/VAMP1/SYT3/RAB3A/PCLO/SSH1/ARHGAP44/PLPPR4/CALB1/GABBR2/SYT11/FMR1/GRM7/PCDH8/ADCY8/OSBPL2/ELOVL4/SYNGR3/SORCS2/RIMBP2/MINK1/CLSTN3/SLC1A4/APBA1/LIN7C/KCNB1
    ## GO:0099537                                                                                                                                                                                                                                                                                                                   STX1B/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/PPFIA3/SYT1/SYN1/AMPH/CASK/ABAT/TBC1D24/CDK5/SV2A/SEPTIN5/EPHB1/MAP1A/GSK3A/PTPRS/TRIO/PRKAR2A/RIMS3/EPHB2/CADPS/SDCBP/SV2B/PIP5K1C/RPS6KA3/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/FARP1/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/PFN2/CAMK2G/KIF5A/SNCA/VPS35/MAPT/EFNB3/ABR/SYT5/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/SLC1A2/GSK3B/PTEN/P2RX3/CNP/UNC13B/TUBB2B/PPFIA2/EPHA4/DNAJC5/NRXN1/SYT7/GIT1/DLG3/SLC18A3/DLG4/FBXL20/PTPRN2/AP2B1/BAIAP2/EEA1/SYNJ1/CNRIP1/APBA2/FLOT1/CHRNB2/GRM2/NCDN/DLGAP4/ADAM22/CACNB3/SYN2/PICK1/RPS6KB1/DLGAP3/SYNGAP1/DTNA/NSG1/NEFH/SYN3/CACNA1E/PCDHB2/CACNB1/SYT2/UNC13A/LZTS1/MAPK1/EXOC4/STXBP5/NEFL/GABRA3/FXR2/PDE9A/GABRB3/PTN/KIF5B/AKAP12/VPS18/SNCG/CPEB3/MICU3/KCND2/GRM4/AKT1/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/KIF1B/FCHSD2/NAPB/GRIK2/STX2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/NAPA/ABL1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SNAP25/SLC12A2/NPR2/SLC17A6/CAMKV/CPLX1/PRRT2/PACSIN2/RPS6KA2/DGKE/NPTX1/SNPH/CYFIP1/DVL1/NGFR/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/ELFN1/FBXO2/BACE1/F2R/INA/RAP1A/AKAP9/KCNQ2/NPTN/HIP1/BSN/ARRB2/DLGAP1/CHAT/STX1A/CHRNA4/PXK/HOMER3/ABHD6/FYN/MET/CAMK2A/BRAF/CACNB4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SHANK2/DOC2A/CDH11/CLSTN2/ERC2/SNAPIN/SLC8A2/BRSK1/KCND3/PLCB1/SHANK1/RAPGEF2/VAMP1/SYT3/RAB3A/PCLO/SSH1/ARHGAP44/PLPPR4/CALB1/GABBR2/SYT11/FMR1/GRM7/PCDH8/ADCY8/OSBPL2/ELOVL4/SYNGR3/SORCS2/RIMBP2/MINK1/CLSTN3/SLC1A4/APBA1/LIN7C/KCNB1
    ## GO:0099536                                                                                                                                                                                                                                                                                    STX1B/GNAQ/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/PPFIA3/SYT1/SYN1/AMPH/CASK/ABAT/TBC1D24/CDK5/SV2A/SEPTIN5/EPHB1/MAP1A/GSK3A/GNA11/PTPRS/TRIO/PRKAR2A/RIMS3/EPHB2/CADPS/SDCBP/SV2B/PIP5K1C/RPS6KA3/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/FARP1/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/PFN2/CAMK2G/KIF5A/SNCA/VPS35/MAPT/EFNB3/ABR/SYT5/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/SLC1A2/GSK3B/PTEN/P2RX3/CNP/UNC13B/TUBB2B/PPFIA2/EPHA4/DNAJC5/NRXN1/SYT7/GIT1/DLG3/SLC18A3/DLG4/FBXL20/PTPRN2/AP2B1/BAIAP2/LY6H/EEA1/SYNJ1/CNRIP1/APBA2/FLOT1/CHRNB2/GRM2/NCDN/DLGAP4/ADAM22/CACNB3/SYN2/GNB1/PICK1/RPS6KB1/DLGAP3/SYNGAP1/DTNA/NSG1/NEFH/SYN3/CACNA1E/PCDHB2/CACNB1/SYT2/UNC13A/LZTS1/MAPK1/EXOC4/STXBP5/NEFL/GABRA3/FXR2/PDE9A/GABRB3/PTN/KIF5B/AKAP12/VPS18/SNCG/CPEB3/MICU3/KCND2/GRM4/AKT1/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/KIF1B/FCHSD2/NAPB/GRIK2/STX2/GRK2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/NAPA/ABL1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SNAP25/SLC12A2/NPR2/SLC17A6/CAMKV/CPLX1/PRRT2/PACSIN2/RPS6KA2/DGKE/NPTX1/SNPH/CYFIP1/DVL1/NGFR/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/ELFN1/FBXO2/BACE1/F2R/INA/RAP1A/AKAP9/KCNQ2/NPTN/HIP1/BSN/ARRB2/DLGAP1/CHAT/STX1A/CHRNA4/PXK/HOMER3/ABHD6/FYN/RELA/MET/CAMK2A/BRAF/CACNB4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SHANK2/DOC2A/CDH11/CLSTN2/ERC2/SNAPIN/SLC8A2/BRSK1/KCND3/PLCB1/SHANK1/RAPGEF2/VAMP1/SYT3/RAB3A/PCLO/SSH1/ARHGAP44/PLPPR4/CALB1/GABBR2/SYT11/FMR1/GRM7/PCDH8/ADCY8/OSBPL2/ELOVL4/SYNGR3/SORCS2/RIMBP2/MINK1/CLSTN3/SLC1A4/APBA1/LIN7C/KCNB1
    ## GO:0007267 STX1B/GNAQ/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/CACNA2D1/PPFIA3/SYT1/SYN1/AMPH/CASK/ABAT/NUDT3/TBC1D24/CDK5/SV2A/SEPTIN5/EPHB1/MAP1A/GSK3A/GNA11/PTPRS/TRIO/GNAS/PRKAR2A/RIMS3/RAC1/EPHB2/CADPS/SDCBP/SV2B/PIP5K1C/RPS6KA3/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/FARP1/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/SNX4/PFN2/CAMK2G/KIF5A/SNCA/EIPR1/PTPRN/VPS35/RAB8B/MAPT/EFNB3/ABR/SYT5/PRKACB/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/SLC1A2/GSK3B/PTEN/P2RX3/CNP/GNAZ/UNC13B/TUBB2B/BRSK2/PPFIA2/EPHA4/DNAJC5/PRKCA/NRXN1/SYT7/GIT1/DLG3/SLC18A3/DLG4/FBXL20/PTPRN2/AP2B1/BAIAP2/LY6H/EEA1/SYNJ1/CNRIP1/OXCT1/APBA2/FLOT1/MPZL1/CHRNB2/GRM2/PANX1/NCDN/DLGAP4/ADAM22/CACNB3/SYN2/GNB1/PICK1/RPS6KB1/ACSL4/SLC25A22/DLGAP3/SYNGAP1/DTNA/NSG1/NEFH/SYN3/PDE1C/CACNA1E/PCDHB2/NRP1/CACNB1/SYT2/UNC13A/LZTS1/MAPK1/EXOC4/STXBP5/NEFL/GABRA3/FXR2/PDE9A/GABRB3/PTN/KIF5B/ITSN1/AKAP12/VPS18/SNCG/CPEB3/MICU3/KCND2/GRM4/RAB1A/AKT1/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/KIF1B/FCHSD2/NAPB/RAB11FIP2/GRIK2/STX2/GPR50/GRK2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/NAPA/ABL1/GLUD1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SNAP25/SLC12A2/NPR2/SLC17A6/CAMKV/CPLX1/PRRT2/PACSIN2/RPS6KA2/DGKE/NPTX1/FGF13/SNPH/CYFIP1/DVL1/NGFR/TOR2A/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/ELFN1/FBXO2/BACE1/F2R/SELENOT/INA/RAP1A/AKAP9/KCNQ2/ADGRG1/NPTN/ISL1/HIP1/EFNB1/BSN/ARRB2/THY1/DLGAP1/CHAT/STX1A/CHRNA4/PXK/HOMER3/ABHD6/FYN/RELA/MET/CAMK2A/C2CD2L/BRAF/LNPEP/CACNB4/TRPM4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SH3KBP1/CYB5R4/SHANK2/DOC2A/CDH11/CLSTN2/ERC2/SNAPIN/SLC8A2/BRSK1/PARK7/KCND3/PLCB1/SHANK1/RAPGEF2/VAMP1/SYT3/RAB3A/RAB11FIP5/PCLO/SSH1/ARHGAP44/PLPPR4/CALB1/EPHA5/GABBR2/SYT11/FMR1/GRM7/ADCY5/PCDH8/RAPGEF4/ADCY8/OSBPL2/ELOVL4/SYNGR3/SORCS2/PCSK1/RIMBP2/MINK1/CLSTN3/SLC1A4/APBA1/TRHDE/LIN7C/KCNB1
    ## GO:0050804                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 STX1B/SYP/GNAO1/PRKAR2B/RTN4/STXBP1/PPFIA3/SYT1/SYN1/CASK/TBC1D24/CDK5/SEPTIN5/EPHB1/MAP1A/PTPRS/TRIO/RIMS3/EPHB2/SV2B/ATAD1/MAP1B/PRKACA/NLGN2/PAFAH1B1/VAMP2/NEO1/NRXN2/MPP2/NTNG2/YWHAG/CACNG8/PFN2/CAMK2G/VPS35/MAPT/EFNB3/ABR/SYT5/PLCL2/PPP3CB/PREPL/PRKCB/PTPRD/GSK3B/PTEN/P2RX3/TUBB2B/PPFIA2/EPHA4/NRXN1/SYT7/GIT1/SLC18A3/DLG4/FBXL20/BAIAP2/CNRIP1/APBA2/FLOT1/CHRNB2/GRM2/NCDN/DLGAP4/ADAM22/PICK1/RPS6KB1/DLGAP3/SYNGAP1/NSG1/NEFH/SYN3/SYT2/UNC13A/LZTS1/STXBP5/NEFL/FXR2/PDE9A/GABRB3/PTN/KIF5B/AKAP12/VPS18/CPEB3/MICU3/GRM4/FAAH/USP46/PPP3CA/PRNP/CAMK2D/CACNA1B/GRIK2/CPLX2/GABBR1/RAB5A/GNAI2/CFL1/GRIA4/SYT4/ABL1/MTMR2/BCR/SLC4A8/RIMS1/YWHAH/RIMS2/SYT13/SLC12A2/CAMKV/CPLX1/PRRT2/PACSIN2/DGKE/CYFIP1/DVL1/NGFR/CAMK2B/PLCL1/MAPK3/GRID1/NTRK2/FBXO2/BACE1/F2R/INA/RAP1A/NPTN/HIP1/BSN/ARRB2/DLGAP1/STX1A/CHRNA4/PXK/HOMER3/FYN/CAMK2A/BRAF/CACNB4/SNX14/DCC/MAPK8IP2/VGF/ADCY1/NLGN3/RAP1B/OPHN1/SHANK2/CDH11/CLSTN2/SNAPIN/SLC8A2/BRSK1/PLCB1/SHANK1/RAPGEF2/RAB3A/SSH1/ARHGAP44/PLPPR4/CALB1/SYT11/FMR1/GRM7/PCDH8/ADCY8/ELOVL4/SORCS2/CLSTN3/APBA1/KCNB1
    ##            Count SetSize DESize UniverseSize
    ## GO:0007268   234     339   2216         7363
    ## GO:0098916   234     339   2216         7363
    ## GO:0099537   236     344   2216         7363
    ## GO:0099536   242     359   2216         7363
    ## GO:0007267   285     462   2216         7363
    ## GO:0050804   173     240   2216         7363

![](mass-spectrometry_files/figure-html/unnamed-chunk-13-2.png)

    ##                    ID                          Description GeneRatio  BgRatio
    ## GO:0022613 GO:0022613 ribonucleoprotein complex biogenesis  351/3189 423/7363
    ## GO:0042254 GO:0042254                  ribosome biogenesis  246/3189 280/7363
    ## GO:0006364 GO:0006364                      rRNA processing  182/3189 205/7363
    ## GO:0016072 GO:0016072               rRNA metabolic process  206/3189 241/7363
    ## GO:0006397 GO:0006397                      mRNA processing  302/3189 400/7363
    ## GO:0008380 GO:0008380                         RNA splicing  267/3189 370/7363
    ##            RichFactor FoldEnrichment oddsRatio   zScore       pvalue
    ## GO:0022613  0.8297872       1.915874  7.046247 16.95803 4.998333e-67
    ## GO:0042254  0.8785714       2.028511 10.178090 15.33657 1.427899e-56
    ## GO:0006364  0.8878049       2.049830 10.923526 13.32444 2.320416e-43
    ## GO:0016072  0.8547718       1.973561  8.166601 13.43134 3.313484e-43
    ## GO:0006397  0.7550000       1.743200  4.350791 13.35939 3.142959e-41
    ## GO:0008380  0.7216216       1.666134  3.611561 11.49157 9.733929e-31
    ##                p.adjust       qvalue
    ## GO:0022613 1.933355e-63 1.723109e-63
    ## GO:0042254 2.761557e-53 2.461247e-53
    ## GO:0006364 2.991789e-40 2.666443e-40
    ## GO:0016072 3.204139e-40 2.855700e-40
    ## GO:0006397 2.431393e-38 2.166987e-38
    ## GO:0008380 6.275140e-28 5.592740e-28
    ##                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   geneID
    ## GO:0022613 MDN1/NOL6/LSG1/DCAF13/BYSL/DHX37/EIF3L/WDR12/RPL7L1/EIF3G/TBL3/GRWD1/RPLP0/WDR36/TSR1/SRFBP1/GEMIN5/EXOSC8/HEATR1/NVL/EXOSC7/FTSJ3/UTP20/DDX52/NOP9/DDX20/ZNF622/WDR55/DDX47/EXOSC10/EIF3C/NOB1/DDX10/UTP14A/EXOSC2/DNTTIP2/URB2/BOP1/YTHDF2/MTREX/GNL3L/NOA1/CHD7/NOL11/SF3A1/DHX29/DDX21/DDX31/ADAR/METTL5/NSUN5/DDX56/DDX27/EIF3H/CD2BP2/NAT10/ZNHIT3/UTP15/EIF3D/MYBBP1A/XRN2/PDCD11/SF3B3/NOP2/NOC4L/CUL4A/SCAF11/EXOSC1/RMP64/DDX51/PES1/RPL7/SLX9/PNO1/KRI1/MRM1/TFB2M/GCFC2/RCL1/EIF3M/LAS1L/SNRPA1/RPF1/URB1/PUF60/EIF3F/NOP16/AATF/REXO4/UTP6/METTL16/CRNKL1/DDX28/EXOSC4/SNRNP40/PRPF3/EIF3E/MRTO4/DDX18/DDX42/GEMIN4/EIF3A/DDX54/SENP3/IMP3/EXOSC9/SF3B1/UTP11/WDR43/RPF2/HSP90AB1/AGO2/SPOUT1/HEATR3/RPS3A/NOL10/NOP14/RRS1/FCF1/PDCD2/PRPF4/RRP1B/COIL/BUD13/GTPBP10/EFL1/PA2G4/NOPCHAP1/NSA2/NUP88/RPP30/EXOSC6/MAK16/FASTKD2/EXOSC3/RPL13A/RPS14/LYAR/DDX3X/YJU2/PAK1IP1/EIF3B/BRIX1/NOL9/NOLC1/RPS27L/RPS6/RRP7A/WBP11/ISG20L2/BMS1/EFTUD2/NOL8/PELP1/PRPF6/RRP1/RPP38/PHF5A/PRMT7/EBNA1BP2/SNRNP200/NHP2/PRPF39/PRPF19/EIF5/RBM42/RCC1L/MRM3/IMP4/EIF2A/STRAP/CLNS1A/AFG2B/SRPK1/EMG1/WDR74/GTPBP4/DROSHA/UTP23/NMD3/USP39/NOC2L/RBM34/SNRPD1/FBL/RPS19BP1/RPS4X/RPS8/XRCC5/TEX10/RPS12/XAB2/SF3B2/ZNF574/TSR3/RPS9/DDX49/TENT4B/MPHOSPH10/UTP4/AFG2A/SART1/SF3A3/SF1/EIF2S3/RPS27A/RPL5/PSIP1/RPS27/RPUSD2/DIS3/DDX55/EIF4A3/EXOSC5/GNL2/TFB1M/RIOK1/TAF9/WDR46/TRMT112/SNRPB2/SDAD1/RPS24/RPS19/UTP18/SFSWAP/RIOX2/CENATAC/ATM/ESF1/ZNF593/RPSA/RRP8/SNRPD3/NOL7/SNRPA/RPUSD3/TARBP2/DHX9/SNRPF/CELF1/NSUN6/RPL27/DDX46/PRPF31/SART3/CLP1/PIH1D1/AAR2/PRMT5/SF3A2/ISY1/SETX/METTL15/C1QBP/NIP7/PRPF8/SYNCRIP/TCOF1/RPS21/GEMIN8/TGS1/NOP10/MTG1/RPP40/SNRNP70/PWP1/MPV17L2/RPL11/DDX39B/NOP53/RPS5/RPS13/SNIP1/PDCD2L/DDX23/WDR3/EIF3K/ERAL1/NPM1/RPL14/EIF3I/PIN4/RRP15/XPO1/USP16/POP4/RRP9/RAN/WDR18/RBM10/DKC1/USP4/HTATSF1/NOM1/FSAF1/UTP25/MTG2/EIF2S2/LUC7L/SRSF9/RPS15/METTL18/RPS28/RIOK2/RPL35/UTP3/MTERF4/RPS25/RPS11/LTV1/AK6/EIF5B/METTL17/PRP4K/LSM3/NGDN/SNRPC/RPL7A/NCBP1/U2AF2/TSR2/NUFIP1/RBM5/TSSC4/WDR75/RPUSD4/YTHDC1/KHDC4/ERI1/SF3B4/ATR/MPHOSPH6/TRMT61B/ABT1/RPL35A/SNRNP35/REXO1/POP7/DIMT1/ZCCHC4/USP36/SF3B6/ZMAT5/SLU7/GEMIN2/SNRPD2/PDCD7/TMA16/KRR1/MTERF3
    ## GO:0042254                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              MDN1/NOL6/LSG1/DCAF13/BYSL/DHX37/WDR12/RPL7L1/TBL3/GRWD1/RPLP0/WDR36/TSR1/SRFBP1/EXOSC8/HEATR1/NVL/EXOSC7/FTSJ3/UTP20/DDX52/NOP9/ZNF622/WDR55/DDX47/EXOSC10/NOB1/DDX10/UTP14A/EXOSC2/DNTTIP2/URB2/BOP1/YTHDF2/MTREX/GNL3L/NOA1/CHD7/NOL11/DHX29/DDX21/DDX31/METTL5/NSUN5/DDX56/DDX27/NAT10/ZNHIT3/UTP15/MYBBP1A/XRN2/PDCD11/NOP2/NOC4L/CUL4A/EXOSC1/RMP64/DDX51/PES1/RPL7/SLX9/PNO1/KRI1/MRM1/TFB2M/RCL1/LAS1L/RPF1/URB1/NOP16/AATF/REXO4/UTP6/METTL16/DDX28/EXOSC4/MRTO4/DDX18/GEMIN4/DDX54/SENP3/IMP3/EXOSC9/UTP11/WDR43/RPF2/SPOUT1/HEATR3/RPS3A/NOL10/NOP14/RRS1/FCF1/PDCD2/RRP1B/GTPBP10/EFL1/PA2G4/NSA2/NUP88/RPP30/EXOSC6/MAK16/FASTKD2/EXOSC3/RPS14/LYAR/DDX3X/PAK1IP1/BRIX1/NOL9/NOLC1/RPS27L/RPS6/RRP7A/WBP11/ISG20L2/BMS1/NOL8/PELP1/RRP1/RPP38/EBNA1BP2/NHP2/EIF5/RCC1L/MRM3/IMP4/EIF2A/AFG2B/EMG1/WDR74/GTPBP4/DROSHA/UTP23/NMD3/NOC2L/RBM34/FBL/RPS19BP1/RPS4X/RPS8/XRCC5/TEX10/RPS12/ZNF574/TSR3/RPS9/DDX49/TENT4B/MPHOSPH10/UTP4/AFG2A/SART1/RPS27A/RPL5/RPS27/RPUSD2/DIS3/DDX55/EIF4A3/EXOSC5/GNL2/TFB1M/RIOK1/WDR46/TRMT112/SDAD1/RPS24/RPS19/UTP18/RIOX2/ESF1/ZNF593/RPSA/RRP8/NOL7/RPUSD3/NSUN6/RPL27/PIH1D1/PRMT5/METTL15/C1QBP/NIP7/TCOF1/RPS21/NOP10/MTG1/RPP40/PWP1/MPV17L2/RPL11/NOP53/RPS5/RPS13/PDCD2L/WDR3/ERAL1/NPM1/RPL14/PIN4/RRP15/XPO1/USP16/POP4/RRP9/RAN/WDR18/RBM10/DKC1/NOM1/FSAF1/UTP25/MTG2/RPS15/METTL18/RPS28/RIOK2/RPL35/UTP3/MTERF4/RPS25/RPS11/LTV1/AK6/EIF5B/METTL17/NGDN/RPL7A/TSR2/WDR75/RPUSD4/ERI1/MPHOSPH6/TRMT61B/ABT1/RPL35A/REXO1/POP7/DIMT1/ZCCHC4/USP36/TMA16/KRR1/MTERF3
    ## GO:0006364                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 MDN1/NOL6/DCAF13/BYSL/DHX37/WDR12/RPL7L1/TBL3/WDR36/TSR1/SRFBP1/EXOSC8/HEATR1/NVL/EXOSC7/FTSJ3/UTP20/DDX52/NOP9/WDR55/DDX47/EXOSC10/NOB1/DDX10/UTP14A/EXOSC2/DNTTIP2/BOP1/YTHDF2/MTREX/CHD7/NOL11/DDX21/METTL5/NSUN5/DDX56/DDX27/NAT10/ZNHIT3/UTP15/XRN2/PDCD11/NOP2/NOC4L/EXOSC1/RMP64/DDX51/PES1/RPL7/SLX9/PNO1/KRI1/MRM1/TFB2M/RCL1/LAS1L/RPF1/URB1/AATF/REXO4/UTP6/METTL16/EXOSC4/MRTO4/DDX18/GEMIN4/DDX54/SENP3/IMP3/EXOSC9/UTP11/WDR43/RPF2/SPOUT1/NOL10/NOP14/RRS1/FCF1/RRP1B/PA2G4/NSA2/RPP30/EXOSC6/MAK16/EXOSC3/RPS14/LYAR/PAK1IP1/BRIX1/NOL9/NOLC1/RPS27L/RPS6/RRP7A/WBP11/BMS1/NOL8/PELP1/RRP1/RPP38/EBNA1BP2/NHP2/MRM3/IMP4/EMG1/WDR74/DROSHA/UTP23/RBM34/FBL/TEX10/TSR3/DDX49/TENT4B/MPHOSPH10/UTP4/SART1/RPL5/RPS27/RPUSD2/DIS3/DDX55/EIF4A3/EXOSC5/TFB1M/RIOK1/WDR46/TRMT112/RPS24/RPS19/UTP18/ESF1/RRP8/NOL7/RPUSD3/NSUN6/RPL27/PIH1D1/PRMT5/METTL15/RPS21/NOP10/RPP40/PWP1/RPL11/NOP53/RPS13/WDR3/RPL14/PIN4/RRP15/POP4/RRP9/WDR18/DKC1/FSAF1/UTP25/RPS15/METTL18/RPS28/RIOK2/RPL35/UTP3/MTERF4/RPS25/AK6/NGDN/RPL7A/TSR2/WDR75/RPUSD4/ERI1/MPHOSPH6/TRMT61B/ABT1/RPL35A/REXO1/POP7/DIMT1/ZCCHC4/USP36/KRR1
    ## GO:0016072                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 MDN1/NOL6/DCAF13/BYSL/DHX37/WDR12/POLR1A/RPL7L1/TBL3/WDR36/TSR1/SRFBP1/EXOSC8/HEATR1/NVL/EXOSC7/FTSJ3/UTP20/DDX52/NOP9/WDR55/DDX47/EXOSC10/NOB1/DDX10/UTP14A/EXOSC2/DNTTIP2/BOP1/YTHDF2/MTREX/CHD7/NOL11/DDX21/METTL5/NSUN5/DDX56/DDX27/NAT10/ZNHIT3/UTP15/XRN2/PDCD11/NOP2/NOC4L/GTF3C1/EXOSC1/RMP64/DDX51/PES1/RPL7/SLX9/PNO1/KRI1/MRM1/TFB2M/CREBBP/RCL1/LAS1L/RPF1/URB1/AATF/REXO4/UTP6/METTL16/EXOSC4/GTF3C4/MRTO4/DDX18/GEMIN4/DDX54/SENP3/IMP3/EXOSC9/UTP11/WDR43/RPF2/SPOUT1/NOL10/NOP14/RRS1/FCF1/RRP1B/PA2G4/NCL/NSA2/RPP30/EXOSC6/MAK16/EXOSC3/RPS14/LYAR/GTF3C5/PAK1IP1/BRIX1/NOL9/NOLC1/RPS27L/RPS6/RRP7A/WBP11/BMS1/POLR1B/NOL8/PELP1/RRP1/RPP38/NIFK/EBNA1BP2/NHP2/MRM3/IMP4/POLR1G/EMG1/WDR74/DROSHA/UTP23/RBM34/FBL/TEX10/TSR3/DDX49/TENT4B/MPHOSPH10/UTP4/POLR1C/GTF3C2/POLR2E/SART1/SMARCB1/RPL5/RPS27/RPUSD2/DIS3/DDX55/EIF4A3/EXOSC5/TFB1M/RIOK1/WDR46/TRMT112/GTF3C3/RPS24/RPS19/UTP18/ESF1/RRP8/NOL7/RPUSD3/NSUN6/RPL27/PIH1D1/PRMT5/METTL15/TCOF1/RPS21/NOP10/RPP40/PWP1/RPL11/NOP53/RPS13/WDR3/RPL14/SMARCA4/PIN4/TOP1/RRP15/POP4/RRP9/WDR18/POLR1F/DKC1/FSAF1/UTP25/RPS15/METTL18/RNF10/RPS28/RIOK2/RPL35/UTP3/MTERF4/RPS25/AK6/NGDN/RPL7A/POLR1H/TSR2/POLR1D/WDR75/RPUSD4/POLR1E/ERI1/SLFN13/MPHOSPH6/TRMT61B/ABT1/RPL35A/REXO1/POP7/DIMT1/ZCCHC4/USP36/DIS3L/KRR1
    ## GO:0006397                                                                                                                                                                                                                                                            CSTF3/CPSF2/PTBP1/CWC27/GEMIN5/ZCCHC8/DDX20/WDR33/DDX47/ZC3H14/SUPT6H/CDC40/TRMT6/PUS7/CPSF1/MTREX/NUP98/SF3A1/ADAR/CD2BP2/XRN2/THOC1/CSTF1/PAPOLA/SF3B3/SCAF11/TFIP11/PABPC1/CHD8/IVNS1ABP/GCFC2/SNRPA1/TSEN34/PUS1/PUF60/PPIL2/RBBP6/METTL16/CRNKL1/VIRMA/SNRNP40/PRPF3/CWC22/DDX42/PPWD1/THOC6/GEMIN4/RBM28/AQR/SF3B1/DHX8/NSUN2/DHX16/HNRNPF/CCAR2/C9orf78/IWS1/PRPF4/RRP1B/H1-3/COIL/LEO1/BUD13/NCL/RPRD2/DHX38/CPSF4/PAF1/CPSF3/YJU2/FAM50A/CWF19L2/NSRP1/TBRG4/RBM7/WBP11/SAP30BP/EFTUD2/PRKRIP1/SSU72/PRPF6/PHF5A/ILF3/SYMPK/CDC73/TIAL1/PRMT7/DCPS/WDR70/SNRNP200/CACTIN/ZRANB2/PRPF39/THOC7/TSEN2/PRDX6/PRPF19/RBM42/STRAP/CBLL1/CLNS1A/SRPK1/RBM17/USP39/PPP4R2/DDX5/CTNNBL1/SNRPD1/RBM6/DHX15/SNW1/QKI/ZNF326/PAPOLG/DHX40/XAB2/SF3B2/RBM4/CDC5L/TENT4B/SMU1/KAT8/CDK9/SART1/SF3A3/SF1/THOC5/DUS3L/PSIP1/PAXBP1/RPUSD2/CMTR1/PPP1R8/TCERG1/ESS2/EIF4A3/PLRG1/METTL3/TTF2/TSEN15/SNRPB2/RNGTT/RBM25/RPRD1A/SMNDC1/SFSWAP/HNRNPA1/CENATAC/BUD31/SNRPD3/SNRPA/RPUSD3/DHX9/HNRNPM/SNRPF/CELF1/TRMT61A/DDX46/PRPF31/SART3/CLP1/DHX36/AAR2/PRMT5/SF3A2/RBM41/ISY1/SETX/SRRM2/C1QBP/PRPF8/SYNCRIP/PCF11/GEMIN8/TRMT2A/TGS1/NUDT21/SNRNP70/CDK12/HNRNPH3/CWC25/DDX39B/CDK13/SRSF11/PPIL4/KIN/SNIP1/SON/YBX1/DDX23/WTAP/RBM14/THOC3/AKAP8L/RBM47/RBM15/CDK11B/PUS7L/ESRP1/DDX39A/SRSF2/FIP1L1/MTPAP/PNPT1/IK/RBM10/FASTKD5/TENT2/USP4/HTATSF1/PQBP1/THOC2/PRPF40A/SYF2/LUC7L/SRSF9/PRMT9/TRUB1/PPIE/TRUB2/PAN2/WBP4/ECD/CSTF2/CCNL2/PRPF38B/SUGP1/THRAP3/TUT1/GRSF1/RSRC1/ZPR1/CPSF7/AHCYL1/ANGEL2/ZC3H13/NONO/RBM19/RNF113A/GPATCH1/DAZAP1/CWF19L1/PRP4K/YJU2B/LSM3/SNRPC/DNAJC17/NCBP1/ALKBH5/METTL14/CSTF2T/RBM3/U2AF2/PTCD2/RBM22/SRRM1/PRPF38A/AKAP17A/ZNF830/RBM5/TSSC4/RPUSD4/YTHDC1/H1-2/HDAC7/CWC15/KHDC4/ACIN1/RNPS1/SF3B4/PNN/GPKOW/PAN3/PABPN1/NKAP/TRMT61B/HNRNPC/HSF1/PSME3IP1/TSEN54/SNRNP35/U2AF1/ARL6IP4/DDX41/MBNL1/CCNB1/HNRNPL/SF3B6/CASC3/ZMAT5/SLU7/RBM8A/ZFP36L1/RNPC3/GEMIN2/SAP18/SNRPD2/PDCD7/MFAP1/DBR1/ALYREF/WDR83
    ## GO:0008380                                                                                                                                                                                                                                                                                                                                                                                                                                                                              PTBP1/CWC27/GEMIN5/ZCCHC8/DDX20/DDX47/ZC3H14/SUPT6H/CDC40/PUS7/MTREX/NUP98/POLR2A/SF3A1/FAM98A/CD2BP2/THOC1/SF3B3/SCAF11/TFIP11/PABPC1/RBM12/IVNS1ABP/GCFC2/SNRPA1/TSEN34/PUS1/PUF60/PPIL2/METTL16/CRNKL1/VIRMA/SNRNP40/PRPF3/CWC22/DDX42/PPWD1/THOC6/GEMIN4/RBM28/AQR/SF3B1/DHX8/PRMT1/DHX16/HNRNPF/CCAR2/C9orf78/IWS1/PRPF4/RRP1B/H1-3/COIL/BUD13/NCL/DHX38/YJU2/FAM50A/CWF19L2/NSRP1/RBM7/WBP11/SAP30BP/EFTUD2/TRPT1/PRKRIP1/PRPF6/PHF5A/ILF3/TIAL1/PRMT7/DCPS/WDR70/SNRNP200/CACTIN/ZRANB2/PRPF39/THOC7/TSEN2/PRDX6/PRPF19/RBM42/STRAP/CLNS1A/SRPK1/RBM17/USP39/PPP4R2/DDX5/CTNNBL1/SNRPD1/RBM6/DHX15/SNW1/QKI/ZNF326/DHX40/XAB2/SF3B2/RBM4/CDC5L/MPHOSPH10/SMU1/SART1/SF3A3/SF1/THOC5/PSIP1/PAXBP1/PPP1R8/TCERG1/ESS2/EIF4A3/PLRG1/METTL3/RPS26/TAF9/TTF2/TSEN15/SNRPB2/RBM25/SMNDC1/SFSWAP/HNRNPA1/TAF10/CENATAC/BUD31/SNRPD3/ZNF638/SNRPA/DHX9/HNRNPM/SNRPF/CELF1/DDX46/PRPF31/SART3/CLP1/AAR2/PRMT5/SF3A2/RBM41/ISY1/SETX/SRRM2/C1QBP/PRPF8/SYNCRIP/GEMIN8/TGS1/ATXN7L3/SNRNP70/CDK12/HNRNPH3/CWC25/DDX39B/CDK13/SRSF11/PPIL4/KIN/RPS13/SNIP1/SON/YBX1/DDX23/WTAP/CLK2/RBM14/THOC3/AKAP8L/RBM47/RBM15/CDK11B/ESRP1/DDX39A/SRSF2/IK/FUS/RBM10/PPIG/USP4/HTATSF1/PQBP1/THOC2/PRPF40A/SYF2/TAF12/LUC7L/SRSF9/PPIE/WBP4/ECD/CCNL2/PRPF38B/SUGP1/THRAP3/GRSF1/TADA3/RSRC1/ZPR1/ANGEL2/ZC3H13/NONO/RBM19/RNF113A/GPATCH1/DAZAP1/CWF19L1/PRP4K/YJU2B/RTRAF/LSM3/SNRPC/ZC3H10/DNAJC17/NCBP1/METTL14/ENY2/RBM3/U2AF2/RBM22/SRRM1/PRPF38A/AKAP17A/ZNF830/RBM5/TSSC4/KAT2A/RPUSD4/YTHDC1/H1-2/SUPT7L/CWC15/KHDC4/ACIN1/TMBIM6/RNPS1/SF3B4/PNN/SUPT20H/GPKOW/NKAP/HNRNPC/PSME3IP1/TSEN54/SNRNP35/C2orf49/U2AF1/ARL6IP4/DDX41/MBNL1/HNRNPL/SF3B6/CASC3/ZMAT5/SLU7/RBM8A/RNPC3/GEMIN2/SAP18/SNRPD2/PDCD7/TAF5L/MFAP1/DBR1/ALYREF/WDR83
    ##            Count SetSize DESize UniverseSize
    ## GO:0022613   351     423   3189         7363
    ## GO:0042254   246     280   3189         7363
    ## GO:0006364   182     205   3189         7363
    ## GO:0016072   206     241   3189         7363
    ## GO:0006397   302     400   3189         7363
    ## GO:0008380   267     370   3189         7363

![](mass-spectrometry_files/figure-html/unnamed-chunk-13-3.png)

The background consists of unique mapped genes with valid comparison
statistics. Empty enrichment results are valid and should not be
interpreted as evidence of no biological effect.

## Processing history and export

``` r

report <- tempfile(fileext = ".md")
ProtPipe2::generate_preprocessing_report(processed, output_file = report)
```

    ## Preprocessing report written to: /tmp/Rtmp3kU9mI/file2459172f9a11.md

``` r

cat(readLines(report), sep = "\n")
```

    ## Warning in readLines(report): incomplete final line found on
    ## '/tmp/Rtmp3kU9mI/file2459172f9a11.md'

    ## # Preprocessing Report
    ## 
    ## 
    ## _Generated on 2026-12-15_
    ## 
    ## 
    ## 
    ## ### Step 1: apply_min_intensity
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - LOD :  0
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 0 proteins removed.
    ## 
    ## ### Step 2: filter_by_detection_rate
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - feature_percent :  50
    ## 
    ## - sample_percent :  0
    ## 
    ## - detection_assay :  detected
    ## 
    ## - order :  features_then_samples
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 1063 features removed; 8056 retained.
    ## 
    ## - 0 samples removed; 42 retained.
    ## 
    ## - Measured abundance values were preserved; no below-reference values were replaced or imputed.
    ## 
    ## ### Step 3: filter_by_detection_rate
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - feature_percent :  0
    ## 
    ## - sample_percent :  50
    ## 
    ## - detection_assay :  detected
    ## 
    ## - order :  features_then_samples
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 0 features removed; 8056 retained.
    ## 
    ## - 0 samples removed; 42 retained.
    ## 
    ## - Measured abundance values were preserved; no below-reference values were replaced or imputed.
    ## 
    ## ### Step 4: log2_transform
    ## 
    ## 
    ## 
    ## 
    ## 
    ## 
    ## 
    ## ### Step 5: median_normalize
    ## 
    ## 
    ## 
    ## 
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - global median: 13.8489923958831 - additive centering on log2 scale
    ## 
    ## ### Step 6: impute_left_dist
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - shift :  1.8
    ## 
    ## - scale :  0.3
    ## 
    ## - seed :  666
    ## 
    ## - method :  sample
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 18602 values imputed; 0 remain missing.

``` r

ProtPipe2::export_protpipe_results(processed, output_dir = "protpipe-results")
write.table(de, "differential-results.tsv", sep = "\t", row.names = FALSE)
saveRDS(pathways, "pathways.rds")
```

## Session information

``` r

sessionInfo()
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] SummarizedExperiment_1.42.0 Biobase_2.72.0             
    ##  [3] GenomicRanges_1.64.0        Seqinfo_1.2.0              
    ##  [5] IRanges_2.46.0              S4Vectors_0.50.3           
    ##  [7] BiocGenerics_0.58.1         generics_0.1.4             
    ##  [9] MatrixGenerics_1.24.0       matrixStats_1.6.0          
    ## [11] ProtPipe2_0.99.0           
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RColorBrewer_1.1-3      ggdendro_0.2.0          jsonlite_2.0.0         
    ##   [4] tidydr_0.0.7            umap_0.2.10.0           magrittr_2.0.5         
    ##   [7] ggtangle_0.1.6          farver_2.1.2            rmarkdown_2.32         
    ##  [10] fs_2.1.0                ragg_1.6.0              vctrs_0.7.4            
    ##  [13] memoise_2.0.1           ggtree_4.2.1            askpass_1.2.1          
    ##  [16] rstatix_1.1.0           htmltools_0.5.9         S4Arrays_1.12.1        
    ##  [19] broom_1.0.13            SparseArray_1.12.3      Formula_1.2-6          
    ##  [22] gridGraphics_0.5-1      sass_0.5.0              bslib_0.12.0           
    ##  [25] htmlwidgets_1.6.4       desc_1.4.3              plyr_1.8.9             
    ##  [28] httr2_1.3.0             cachem_1.1.0            igraph_2.3.4           
    ##  [31] lifecycle_1.0.5         pkgconfig_2.0.3         gson_0.2.2             
    ##  [34] Matrix_1.7-6            R6_2.6.1                fastmap_1.2.0          
    ##  [37] digest_0.6.39           aplot_0.3.2             enrichplot_1.32.1      
    ##  [40] ggnewscale_0.5.2        patchwork_1.3.2         AnnotationDbi_1.74.0   
    ##  [43] aisdk_1.4.12            ps_1.9.3                RSpectra_0.16-2        
    ##  [46] textshaping_1.1.0       RSQLite_3.54.1          org.Hs.eg.db_3.23.1    
    ##  [49] ggpubr_1.0.0            labeling_0.4.3          polyclip_1.10-7        
    ##  [52] httr_1.4.9              abind_1.4-8             compiler_4.6.2         
    ##  [55] fontquiver_0.2.1        bit64_4.8.6             withr_3.0.3            
    ##  [58] S7_1.0.1                backports_1.5.1         carData_3.0-6          
    ##  [61] DBI_1.4.0               ggforce_0.6.0           ggsignif_0.6.4         
    ##  [64] MASS_7.3-66             openssl_3.0.0           DelayedArray_0.38.2    
    ##  [67] tools_4.6.2             otel_0.3.0              scatterpie_0.2.6       
    ##  [70] ape_5.8-1               glue_1.8.1              callr_3.8.0            
    ##  [73] nlme_3.1-171            GOSemSim_2.38.3         grid_4.6.2             
    ##  [76] cluster_2.1.8.3         reshape2_1.4.5          gtable_0.3.6           
    ##  [79] tidyr_1.3.2             data.table_1.18.6.1     car_3.1-5              
    ##  [82] XVector_0.52.0          ggrepel_0.9.8           pillar_1.11.1          
    ##  [85] stringr_1.6.0           yulab.utils_0.2.7       limma_3.68.5           
    ##  [88] splines_4.6.2           tweenr_2.0.3            dplyr_1.2.1            
    ##  [91] treeio_1.36.1           lattice_0.23-1          bit_4.6.0              
    ##  [94] tidyselect_1.2.1        fontLiberation_0.1.0    GO.db_3.23.1           
    ##  [97] Biostrings_2.80.2       knitr_1.52              fontBitstreamVera_0.1.1
    ## [100] xfun_0.63               statmod_1.5.2           stringi_1.8.9          
    ## [103] lazyeval_0.2.3          ggfun_0.2.3             yaml_2.3.12            
    ## [106] evaluate_1.0.5          qvalue_2.44.0           gdtools_0.6.0          
    ## [109] tibble_3.3.1            ggplotify_0.1.4         cli_3.6.6              
    ## [112] reticulate_1.48.0       systemfonts_1.3.6       processx_3.10.0        
    ## [115] jquerylib_0.1.4         Rcpp_1.1.2              png_0.1-9              
    ## [118] parallel_4.6.2          pkgdown_2.2.1           ggplot2_4.0.5          
    ## [121] blob_1.3.0              clusterProfiler_4.20.3  DOSE_4.6.0             
    ## [124] viridisLite_0.4.3       tidytree_0.5.0          ggiraph_0.9.9          
    ## [127] enrichit_0.2.8          scales_1.4.0            purrr_1.2.2            
    ## [130] crayon_1.5.3            rlang_1.3.0             cowplot_1.2.0          
    ## [133] KEGGREST_1.52.2
