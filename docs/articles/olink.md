# Olink: NPX group comparison

[Launch Shiny App](https://niacard.shinyapps.io/ProtPipe_shiny/) \|
[GitHub repository](https://github.com/NIH-CARD/ProtPipe2) \| [Project
home](https://nih-card.github.io/ProtPipe2/)

## Scientific question and data

Demonstrate a two-group comparison using the example distributed with
OlinkAnalyze. This is not the publication cohort. Install the optional
dependency before rendering this article.

``` r

install.packages("OlinkAnalyze")
```

``` r

library(ProtPipe2)
```

    ## Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
    ## 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'

``` r

library(SummarizedExperiment)
```

    ## Loading required package: MatrixGenerics

    ## Loading required package: matrixStats

    ## 
    ## Attaching package: 'MatrixGenerics'

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    ##     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    ##     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    ##     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    ##     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    ##     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    ##     colWeightedMeans, colWeightedMedians, colWeightedSds,
    ##     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    ##     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    ##     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    ##     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    ##     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    ##     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    ##     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    ##     rowWeightedSds, rowWeightedVars

    ## Loading required package: GenomicRanges

    ## Loading required package: stats4

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## Loading required package: Seqinfo

    ## Loading required package: Biobase

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## 
    ## Attaching package: 'Biobase'

    ## The following object is masked from 'package:MatrixGenerics':
    ## 
    ##     rowMedians

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     anyMissing, rowMedians

``` r

knitr::opts_chunk$set(fig.width = 8, fig.height = 5)
```

## Import

``` r

manifest <- read.delim(system.file("extdata", "manifest.tsv", package = "ProtPipe2"))
head(manifest)
```

    ##   SampleID  Batch Age  Condition
    ## 1       A1 Batch1  55 TreatmentA
    ## 2       A2 Batch1  56 TreatmentA
    ## 3       A3 Batch1  51 TreatmentA
    ## 4       A4 Batch1  34 TreatmentA
    ## 5       A5 Batch2  52 TreatmentB
    ## 6       A6 Batch2  61    Control

``` r

se <- ProtPipe2::create_se_from_olink(OlinkAnalyze::npx_data1, condition = manifest)
```

    ## Excluded 3 Olink sample(s) with QC warnings.

## Inspect the imported data

``` r

dim(se)
```

    ## [1] 184 155

``` r

head(as.data.frame(colData(se)))
```

    ##      Batch Age  Condition base_condition
    ## A1  Batch1  55 TreatmentA             A1
    ## A10 Batch1  38 TreatmentA            A10
    ## A11 Batch1  52 TreatmentA            A11
    ## A12 Batch2  57 TreatmentB            A12
    ## A13 Batch2  61 TreatmentB            A13
    ## A14 Batch2  59 TreatmentA            A14

``` r

head(as.data.frame(rowData(se)))
```

    ##   Protein_Group  Genes  OlinkID       LOD
    ## 1        O00300    OPG OID00479 0.0000000
    ## 2        O00533   CHL1 OID01216 2.3684666
    ## 3        O14625 CXCL11 OID00486 0.0000000
    ## 4        O14786   NRP1 OID01217 0.1563203
    ## 5        O14788 TRANCE OID00521 0.0000000
    ## 6        O15031 PLXNB2 OID01218 0.2607810

``` r

assayNames(se)
```

    ## [1] "intensities" "detected"

``` r

ProtPipe2::plot_pg_counts(se)
```

![](olink_files/figure-html/unnamed-chunk-3-1.png)

``` r

ProtPipe2::plot_pg_intensities(se)
```

![](olink_files/figure-html/unnamed-chunk-3-2.png)

``` r

ProtPipe2::plot_correlation_heatmap(se)
```

![](olink_files/figure-html/unnamed-chunk-3-3.png)

Inspect sample counts and distributions before selecting exclusions.
Correlation alone does not establish sample quality. \## Detection rate
and intensity thresholds

NPX detection uses plate-specific LOD and assay QC flags. Below-LOD NPX
values are retained. CV on NPX is not appropriate because NPX is already
logarithmic.

``` r

head(ProtPipe2::get_detection_rates(se))
```

    ##     level id detection_rate
    ## 1 Feature  1       99.35484
    ## 2 Feature  2       98.06452
    ## 3 Feature  3       94.19355
    ## 4 Feature  4       98.06452
    ## 5 Feature  5       94.83871
    ## 6 Feature  6       98.06452

``` r

ProtPipe2::plot_detection_rates(se, feature_percent = 10, sample_percent = 10)
```

![](olink_files/figure-html/unnamed-chunk-4-1.png)

``` r

thresholded <- se
summary(rowMeans(assay(se, "detected"), na.rm = TRUE))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.8968  0.9226  0.9419  0.9464  0.9742  1.0000

``` r

head(as.data.frame(rowData(se)))
```

    ##   Protein_Group  Genes  OlinkID       LOD
    ## 1        O00300    OPG OID00479 0.0000000
    ## 2        O00533   CHL1 OID01216 2.3684666
    ## 3        O14625 CXCL11 OID00486 0.0000000
    ## 4        O14786   NRP1 OID01217 0.1563203
    ## 5        O14788 TRANCE OID00521 0.0000000
    ## 6        O15031 PLXNB2 OID01218 0.2607810

## Protein filtering and sample filtering

These permissive thresholds illustrate the workflow, not universal
recommendations. Sample detection is recalculated after feature
filtering.

``` r

features <- ProtPipe2::filter_by_detection_rate(thresholded, feature_percent = 10, sample_percent = 0)
ProtPipe2::plot_detection_rates(features, feature_percent = 0, sample_percent = 10)
```

![](olink_files/figure-html/unnamed-chunk-6-1.png)

``` r

filtered <- ProtPipe2::filter_by_detection_rate(features, feature_percent = 0, sample_percent = 10)
rbind(imported = dim(se), feature_filtered = dim(features), sample_filtered = dim(filtered))
```

    ##                  [,1] [,2]
    ## imported          184  155
    ## feature_filtered  184  155
    ## sample_filtered   184  155

``` r

setdiff(colnames(features), colnames(filtered))
```

    ## character(0)

## Transformation and normalization

NPX is already log2-scaled; skip transformation.

``` r

transformed <- filtered
```

``` r

ProtPipe2::plot_pg_intensities(transformed)
```

![](olink_files/figure-html/unnamed-chunk-8-1.png)

``` r

mean_demo <- ProtPipe2::mean_normalize(transformed)
median_demo <- ProtPipe2::median_normalize(transformed)
ProtPipe2::plot_pg_intensities(mean_demo)
```

![](olink_files/figure-html/unnamed-chunk-8-2.png)

``` r

ProtPipe2::plot_pg_intensities(median_demo)
```

![](olink_files/figure-html/unnamed-chunk-8-3.png)

``` r

processed <- transformed
```

Additional normalization is demonstrated but not applied to the main
vendor-processed workflow. \## Missing-value imputation

``` r

sum(!is.finite(assay(processed)))
```

    ## [1] 0

``` r

before_imputation <- processed
if (anyNA(assay(processed))) {
  imputation_demo <- ProtPipe2::impute_mean(processed)
  print(sum(is.na(assay(imputation_demo))))
}
# Main workflow retains reported values and uses complete features.
processed <- processed[rowSums(!is.finite(assay(processed))) == 0, ]
c(before = sum(is.na(assay(before_imputation))), after = sum(is.na(assay(processed))))
```

    ## before  after 
    ##      0      0

``` r

ProtPipe2::plot_pg_intensities(processed)
```

![](olink_files/figure-html/unnamed-chunk-9-1.png) Mean imputation is
optional for genuine missing values only. Complete-case selection may
introduce bias. Below-reference reported values are not imputed. See the
[imputation
tutorial](https://nih-card.github.io/ProtPipe2/docs/articles/missing-value-imputation.md)
for other methods. \## Batch diagnostics and correction

The following batch labels are synthetic, alternating within each group.
They demonstrate the API only; no real batch effect is inferred or
removed in the main analysis.

``` r

condition <- "Condition"
batch_demo <- processed
groups <- as.character(colData(batch_demo)[[condition]])
colData(batch_demo)$DemoBatch <- factor(ave(seq_along(groups), groups, FUN = function(i) rep(1:2, length.out = length(i))))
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

    ##       batch covariate     method association   n n_missing label
    ## 1 DemoBatch Condition Cramer's V  0.01041243 155         0  0.01
    ## $design_matrix
    ##                     (Intercept) DemoBatch2 ConditionTreatmentA
    ## A1                            1          0                   1
    ## A10                           1          1                   1
    ## A11                           1          0                   1
    ## A12                           1          0                   0
    ## A13                           1          1                   0
    ## A14                           1          1                   1
    ## A16                           1          0                   1
    ## A18                           1          0                   0
    ## A19                           1          1                   1
    ## A2                            1          0                   1
    ## A20                           1          1                   0
    ## A21                           1          0                   0
    ## A22                           1          1                   1
    ## A23                           1          0                   0
    ## A24                           1          0                   1
    ## A25                           1          1                   1
    ## A26                           1          1                   0
    ## A27                           1          1                   0
    ## A28                           1          0                   1
    ## A29                           1          0                   0
    ## A3                            1          1                   1
    ## A30                           1          0                   1
    ## A31                           1          0                   0
    ## A32                           1          1                   1
    ## A33                           1          0                   1
    ## A35                           1          1                   0
    ## A36                           1          1                   1
    ## A37                           1          1                   0
    ## A38                           1          0                   0
    ## A39                           1          0                   1
    ## A4                            1          1                   1
    ## A40                           1          0                   1
    ## A41                           1          1                   1
    ## A42                           1          0                   0
    ## A43                           1          0                   1
    ## A44                           1          1                   0
    ## A45                           1          1                   0
    ## A46                           1          0                   0
    ## A47                           1          1                   1
    ## A48                           1          0                   1
    ## A49                           1          0                   0
    ## A5                            1          1                   0
    ## A50                           1          0                   0
    ## A51                           1          1                   1
    ## A52                           1          1                   0
    ## A53                           1          0                   1
    ## A54                           1          1                   1
    ## A55                           1          1                   0
    ## A56                           1          0                   0
    ## A57                           1          0                   0
    ## A58                           1          0                   1
    ## A59                           1          1                   1
    ## A6                            1          1                   0
    ## A60                           1          0                   0
    ## A61                           1          1                   0
    ## A62                           1          0                   1
    ## A63                           1          0                   0
    ## A64                           1          1                   0
    ## A65                           1          1                   1
    ## A66                           1          0                   1
    ## A67                           1          1                   0
    ## A68                           1          0                   0
    ## A69                           1          1                   0
    ## A7                            1          0                   0
    ## A70                           1          1                   1
    ## A71                           1          0                   0
    ## A72                           1          0                   1
    ## A73                           1          1                   0
    ## A74                           1          1                   0
    ## A75                           1          0                   0
    ## A76                           1          0                   0
    ## A77                           1          1                   0
    ## A8                            1          1                   0
    ## A9                            1          0                   0
    ## B1                            1          1                   0
    ## B10                           1          0                   0
    ## B11                           1          1                   0
    ## B12                           1          0                   0
    ## B13                           1          0                   0
    ## B14                           1          1                   1
    ## B15                           1          0                   1
    ## B16                           1          1                   0
    ## B17                           1          0                   0
    ## B18                           1          1                   0
    ## B19                           1          1                   1
    ## B2                            1          0                   1
    ## B20                           1          1                   1
    ## B21                           1          1                   0
    ## B22                           1          0                   0
    ## B23                           1          0                   0
    ## B24                           1          1                   0
    ## B25                           1          0                   1
    ## B26                           1          0                   0
    ## B27                           1          1                   1
    ## B28                           1          1                   0
    ## B29                           1          1                   0
    ## B3                            1          0                   0
    ## B30                           1          0                   0
    ## B31                           1          0                   1
    ## B32                           1          1                   1
    ## B33                           1          0                   1
    ## B34                           1          1                   0
    ## B35                           1          0                   0
    ## B36                           1          1                   0
    ## B37                           1          1                   1
    ## B38                           1          1                   0
    ## B39                           1          0                   0
    ## B4                            1          1                   0
    ## B40                           1          0                   1
    ## B41                           1          1                   1
    ## B42                           1          0                   0
    ## B43                           1          0                   0
    ## B44                           1          1                   0
    ## B45                           1          0                   1
    ## B46                           1          1                   0
    ## B47                           1          0                   0
    ## B48                           1          0                   0
    ## B49                           1          1                   1
    ## B5                            1          1                   0
    ## B50                           1          0                   0
    ## B51                           1          0                   1
    ## B52                           1          1                   1
    ## B53                           1          1                   0
    ## B54                           1          1                   0
    ## B55                           1          0                   0
    ## B56                           1          0                   1
    ## B57                           1          1                   1
    ## B58                           1          0                   1
    ## B59                           1          0                   0
    ## B6                            1          1                   1
    ## B60                           1          1                   0
    ## B61                           1          1                   0
    ## B62                           1          0                   0
    ## B63                           1          0                   0
    ## B64                           1          0                   1
    ## B65                           1          1                   1
    ## B66                           1          1                   0
    ## B67                           1          1                   0
    ## B68                           1          0                   0
    ## B69                           1          1                   0
    ## B7                            1          0                   1
    ## B70                           1          0                   0
    ## B71                           1          0                   0
    ## B72                           1          1                   0
    ## B73                           1          0                   0
    ## B74                           1          1                   1
    ## B75                           1          1                   0
    ## B76                           1          0                   1
    ## B77                           1          1                   0
    ## B78                           1          0                   0
    ## B79                           1          0                   0
    ## B8                            1          1                   1
    ## B9                            1          1                   0
    ## CONTROL_SAMPLE_AS.1           1          0                   0
    ## CONTROL_SAMPLE_AS.2           1          1                   0
    ##                     ConditionTreatmentB
    ## A1                                    0
    ## A10                                   0
    ## A11                                   0
    ## A12                                   1
    ## A13                                   1
    ## A14                                   0
    ## A16                                   0
    ## A18                                   1
    ## A19                                   0
    ## A2                                    0
    ## A20                                   1
    ## A21                                   1
    ## A22                                   0
    ## A23                                   0
    ## A24                                   0
    ## A25                                   0
    ## A26                                   1
    ## A27                                   0
    ## A28                                   0
    ## A29                                   1
    ## A3                                    0
    ## A30                                   0
    ## A31                                   0
    ## A32                                   0
    ## A33                                   0
    ## A35                                   0
    ## A36                                   0
    ## A37                                   1
    ## A38                                   1
    ## A39                                   0
    ## A4                                    0
    ## A40                                   0
    ## A41                                   0
    ## A42                                   0
    ## A43                                   0
    ## A44                                   0
    ## A45                                   1
    ## A46                                   0
    ## A47                                   0
    ## A48                                   0
    ## A49                                   1
    ## A5                                    1
    ## A50                                   1
    ## A51                                   0
    ## A52                                   0
    ## A53                                   0
    ## A54                                   0
    ## A55                                   1
    ## A56                                   1
    ## A57                                   0
    ## A58                                   0
    ## A59                                   0
    ## A6                                    0
    ## A60                                   0
    ## A61                                   1
    ## A62                                   0
    ## A63                                   1
    ## A64                                   0
    ## A65                                   0
    ## A66                                   0
    ## A67                                   1
    ## A68                                   0
    ## A69                                   0
    ## A7                                    1
    ## A70                                   0
    ## A71                                   0
    ## A72                                   0
    ## A73                                   0
    ## A74                                   1
    ## A75                                   0
    ## A76                                   1
    ## A77                                   1
    ## A8                                    0
    ## A9                                    0
    ## B1                                    0
    ## B10                                   0
    ## B11                                   0
    ## B12                                   0
    ## B13                                   1
    ## B14                                   0
    ## B15                                   0
    ## B16                                   1
    ## B17                                   1
    ## B18                                   1
    ## B19                                   0
    ## B2                                    0
    ## B20                                   0
    ## B21                                   0
    ## B22                                   1
    ## B23                                   0
    ## B24                                   0
    ## B25                                   0
    ## B26                                   0
    ## B27                                   0
    ## B28                                   1
    ## B29                                   0
    ## B3                                    0
    ## B30                                   1
    ## B31                                   0
    ## B32                                   0
    ## B33                                   0
    ## B34                                   1
    ## B35                                   1
    ## B36                                   1
    ## B37                                   0
    ## B38                                   0
    ## B39                                   1
    ## B4                                    1
    ## B40                                   0
    ## B41                                   0
    ## B42                                   0
    ## B43                                   1
    ## B44                                   0
    ## B45                                   0
    ## B46                                   1
    ## B47                                   0
    ## B48                                   1
    ## B49                                   0
    ## B5                                    0
    ## B50                                   0
    ## B51                                   0
    ## B52                                   0
    ## B53                                   0
    ## B54                                   1
    ## B55                                   0
    ## B56                                   0
    ## B57                                   0
    ## B58                                   0
    ## B59                                   1
    ## B6                                    0
    ## B60                                   0
    ## B61                                   1
    ## B62                                   0
    ## B63                                   1
    ## B64                                   0
    ## B65                                   0
    ## B66                                   1
    ## B67                                   0
    ## B68                                   1
    ## B69                                   1
    ## B7                                    0
    ## B70                                   1
    ## B71                                   0
    ## B72                                   1
    ## B73                                   1
    ## B74                                   0
    ## B75                                   0
    ## B76                                   0
    ## B77                                   1
    ## B78                                   1
    ## B79                                   0
    ## B8                                    0
    ## B9                                    1
    ## CONTROL_SAMPLE_AS.1                   1
    ## CONTROL_SAMPLE_AS.2                   1
    ## attr(,"assign")
    ## [1] 0 1 2 2
    ## attr(,"contrasts")
    ## attr(,"contrasts")$DemoBatch
    ## [1] "contr.treatment"
    ## 
    ## attr(,"contrasts")$Condition
    ## [1] "contr.treatment"
    ## 
    ## 
    ## $rank
    ## [1] 4
    ## 
    ## $full_rank
    ## [1] TRUE
    ## 
    ## $condition_number
    ## [1] 1.896032
    ## 
    ## $n_complete
    ## [1] 155
    ## 
    ## $n_excluded
    ## [1] 0
    ## 
    ## $residual_df
    ## [1] 151
    ## 
    ## $recommendation
    ## [1] "Design is full rank; assess imbalance and precision before correction"

![](olink_files/figure-html/unnamed-chunk-10-1.png)![](olink_files/figure-html/unnamed-chunk-10-2.png)

    ## Starting batch correction...

    ##   - Preserving biological variables: Condition

![](olink_files/figure-html/unnamed-chunk-10-3.png)![](olink_files/figure-html/unnamed-chunk-10-4.png)
A full-rank design is necessary but does not establish absence of
confounding. For inference, consider including real batch covariates in
the statistical model.

## Explore and compare samples

``` r

stopifnot(all(is.finite(assay(processed))))
ProtPipe2::plot_PCs(processed, condition = "Condition")
```

![](olink_files/figure-html/unnamed-chunk-11-1.png)

``` r

ProtPipe2::plot_umap(processed, condition = "Condition", seed = 666)
```

![](olink_files/figure-html/unnamed-chunk-11-2.png)

``` r

ProtPipe2::plot_hierarchical_cluster(processed)
```

![](olink_files/figure-html/unnamed-chunk-11-3.png)

``` r

table(colData(processed)[["Condition"]])
```

    ## 
    ##    Control TreatmentA TreatmentB 
    ##         43         60         52

``` r

de <- ProtPipe2::do_limma_binary(processed,
  condition = "Condition", control_group = "Control",
  treatment_group = "TreatmentA")
head(de[, c("Genes", "logFC", "P.Value", "adj.P.Val")])
```

    ##      Genes      logFC    P.Value adj.P.Val
    ## 83    TCN2 -2.6048682 0.01755246 0.7412691
    ## 155  SIRT2  1.6649025 0.03570899 0.7412691
    ## 65    CCL5 -1.5906766 0.03625773 0.7412691
    ## 5   TRANCE -1.0899623 0.01063323 0.7412691
    ## 61    CDH1 -0.8379449 0.03461862 0.7412691
    ## 144  LTBP2  0.7410346 0.01806596 0.7412691

``` r

sum(de$adj.P.Val <= 0.05, na.rm = TRUE)
```

    ## [1] 0

``` r

ProtPipe2::plot_volcano(de, label_col = "Genes")
```

![](olink_files/figure-html/unnamed-chunk-11-4.png)

Positive logFC indicates higher abundance in TreatmentA relative to
Control. Use BH-adjusted P-values for inference; these example
comparisons demonstrate the software, not validated biological
discoveries.

## Protein abundance visualization

Use unique feature labels to avoid selecting an ambiguous gene label.
The following plots use a small set of observed features, not a
validated biomarker panel.

``` r

labels <- as.character(rowData(processed)[["Genes"]])
valid <- !is.na(labels) & nzchar(labels) & !duplicated(tolower(labels)) & !duplicated(tolower(labels), fromLast = TRUE)
selected <- head(labels[valid], 10)
if (length(selected)) {
  print(ProtPipe2::compare_protein(processed, selected[1], prot_meta_col = "Genes", condition = "Condition", selected_groups = c("Control", "TreatmentA")))
  print(ProtPipe2::plot_proteomics_heatmap(processed, protmeta_col = "Genes", genes = selected, condition = "Condition"))
}
```

    ## Warning: Computation failed in `stat_summary()`.
    ## Caused by error in `fun.data()`:
    ## ! The package "Hmisc" is required.

![](olink_files/figure-html/unnamed-chunk-12-1.png)

    ## Condition provided. Summarizing replicates into means...

![](olink_files/figure-html/unnamed-chunk-12-2.png) The abundance plot
uses processed values; the heatmap displays relative standardized
patterns. Plot-level comparisons are not substitutes for the primary
moderated model.

## Pathway interpretation

``` r

pathways <- ProtPipe2::enrich_pathways(de,
  gene_col = "Genes", uniprot_col = "Protein_Group",
  lfc_threshold = 0.5, fdr_threshold = 0.05,
  source = "go", run_gsea = TRUE, run_kegg = FALSE)
```

    ## 

    ## 

    ## 'select()' returned 1:many mapping between keys and columns

    ## 'select()' returned 1:1 mapping between keys and columns

    ## Processing GSEA GO

``` r

head(pathways$results$ora_gene_input)
```

    ##   ENTREZID  direction
    ## 1     6948 background
    ## 2    22933 background
    ## 3     6352 background
    ## 4     8600 background
    ## 5      999 background
    ## 6     4053 background

``` r

pathways$results$mapping_summary
```

    ##            status Freq
    ## 1 symbol_fallback    1
    ## 2 symbol_resolved    1
    ## 3         uniprot  182

``` r

head(pathways$results$gsea_gene_input)
```

    ##   ENTREZID    score
    ## 1    22933 1.664903
    ## 2     6504 1.565365
    ## 3    80781 1.356329
    ## 4    55118 1.227534
    ## 5     4803 1.206045
    ## 6     5967 1.150788

``` r

if (!is.null(pathways$plots$gsea_dotplot)) print(pathways$plots$gsea_dotplot)
for (nm in c("ora_up", "ora_down")) {
  print(head(pathways$results[[nm]]))
  if (!is.null(pathways$plots[[paste0(nm, "_dotplot")]]))
    print(pathways$plots[[paste0(nm, "_dotplot")]])
}
```

    ## NULL
    ## NULL

The background consists of unique mapped genes with valid comparison
statistics. Empty enrichment results are valid and should not be
interpreted as evidence of no biological effect.

## Processing history and export

``` r

report <- tempfile(fileext = ".md")
ProtPipe2::generate_preprocessing_report(processed, output_file = report)
```

    ## Preprocessing report written to: /tmp/RtmpP7BLPk/file2a4b183c0df9.md

``` r

cat(readLines(report), sep = "\n")
```

    ## Warning in readLines(report): incomplete final line found on
    ## '/tmp/RtmpP7BLPk/file2a4b183c0df9.md'

    ## # Preprocessing Report
    ## 
    ## 
    ## _Generated on 2026-12-15_
    ## 
    ## 
    ## 
    ## ### Step 1: log2_transform
    ## 
    ## 
    ## 
    ## 
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - Olink intensities are already on the log2 scale; no transform applied.
    ## 
    ## ### Step 2: filter_by_detection_rate
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - feature_percent :  10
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
    ## - 0 features removed; 184 retained.
    ## 
    ## - 0 samples removed; 155 retained.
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
    ## - sample_percent :  10
    ## 
    ## - detection_assay :  detected
    ## 
    ## - order :  features_then_samples
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 0 features removed; 184 retained.
    ## 
    ## - 0 samples removed; 155 retained.
    ## 
    ## - Measured abundance values were preserved; no below-reference values were replaced or imputed.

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
    ##  [61] DBI_1.4.0               ggforce_0.6.0           duckdb_2.0.1           
    ##  [64] ggsignif_0.6.4          MASS_7.3-66             openssl_3.0.0          
    ##  [67] DelayedArray_0.38.2     tools_4.6.2             otel_0.3.0             
    ##  [70] scatterpie_0.2.6        ape_5.8-1               glue_1.8.1             
    ##  [73] callr_3.8.0             nlme_3.1-171            GOSemSim_2.38.3        
    ##  [76] grid_4.6.2              cluster_2.1.8.3         reshape2_1.4.5         
    ##  [79] gtable_0.3.6            tidyr_1.3.2             data.table_1.18.6.1    
    ##  [82] car_3.1-5               XVector_0.52.0          ggrepel_0.9.8          
    ##  [85] pillar_1.11.1           stringr_1.6.0           yulab.utils_0.2.7      
    ##  [88] limma_3.68.5            splines_4.6.2           tweenr_2.0.3           
    ##  [91] dplyr_1.2.1             treeio_1.36.1           lattice_0.23-1         
    ##  [94] bit_4.6.0               tidyselect_1.2.1        fontLiberation_0.1.0   
    ##  [97] GO.db_3.23.1            Biostrings_2.80.2       knitr_1.52             
    ## [100] fontBitstreamVera_0.1.1 xfun_0.63               OlinkAnalyze_5.1.0     
    ## [103] statmod_1.5.2           stringi_1.8.9           lazyeval_0.2.3         
    ## [106] ggfun_0.2.3             yaml_2.3.12             evaluate_1.0.5         
    ## [109] qvalue_2.44.0           gdtools_0.6.0           tibble_3.3.1           
    ## [112] ggplotify_0.1.4         cli_3.6.6               reticulate_1.48.0      
    ## [115] systemfonts_1.3.6       processx_3.10.0         jquerylib_0.1.4        
    ## [118] Rcpp_1.1.2              dbplyr_2.6.0            png_0.1-9              
    ## [121] parallel_4.6.2          pkgdown_2.2.1           ggplot2_4.0.5          
    ## [124] blob_1.3.0              clusterProfiler_4.20.3  DOSE_4.6.0             
    ## [127] tidytree_0.5.0          ggiraph_0.9.9           enrichit_0.2.8         
    ## [130] scales_1.4.0            purrr_1.2.2             crayon_1.5.3           
    ## [133] rlang_1.3.0             cowplot_1.2.0           KEGGREST_1.52.2
