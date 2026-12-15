# Batch effects and correction

``` r

library(ProtPipe2)
```

    ## Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
    ## 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'

``` r

library(SummarizedExperiment)
```

``` r

se <- load_example_data("ms")
SummarizedExperiment::colData(se)$differentiation_day <- factor(SummarizedExperiment::colData(se)$differentiation_day,
  levels = c("Day0", "Day03", "Day07", "Day10", "Day14", "Day21", "Day28"))
se <- filter_proteins_by_percent(se, 50)
```

    ## Filtering proteins: global mode, 50% threshold.

    ## 1063 out of 9119 proteins were removed.

``` r

se <- log2_transform(se)
se <- median_normalize(se)
se <- impute_left_dist(se, method = "sample", seed = 666)
stopifnot(all(is.finite(assay(se))))
condition <- "differentiation_day"
```

The bundled neuronal differentiation example uses illustrative
preprocessing. Left-shift imputation assumes low-abundance missingness;
it does not establish that mechanism.

## Diagnose before correcting

Synthetic batch labels alternate within each differentiation group. They
are not real experimental batches. The example demonstrates diagnostics,
not evidence of a batch effect.

``` r

groups <- as.character(SummarizedExperiment::colData(se)[[condition]])
SummarizedExperiment::colData(se)$DemoBatch <- factor(ave(seq_along(groups), groups, FUN = function(i) rep(1:2, length.out = length(i))))
d <- diagnose_batch(se, "DemoBatch", condition)
d$association_table
```

    ##       batch           covariate     method association  n n_missing label
    ## 1 DemoBatch differentiation_day Cramer's V           0 42         0  0.00

``` r

d$design_diagnostics
```

    ## $design_matrix
    ##         (Intercept) DemoBatch2 differentiation_dayDay03
    ## Day0_1            1          0                        0
    ## Day0_2            1          1                        0
    ## Day0_3            1          0                        0
    ## Day0_4            1          1                        0
    ## Day0_5            1          0                        0
    ## Day0_6            1          1                        0
    ## Day28_1           1          0                        0
    ## Day28_2           1          1                        0
    ## Day28_3           1          0                        0
    ## Day28_4           1          1                        0
    ## Day28_5           1          0                        0
    ## Day28_6           1          1                        0
    ## Day03_1           1          0                        1
    ## Day03_2           1          1                        1
    ## Day03_3           1          0                        1
    ## Day03_4           1          1                        1
    ## Day03_5           1          0                        1
    ## Day03_6           1          1                        1
    ## Day07_1           1          0                        0
    ## Day07_2           1          1                        0
    ## Day07_3           1          0                        0
    ## Day07_4           1          1                        0
    ## Day07_5           1          0                        0
    ## Day07_6           1          1                        0
    ## Day10_1           1          0                        0
    ## Day10_2           1          1                        0
    ## Day10_3           1          0                        0
    ## Day10_4           1          1                        0
    ## Day10_5           1          0                        0
    ## Day10_6           1          1                        0
    ## Day14_1           1          0                        0
    ## Day14_2           1          1                        0
    ## Day14_3           1          0                        0
    ## Day14_4           1          1                        0
    ## Day14_5           1          0                        0
    ## Day14_6           1          1                        0
    ## Day21_1           1          0                        0
    ## Day21_2           1          1                        0
    ## Day21_3           1          0                        0
    ## Day21_4           1          1                        0
    ## Day21_5           1          0                        0
    ## Day21_6           1          1                        0
    ##         differentiation_dayDay07 differentiation_dayDay10
    ## Day0_1                         0                        0
    ## Day0_2                         0                        0
    ## Day0_3                         0                        0
    ## Day0_4                         0                        0
    ## Day0_5                         0                        0
    ## Day0_6                         0                        0
    ## Day28_1                        0                        0
    ## Day28_2                        0                        0
    ## Day28_3                        0                        0
    ## Day28_4                        0                        0
    ## Day28_5                        0                        0
    ## Day28_6                        0                        0
    ## Day03_1                        0                        0
    ## Day03_2                        0                        0
    ## Day03_3                        0                        0
    ## Day03_4                        0                        0
    ## Day03_5                        0                        0
    ## Day03_6                        0                        0
    ## Day07_1                        1                        0
    ## Day07_2                        1                        0
    ## Day07_3                        1                        0
    ## Day07_4                        1                        0
    ## Day07_5                        1                        0
    ## Day07_6                        1                        0
    ## Day10_1                        0                        1
    ## Day10_2                        0                        1
    ## Day10_3                        0                        1
    ## Day10_4                        0                        1
    ## Day10_5                        0                        1
    ## Day10_6                        0                        1
    ## Day14_1                        0                        0
    ## Day14_2                        0                        0
    ## Day14_3                        0                        0
    ## Day14_4                        0                        0
    ## Day14_5                        0                        0
    ## Day14_6                        0                        0
    ## Day21_1                        0                        0
    ## Day21_2                        0                        0
    ## Day21_3                        0                        0
    ## Day21_4                        0                        0
    ## Day21_5                        0                        0
    ## Day21_6                        0                        0
    ##         differentiation_dayDay14 differentiation_dayDay21
    ## Day0_1                         0                        0
    ## Day0_2                         0                        0
    ## Day0_3                         0                        0
    ## Day0_4                         0                        0
    ## Day0_5                         0                        0
    ## Day0_6                         0                        0
    ## Day28_1                        0                        0
    ## Day28_2                        0                        0
    ## Day28_3                        0                        0
    ## Day28_4                        0                        0
    ## Day28_5                        0                        0
    ## Day28_6                        0                        0
    ## Day03_1                        0                        0
    ## Day03_2                        0                        0
    ## Day03_3                        0                        0
    ## Day03_4                        0                        0
    ## Day03_5                        0                        0
    ## Day03_6                        0                        0
    ## Day07_1                        0                        0
    ## Day07_2                        0                        0
    ## Day07_3                        0                        0
    ## Day07_4                        0                        0
    ## Day07_5                        0                        0
    ## Day07_6                        0                        0
    ## Day10_1                        0                        0
    ## Day10_2                        0                        0
    ## Day10_3                        0                        0
    ## Day10_4                        0                        0
    ## Day10_5                        0                        0
    ## Day10_6                        0                        0
    ## Day14_1                        1                        0
    ## Day14_2                        1                        0
    ## Day14_3                        1                        0
    ## Day14_4                        1                        0
    ## Day14_5                        1                        0
    ## Day14_6                        1                        0
    ## Day21_1                        0                        1
    ## Day21_2                        0                        1
    ## Day21_3                        0                        1
    ## Day21_4                        0                        1
    ## Day21_5                        0                        1
    ## Day21_6                        0                        1
    ##         differentiation_dayDay28
    ## Day0_1                         0
    ## Day0_2                         0
    ## Day0_3                         0
    ## Day0_4                         0
    ## Day0_5                         0
    ## Day0_6                         0
    ## Day28_1                        1
    ## Day28_2                        1
    ## Day28_3                        1
    ## Day28_4                        1
    ## Day28_5                        1
    ## Day28_6                        1
    ## Day03_1                        0
    ## Day03_2                        0
    ## Day03_3                        0
    ## Day03_4                        0
    ## Day03_5                        0
    ## Day03_6                        0
    ## Day07_1                        0
    ## Day07_2                        0
    ## Day07_3                        0
    ## Day07_4                        0
    ## Day07_5                        0
    ## Day07_6                        0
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

``` r

print(d$heatmap)
```

![](batch-effects_files/figure-html/unnamed-chunk-2-1.png)

``` r

for (p in d$composition_plots) print(p)
```

![](batch-effects_files/figure-html/unnamed-chunk-2-2.png)

Inspect group composition, association strength and residual degrees of
freedom. A full-rank design is necessary but does not rule out
confounding.

## Correct and compare

``` r

stopifnot(isTRUE(d$design_diagnostics$full_rank), d$design_diagnostics$residual_df > 0)
corrected <- batch_correct(se, "DemoBatch", bio_variables = condition)
```

    ## Starting batch correction...

    ##   - Preserving biological variables: differentiation_day

``` r

p <- compare_batch_pca(se, corrected, "DemoBatch", condition)
print(p$before)
```

![](batch-effects_files/figure-html/unnamed-chunk-3-1.png)

``` r

print(p$after)
```

![](batch-effects_files/figure-html/unnamed-chunk-3-2.png)

PCA changes are descriptive, not proof of biological preservation. For
inference, prefer including real batch variables in the statistical
model when estimable. Do not correct the same batch twice. See
[covariate
adjustment](https://nih-card.github.io/ProtPipe2/docs/articles/covariate-adjustment.md).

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
    ##  [1] sass_0.5.0          SparseArray_1.12.3  lattice_0.23-1     
    ##  [4] digest_0.6.39       magrittr_2.0.5      RColorBrewer_1.1-3 
    ##  [7] evaluate_1.0.5      grid_4.6.2          fastmap_1.2.0      
    ## [10] jsonlite_2.0.0      Matrix_1.7-6        limma_3.68.5       
    ## [13] scales_1.4.0        textshaping_1.1.0   jquerylib_0.1.4    
    ## [16] abind_1.4-8         cli_3.6.6           rlang_1.3.0        
    ## [19] XVector_0.52.0      withr_3.0.3         cachem_1.1.0       
    ## [22] DelayedArray_0.38.2 yaml_2.3.12         otel_0.3.0         
    ## [25] S4Arrays_1.12.1     tools_4.6.2         dplyr_1.2.1        
    ## [28] ggplot2_4.0.5       vctrs_0.7.4         R6_2.6.1           
    ## [31] lifecycle_1.0.5     fs_2.1.0            htmlwidgets_1.6.4  
    ## [34] ragg_1.6.0          pkgconfig_2.0.3     desc_1.4.3         
    ## [37] gtable_0.3.6        pkgdown_2.2.1       bslib_0.12.0       
    ## [40] pillar_1.11.1       glue_1.8.1          statmod_1.5.2      
    ## [43] systemfonts_1.3.6   xfun_0.63           tibble_3.3.1       
    ## [46] tidyselect_1.2.1    knitr_1.52          farver_2.1.2       
    ## [49] htmltools_0.5.9     labeling_0.4.3      rmarkdown_2.32     
    ## [52] compiler_4.6.2      S7_1.0.1
