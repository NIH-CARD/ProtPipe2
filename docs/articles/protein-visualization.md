# Protein abundance visualization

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
se <- load_example_data("ms")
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

``` r

de <- do_limma_binary(se, condition = condition, control_group = "Day0", treatment_group = "Day28")
```

## Select features without ambiguous labels

``` r

labels <- as.character(rowData(se)[["PG.Genes"]])
valid <- !is.na(labels) & nzchar(labels) & !duplicated(tolower(labels)) & !duplicated(tolower(labels), fromLast = TRUE)
selected <- head(labels[valid], 10)
selected
```

    ##  [1] "NSRP1"                                                   
    ##  [2] "SERPINB6"                                                
    ##  [3] "TADA2A"                                                  
    ##  [4] "HDLBP"                                                   
    ##  [5] "TMEM120A"                                                
    ##  [6] "EHD1"                                                    
    ##  [7] "CLN5"                                                    
    ##  [8] "PSMA2"                                                   
    ##  [9] "ELOA"                                                    
    ## [10] "PPT2;PPT2;PPT2;PPT2;PPT2;PPT2;;PPT2;;PPT2;PPT2;PPT2;PPT2"

``` r

compare_protein(se, selected[1], prot_meta_col = "PG.Genes", condition = condition, selected_groups = c("Day0", "Day28"))
```

    ## Warning: Computation failed in `stat_summary()`.
    ## Caused by error in `fun.data()`:
    ## ! The package "Hmisc" is required.

![](protein-visualization_files/figure-html/unnamed-chunk-2-1.png)

These are illustrative features, not validated biomarkers. The abundance
axis uses processed values. Plot-level comparisons do not replace the
primary model.

## Heatmaps

``` r

plot_proteomics_heatmap(se, protmeta_col = "PG.Genes", genes = selected, condition = condition)
```

    ## Condition provided. Summarizing replicates into means...

![](protein-visualization_files/figure-html/unnamed-chunk-3-1.png)

``` r

plot_proteomics_heatmap(se, protmeta_col = "PG.Genes", genes = selected, condition = condition, cluster_rows = TRUE, cluster_cols = TRUE)
```

    ## Condition provided. Summarizing replicates into means...

![](protein-visualization_files/figure-html/unnamed-chunk-3-2.png)

``` r

plot_volcano(de, label_col = "PG.Genes")
```

![](protein-visualization_files/figure-html/unnamed-chunk-3-3.png)

Row standardization shows relative patterns, not absolute abundance
differences between proteins. Constant rows have undefined standardized
values. Inspect missingness and feature identity before interpreting
colors. Volcano thresholds combine effect size and adjusted
significance.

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
    ##  [1] gtable_0.3.6        xfun_0.63           bslib_0.12.0       
    ##  [4] ggplot2_4.0.5       htmlwidgets_1.6.4   ggrepel_0.9.8      
    ##  [7] rstatix_1.1.0       lattice_0.23-1      vctrs_0.7.4        
    ## [10] tools_4.6.2         tibble_3.3.1        pkgconfig_2.0.3    
    ## [13] Matrix_1.7-6        RColorBrewer_1.1-3  S7_1.0.1           
    ## [16] desc_1.4.3          lifecycle_1.0.5     compiler_4.6.2     
    ## [19] farver_2.1.2        textshaping_1.1.0   statmod_1.5.2      
    ## [22] carData_3.0-6       htmltools_0.5.9     sass_0.5.0         
    ## [25] yaml_2.3.12         Formula_1.2-6       pillar_1.11.1      
    ## [28] pkgdown_2.2.1       car_3.1-5           ggpubr_1.0.0       
    ## [31] jquerylib_0.1.4     tidyr_1.3.2         DelayedArray_0.38.2
    ## [34] cachem_1.1.0        limma_3.68.5        abind_1.4-8        
    ## [37] tidyselect_1.2.1    digest_0.6.39       dplyr_1.2.1        
    ## [40] purrr_1.2.2         labeling_0.4.3      splines_4.6.2      
    ## [43] fastmap_1.2.0       grid_4.6.2          cli_3.6.6          
    ## [46] SparseArray_1.12.3  magrittr_2.0.5      S4Arrays_1.12.1    
    ## [49] broom_1.0.13        withr_3.0.3         scales_1.4.0       
    ## [52] backports_1.5.1     rmarkdown_2.32      XVector_0.52.0     
    ## [55] otel_0.3.0          ggsignif_0.6.4      ragg_1.6.0         
    ## [58] evaluate_1.0.5      knitr_1.52          rlang_1.3.0        
    ## [61] Rcpp_1.1.2          glue_1.8.1          jsonlite_2.0.0     
    ## [64] R6_2.6.1            systemfonts_1.3.6   fs_2.1.0
