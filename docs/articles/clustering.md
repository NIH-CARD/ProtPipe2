# Clustering and dimensionality reduction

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

## PCA

``` r

plot_PCs(se, condition = condition)
```

![](clustering_files/figure-html/unnamed-chunk-1-1.png)

``` r

plot_PCs(se, condition = condition, pc_x = "PC2", pc_y = "PC3")
```

![](clustering_files/figure-html/unnamed-chunk-1-2.png)

PCA summarizes linear variation in centered and scaled measurements.
Axis percentages describe explained variance, not classification
accuracy.

## UMAP

``` r

plot_umap(se, condition = condition, neighbors = 15, seed = 666)
```

![](clustering_files/figure-html/unnamed-chunk-2-1.png)

``` r

plot_umap(se, condition = condition, neighbors = 5, seed = 666)
```

![](clustering_files/figure-html/unnamed-chunk-2-2.png)

Neighbor count changes the local/global trade-off. Distances between
separated clusters are not quantitative effect estimates.

## Hierarchical clustering

``` r

plot_hierarchical_cluster(se)
```

![](clustering_files/figure-html/unnamed-chunk-3-1.png)

``` r

plot_hierarchical_cluster(se, hclust_method = "average")
```

![](clustering_files/figure-html/unnamed-chunk-3-2.png)

Linkage changes the dendrogram. Inspect preprocessing and sample
metadata before interpreting clusters. Complete measurements are
required; a complete-case preview and an imputed formal analysis may
differ.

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
    ## [10] jsonlite_2.0.0      Matrix_1.7-6        umap_0.2.10.0      
    ## [13] RSpectra_0.16-2     ggdendro_0.2.0      scales_1.4.0       
    ## [16] textshaping_1.1.0   jquerylib_0.1.4     abind_1.4-8        
    ## [19] cli_3.6.6           rlang_1.3.0         XVector_0.52.0     
    ## [22] withr_3.0.3         cachem_1.1.0        DelayedArray_0.38.2
    ## [25] yaml_2.3.12         otel_0.3.0          S4Arrays_1.12.1    
    ## [28] tools_4.6.2         dplyr_1.2.1         ggplot2_4.0.5      
    ## [31] reticulate_1.48.0   png_0.1-9           vctrs_0.7.4        
    ## [34] R6_2.6.1            lifecycle_1.0.5     fs_2.1.0           
    ## [37] htmlwidgets_1.6.4   MASS_7.3-66         ragg_1.6.0         
    ## [40] pkgconfig_2.0.3     desc_1.4.3          gtable_0.3.6       
    ## [43] pkgdown_2.2.1       bslib_0.12.0        pillar_1.11.1      
    ## [46] Rcpp_1.1.2          glue_1.8.1          data.table_1.18.6.1
    ## [49] systemfonts_1.3.6   xfun_0.63           tibble_3.3.1       
    ## [52] tidyselect_1.2.1    knitr_1.52          farver_2.1.2       
    ## [55] htmltools_0.5.9     labeling_0.4.3      rmarkdown_2.32     
    ## [58] compiler_4.6.2      S7_1.0.1            askpass_1.2.1      
    ## [61] openssl_3.0.0
