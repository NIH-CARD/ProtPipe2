# Quality control across platforms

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

## Inspect before preprocessing

MS counts represent observed abundances; Olink detection uses LOD and QC
information; SomaScan detection is buffer-referenced, not a validated
LOD. Detection and missingness are not interchangeable. Inspect sample
distributions, detection and correlation together; none alone proves
sample failure.

``` r

ms <- ProtPipe2::load_example_data("ms")
dim(ms)
```

    ## [1] 9119   42

``` r

ProtPipe2::plot_pg_counts(ms)
```

![](quality-control_files/figure-html/unnamed-chunk-1-1.png)

``` r

ProtPipe2::plot_pg_intensities(ms)
```

![](quality-control_files/figure-html/unnamed-chunk-1-2.png)

``` r

ProtPipe2::plot_CVs(ms, condition = "differentiation_day")
```

    ## Insufficient observations in group Day0: 279 protein(s); CV set to NA.

    ## Insufficient observations in group Day28: 1143 protein(s); CV set to NA.

    ## Insufficient observations in group Day03: 597 protein(s); CV set to NA.

    ## Insufficient observations in group Day07: 876 protein(s); CV set to NA.

    ## Insufficient observations in group Day10: 982 protein(s); CV set to NA.

    ## Insufficient observations in group Day14: 1013 protein(s); CV set to NA.

    ## Insufficient observations in group Day21: 1022 protein(s); CV set to NA.

![](quality-control_files/figure-html/unnamed-chunk-1-3.png)

``` r

ProtPipe2::plot_correlation_heatmap(ms)
```

![](quality-control_files/figure-html/unnamed-chunk-1-4.png)

CV is calculated on observed linear intensities within groups; it is not
appropriate for NPX or log2-transformed values. Biological replicate CV
includes biological variability. Correlations use available paired
observations; different pairs may have different coverage.

## Affinity platforms

``` r

for (platform in c("olink", "somascan")) {
  se <- ProtPipe2::load_example_data(platform)
  print(platform)
  print(dim(se))
  print(head(ProtPipe2::get_detection_rates(se)))
  print(ProtPipe2::plot_pg_counts(se))
  print(ProtPipe2::plot_pg_intensities(se))
}
```

    ## Excluded 3 Olink sample(s) with QC warnings.

    ## [1] "olink"
    ## [1] 184 155
    ##     level id detection_rate
    ## 1 Feature  1       99.35484
    ## 2 Feature  2       98.06452
    ## 3 Feature  3       94.19355
    ## 4 Feature  4       98.06452
    ## 5 Feature  5       94.83871
    ## 6 Feature  6       98.06452

![](quality-control_files/figure-html/unnamed-chunk-2-1.png)![](quality-control_files/figure-html/unnamed-chunk-2-2.png)

    ## [1] "somascan"
    ## [1] 5284  170
    ##     level id detection_rate
    ## 1 Feature  1            100
    ## 2 Feature  2            100
    ## 3 Feature  3            100
    ## 4 Feature  4            100
    ## 5 Feature  5            100
    ## 6 Feature  6            100

![](quality-control_files/figure-html/unnamed-chunk-2-3.png)![](quality-control_files/figure-html/unnamed-chunk-2-4.png)

Olink NPX is already log2-scaled; SomaScan RFU is linear. Retain
reported below-reference values unless a separate, justified analysis
policy specifies otherwise. Review plate, sample QC flags and metadata
before excluding samples. See the platform workflows for complete
analyses.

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
    ##  [4] ggplot2_4.0.5       htmlwidgets_1.6.4   lattice_0.23-1     
    ##  [7] SomaDataIO_6.6.1    vctrs_0.7.4         tools_4.6.2        
    ## [10] tibble_3.3.1        pkgconfig_2.0.3     Matrix_1.7-6       
    ## [13] data.table_1.18.6.1 dbplyr_2.6.0        RColorBrewer_1.1-3 
    ## [16] S7_1.0.1            desc_1.4.3          readxl_1.6.0       
    ## [19] lifecycle_1.0.5     compiler_4.6.2      farver_2.1.2       
    ## [22] stringr_1.6.0       textshaping_1.1.0   htmltools_0.5.9    
    ## [25] sass_0.5.0          yaml_2.3.12         pillar_1.11.1      
    ## [28] pkgdown_2.2.1       jquerylib_0.1.4     tidyr_1.3.2        
    ## [31] DelayedArray_0.38.2 cachem_1.1.0        abind_1.4-8        
    ## [34] tidyselect_1.2.1    digest_0.6.39       stringi_1.8.9      
    ## [37] purrr_1.2.2         dplyr_1.2.1         reshape2_1.4.5     
    ## [40] duckdb_2.0.1        labeling_0.4.3      fastmap_1.2.0      
    ## [43] grid_4.6.2          cli_3.6.6           SparseArray_1.12.3 
    ## [46] magrittr_2.0.5      S4Arrays_1.12.1     withr_3.0.3        
    ## [49] scales_1.4.0        rmarkdown_2.32      XVector_0.52.0     
    ## [52] otel_0.3.0          cellranger_1.1.0    ragg_1.6.0         
    ## [55] evaluate_1.0.5      knitr_1.52          OlinkAnalyze_5.1.0 
    ## [58] rlang_1.3.0         Rcpp_1.1.2          glue_1.8.1         
    ## [61] DBI_1.4.0           jsonlite_2.0.0      R6_2.6.1           
    ## [64] plyr_1.8.9          systemfonts_1.3.6   fs_2.1.0
