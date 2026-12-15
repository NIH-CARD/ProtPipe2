# Feature and sample filtering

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

## MS: global versus group-specific coverage

``` r

se <- ProtPipe2::load_example_data("ms")
filtered <- list(
  global = ProtPipe2::filter_proteins_by_percent(se, 50),
  any = ProtPipe2::filter_proteins_by_percent(se, 50,
    condition_name = "differentiation_day", mode = "any"),
  all = ProtPipe2::filter_proteins_by_percent(se, 50,
    condition_name = "differentiation_day", mode = "all"))
```

    ## Filtering proteins: global mode, 50% threshold.

    ## 1063 out of 9119 proteins were removed.

    ## Filtering proteins: any mode, 50% threshold.

    ## 59 out of 9119 proteins were removed.

    ## Filtering proteins: all mode, 50% threshold.

    ## 2185 out of 9119 proteins were removed.

``` r

counts <- vapply(filtered, nrow, integer(1))
counts
```

    ## global    any    all 
    ##   8056   9060   6934

``` r

barplot(counts, ylab = "Retained features")
```

![](data-filtering_files/figure-html/unnamed-chunk-1-1.png)

Global uses all samples, any requires coverage in at least one group,
and all requires coverage in every group. Any can retain
condition-specific missingness but may increase dependence on
imputation. All may exclude biologically relevant condition-specific
proteins. Thresholds are examples, not defaults for every study.

## Sample exclusion

``` r

review <- ProtPipe2::filter_outlier_samples(se, sds = 3)
```

    ## INFO: Tolerating protein group counts in the range [6859,8969]

``` r

setdiff(colnames(se), colnames(review))
```

    ## character(0)

Count-based outliers require review before exclusion. To remove a
confirmed failed sample, use `exclude_samples(se, samples = ...)` with
its actual identifier. Do not exclude samples solely to improve group
separation.

## Olink and SomaScan detection filtering

``` r

for (platform in c("olink", "somascan")) {
  x <- ProtPipe2::load_example_data(platform)
  y <- ProtPipe2::filter_by_detection_rate(x,
    feature_percent = 10, sample_percent = 10)
  print(data.frame(platform, before_features = nrow(x),
    after_features = nrow(y), before_samples = ncol(x),
    after_samples = ncol(y)))
  rates <- ProtPipe2::get_detection_rates(x, feature_percent = 10)
  keep_features <- rates$detection_rate[rates$level == "Feature"] >= 10
  keep_samples <- rates$detection_rate[rates$level == "Sample"] >= 10
  expected <- x[keep_features, keep_samples]
  stopifnot(identical(dim(y), dim(expected)),
            identical(dimnames(y), dimnames(expected)))
  for (nm in assayNames(x)) {
    stopifnot(identical(as.matrix(assay(y, nm)),
                        as.matrix(assay(expected, nm))))
  }
}
```

    ## Excluded 3 Olink sample(s) with QC warnings.

    ##   platform before_features after_features before_samples after_samples
    ## 1    olink             184            184            155           155
    ##   platform before_features after_features before_samples after_samples
    ## 1 somascan            5284           5284            170           170

Features are filtered first, then sample detection is recalculated among
retained features. The abundance values are not censored by this
operation. The permissive 10% thresholds demonstrate the API; choose
thresholds using study QC and sensitivity analysis.

[`apply_min_intensity()`](https://nih-card.github.io/ProtPipe2/docs/reference/apply_min_intensity.md)
instead converts values below a specified threshold to missing values
for single-assay objects.
[`lod_filter()`](https://nih-card.github.io/ProtPipe2/docs/reference/lod_filter.md)
is a separate censoring operation; do not confuse it with detection
filtering or use a buffer reference as a validated LOD.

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
    ##  [1] SomaDataIO_6.6.1    tidyr_1.3.2         sass_0.5.0         
    ##  [4] SparseArray_1.12.3  lattice_0.23-1      digest_0.6.39      
    ##  [7] magrittr_2.0.5      RColorBrewer_1.1-3  evaluate_1.0.5     
    ## [10] grid_4.6.2          fastmap_1.2.0       cellranger_1.1.0   
    ## [13] jsonlite_2.0.0      Matrix_1.7-6        DBI_1.4.0          
    ## [16] purrr_1.2.2         scales_1.4.0        textshaping_1.1.0  
    ## [19] jquerylib_0.1.4     duckdb_2.0.1        abind_1.4-8        
    ## [22] cli_3.6.6           rlang_1.3.0         dbplyr_2.6.0       
    ## [25] XVector_0.52.0      withr_3.0.3         cachem_1.1.0       
    ## [28] DelayedArray_0.38.2 yaml_2.3.12         otel_0.3.0         
    ## [31] S4Arrays_1.12.1     tools_4.6.2         dplyr_1.2.1        
    ## [34] ggplot2_4.0.5       vctrs_0.7.4         R6_2.6.1           
    ## [37] lifecycle_1.0.5     OlinkAnalyze_5.1.0  fs_2.1.0           
    ## [40] htmlwidgets_1.6.4   ragg_1.6.0          pkgconfig_2.0.3    
    ## [43] desc_1.4.3          gtable_0.3.6        pkgdown_2.2.1      
    ## [46] bslib_0.12.0        pillar_1.11.1       glue_1.8.1         
    ## [49] systemfonts_1.3.6   xfun_0.63           tibble_3.3.1       
    ## [52] tidyselect_1.2.1    knitr_1.52          farver_2.1.2       
    ## [55] htmltools_0.5.9     rmarkdown_2.32      compiler_4.6.2     
    ## [58] S7_1.0.1            readxl_1.6.0
