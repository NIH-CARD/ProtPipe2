# Results export and reproducibility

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

## Export the processed object and annotations

``` r

out <- tempfile("protpipe-export-")
dir.create(out)
paths <- export_protpipe_results(se, output_dir = out)
```

    ## Preprocessing report written to: /tmp/Rtmpq3cYSW/protpipe-export-2b484e8e1b28/protpipe_processing_report.md

``` r

data.frame(file = basename(paths), bytes = file.info(paths)$size)
```

    ##                            file   bytes
    ## 1        protpipe_abundance.tsv 5861450
    ## 2         protpipe_features.tsv  146747
    ## 3          protpipe_samples.tsv     605
    ## 4 protpipe_processing_report.md     545
    ## 5         protpipe_analysis.rds 2647474

``` r

restored <- readRDS(paths[["analysis"]])
stopifnot(identical(assay(se), assay(restored)), identical(colData(se), colData(restored)), identical(metadata(se), metadata(restored)))
```

The RDS preserves the complete object, including additional assays and
metadata. The abundance TSV is not a substitute for the full object.

## Processing report and statistical results

``` r

cat(readLines(paths[["report"]]), sep = "\n")
```

    ## Warning in readLines(paths[["report"]]): incomplete final line found on
    ## '/tmp/Rtmpq3cYSW/protpipe-export-2b484e8e1b28/protpipe_processing_report.md'

    ## # Preprocessing Report
    ## 
    ## 
    ## _Generated on 2026-12-15_
    ## 
    ## 
    ## 
    ## ### Step 1: filter_proteins_by_percent
    ## 
    ## 
    ## 
    ## **Parameters:
    ## 
    ## 
    ## 
    ## - percent_threshold :  50
    ## 
    ## - mode :  global
    ## 
    ## - condition_name :  50
    ## 
    ## **Details:
    ## 
    ## 
    ## 
    ## - 1063 proteins removed.
    ## 
    ## ### Step 2: log2_transform
    ## 
    ## 
    ## 
    ## 
    ## 
    ## 
    ## 
    ## ### Step 3: median_normalize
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
    ## ### Step 4: impute_left_dist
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

write.table(de, file.path(out, "differential-results.tsv"), sep = "\t", row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
list.files(out)
```

    ## [1] "differential-results.tsv"      "protpipe_abundance.tsv"       
    ## [3] "protpipe_analysis.rds"         "protpipe_features.tsv"        
    ## [5] "protpipe_processing_report.md" "protpipe_samples.tsv"         
    ## [7] "session-info.txt"

``` r

unlink(out, recursive = TRUE)
```

The package export records preprocessing, not every statistical choice.
Retain the analysis script, contrast, thresholds, input files,
annotation versions and session information. Replace the temporary
directory with an existing persistent directory for real analyses;
overwrite is disabled by default.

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
    ##  [4] digest_0.6.39       magrittr_2.0.5      evaluate_1.0.5     
    ##  [7] grid_4.6.2          fastmap_1.2.0       jsonlite_2.0.0     
    ## [10] Matrix_1.7-6        limma_3.68.5        textshaping_1.1.0  
    ## [13] jquerylib_0.1.4     abind_1.4-8         cli_3.6.6          
    ## [16] rlang_1.3.0         XVector_0.52.0      splines_4.6.2      
    ## [19] withr_3.0.3         cachem_1.1.0        DelayedArray_0.38.2
    ## [22] yaml_2.3.12         otel_0.3.0          S4Arrays_1.12.1    
    ## [25] tools_4.6.2         dplyr_1.2.1         vctrs_0.7.4        
    ## [28] R6_2.6.1            lifecycle_1.0.5     fs_2.1.0           
    ## [31] htmlwidgets_1.6.4   ragg_1.6.0          pkgconfig_2.0.3    
    ## [34] desc_1.4.3          pkgdown_2.2.1       bslib_0.12.0       
    ## [37] pillar_1.11.1       glue_1.8.1          statmod_1.5.2      
    ## [40] systemfonts_1.3.6   xfun_0.63           tibble_3.3.1       
    ## [43] tidyselect_1.2.1    knitr_1.52          htmltools_0.5.9    
    ## [46] rmarkdown_2.32      compiler_4.6.2
