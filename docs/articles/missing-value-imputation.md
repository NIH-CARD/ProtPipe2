# Missing value imputation and sensitivity analysis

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

## Choose a missingness assumption

| Method | Assumption and limitation |
|----|----|
| Mean / median | Protein-level central tendency; reduces variance. |
| Minimum | Protein-level low observed value; may exaggerate group differences. |
| Left shift (sample or protein) | Low-abundance missingness; stochastic and sensitive to shift and width. |
| KNN | Similar protein profiles predict missing values; depends on neighbors and coverage. |
| Random forest | Nonlinear prediction from observed data; computationally expensive. |
| Fixed value | Explicit constant on the current scale; can create artificial ties. |

Missingness mechanisms cannot be established from missingness rates
alone. Do not automatically treat below-LOD NPX or below-buffer RFU as
missing.

## Prepare a shared MS subset

Use a reproducible random subset of eligible proteins for computational
feasibility, not selection by differential significance. Require at
least 60% observed values and retain all samples. Compare day 28 versus
day 0 using the bundled SE labels.

``` r

se <- ProtPipe2::load_example_data("ms")
se <- ProtPipe2::filter_proteins_by_percent(se, 60)
```

    ## Filtering proteins: global mode, 60% threshold.

    ## 1352 out of 9119 proteins were removed.

``` r

se <- ProtPipe2::median_normalize(ProtPipe2::log2_transform(se))
set.seed(666)
se <- se[sort(sample.int(nrow(se), min(200L, nrow(se)))), ]
stopifnot(all(c("Day0", "Day28") %in% colData(se)$differentiation_day))
mask <- !is.finite(assay(se))
sum(mask)
```

    ## [1] 386

## Apply each method to the same input

``` r

filled <- list(
  mean = ProtPipe2::impute_mean(se),
  median = ProtPipe2::impute_median(se),
  minimum = ProtPipe2::impute_min(se, alpha = 1),
  left_sample = ProtPipe2::impute_left_dist(se, method = "sample", seed = 666),
  left_protein = ProtPipe2::impute_left_dist(se, method = "protein", seed = 666),
  fixed = ProtPipe2::impute(se, value = 0),
  knn = ProtPipe2::impute_knn(se, k = 10, seed = 666),
  random_forest = ProtPipe2::impute_random_forest(se,
    ntree = 50, maxiter = 3, seed = 666))
```

The reduced forest settings are for a quick demonstration, not optimized
settings. Fixed zero is on the log2 scale and is not a measured zero
intensity. Minimum uses alpha = 1 because multiplying negative log
values does not necessarily lower them.

## Compare distributions and PCA

``` r

for (nm in names(filled)) {
  x <- filled[[nm]]
  print(nm)
  print(ProtPipe2::plot_imputation_distribution(x, before = se)$plot)
  if (all(is.finite(assay(x)))) {
    print(ProtPipe2::plot_PCs(x, condition = "differentiation_day"))
  }
}
```

    ## [1] "mean"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-1.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-2.png)

    ## [1] "median"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-3.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-4.png)

    ## [1] "minimum"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-5.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-6.png)

    ## [1] "left_sample"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-7.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-8.png)

    ## [1] "left_protein"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-9.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-10.png)

    ## [1] "fixed"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-11.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-12.png)

    ## [1] "knn"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-13.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-14.png)

    ## [1] "random_forest"

![](missing-value-imputation_files/figure-html/unnamed-chunk-3-15.png)![](missing-value-imputation_files/figure-html/unnamed-chunk-3-16.png)

## Compare differential results

``` r

results <- lapply(filled, function(x) ProtPipe2::do_limma_binary(x,
  condition = "differentiation_day", control_group = "Day0",
  treatment_group = "Day28"))
summary_table <- data.frame(method = names(results),
  tested = vapply(results, function(x) sum(is.finite(x$P.Value)), integer(1)),
  BH_005 = vapply(results, function(x) sum(x$adj.P.Val <= 0.05,
    na.rm = TRUE), integer(1)))
summary_table
```

    ##                      method tested BH_005
    ## mean                   mean    200    146
    ## median               median    200    143
    ## minimum             minimum    200    160
    ## left_sample     left_sample    200    156
    ## left_protein   left_protein    200    160
    ## fixed                 fixed    200    159
    ## knn                     knn    200    155
    ## random_forest random_forest    200    157

``` r

barplot(setNames(summary_table$BH_005, summary_table$method),
  las = 2, cex.names = 0.7, ylab = "Features with BH FDR <= 0.05")
```

![](missing-value-imputation_files/figure-html/unnamed-chunk-4-1.png)

Differences in discoveries and PCA are sensitivity results, not evidence
that one method is more accurate. This subset has no known ground truth.
Imputation does not propagate uncertainty into ordinary limma inference.
Inspect proteins with entire groups missing before interpreting their
effects. No imputation is also a valid strategy when the statistical
method and coverage support it.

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
    ##  [1] gtable_0.3.6         impute_1.86.0        xfun_0.63           
    ##  [4] bslib_0.12.0         ggplot2_4.0.5        htmlwidgets_1.6.4   
    ##  [7] lattice_0.23-1       vctrs_0.7.4          tools_4.6.2         
    ## [10] Rdpack_2.6.6         parallel_4.6.2       missForest_1.6.1    
    ## [13] tibble_3.3.1         pkgconfig_2.0.3      Matrix_1.7-6        
    ## [16] data.table_1.18.6.1  RColorBrewer_1.1-3   S7_1.0.1            
    ## [19] desc_1.4.3           rngtools_1.5.2       lifecycle_1.0.5     
    ## [22] compiler_4.6.2       farver_2.1.2         textshaping_1.1.0   
    ## [25] statmod_1.5.2        codetools_0.2-20     htmltools_0.5.9     
    ## [28] sass_0.5.0           yaml_2.3.12          pillar_1.11.1       
    ## [31] pkgdown_2.2.1        jquerylib_0.1.4      limma_3.68.5        
    ## [34] DelayedArray_0.38.2  cachem_1.1.0         doRNG_1.8.6.3       
    ## [37] iterators_1.0.14     abind_1.4-8          foreach_1.5.2       
    ## [40] tidyselect_1.2.1     digest_0.6.39        dplyr_1.2.1         
    ## [43] splines_4.6.2        labeling_0.4.3       fastmap_1.2.0       
    ## [46] grid_4.6.2           cli_3.6.6            SparseArray_1.12.3  
    ## [49] magrittr_2.0.5       S4Arrays_1.12.1      randomForest_4.7-1.2
    ## [52] withr_3.0.3          scales_1.4.0         rmarkdown_2.32      
    ## [55] XVector_0.52.0       otel_0.3.0           ranger_0.18.0       
    ## [58] ragg_1.6.0           evaluate_1.0.5       knitr_1.52          
    ## [61] rbibutils_2.4.1      rlang_1.3.0          itertools_0.1-3     
    ## [64] Rcpp_1.1.2           glue_1.8.1           jsonlite_2.0.0      
    ## [67] R6_2.6.1             systemfonts_1.3.6    fs_2.1.0
