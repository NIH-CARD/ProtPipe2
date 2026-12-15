# Two-group comparison: t-test and limma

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
```

The same bundled neuronal differentiation data and illustrative
preprocessing are used throughout these tutorials. Left-shift imputation
assumes low-abundance missingness; compare alternative preprocessing
choices before drawing biological conclusions.

## Question

Which protein groups differ between Day28 and Day0? Compare the two
methods on identical inputs and contrasts.

``` r

tt <- do_t_test_binary(se, condition = "differentiation_day", control_group = "Day0", treatment_group = "Day28")
lm <- do_limma_binary(se, condition = "differentiation_day", control_group = "Day0", treatment_group = "Day28")
head(tt)
```

    ##      PG.ProteinGroups PG.Genes  Day28_1  Day28_2  Day28_3  Day28_4  Day28_5
    ## 3728           P31150     GDI1 21.67376 21.68639 21.82988 21.76251 21.77060
    ## 4017           P51513    NOVA1 16.89885 16.96899 17.04438 16.95165 17.08100
    ## 4576           Q13423      NNT 17.75361 17.69721 17.82428 17.64298 17.75331
    ## 3345           P09104     ENO2 21.85418 21.91052 21.66379 21.88296 21.86863
    ## 4044           P52292    KPNA2 16.34606 16.41501 16.36348 16.36406 16.35887
    ## 3758           P33992     MCM5 13.69113 13.84384 13.86187 13.92364 13.74538
    ##       Day28_6   Day0_1   Day0_2   Day0_3   Day0_4   Day0_5   Day0_6     logFC
    ## 3728 21.73416 16.90760 17.00244 17.09396 17.08364 17.05338 17.03120  4.714180
    ## 4017 17.03472 12.70220 12.57643 12.70277 12.71259 12.62839 12.70430  4.325487
    ## 4576 17.72801 14.05741 14.04916 14.00505 14.06670 13.97581 13.91258  3.722113
    ## 3345 21.87525 16.50855 16.73998 16.60898 16.65964 16.76049 16.66636  5.185223
    ## 4044 16.50373 19.95596 20.16824 20.00041 20.03905 20.05867 20.02617 -3.649548
    ## 3758 13.72240 18.11837 18.37113 18.28201 18.32067 18.22071 18.33327 -4.476321
    ##       AveExpr         t      P.Value  B    adj.P.Val n_observed_control
    ## 3728 19.38579 129.08205 4.399920e-17 NA 3.401473e-13                  6
    ## 4017 14.83386 120.30911 1.266686e-16 NA 3.401473e-13                  6
    ## 4576 15.87218 107.07561 1.261248e-16 NA 3.401473e-13                  6
    ## 3345 19.24994  99.10378 2.725309e-16 NA 5.488772e-13                  6
    ## 4044 18.21664 -95.92994 9.367841e-16 NA 1.509347e-12                  6
    ## 3758 16.03620 -84.53257 1.313186e-15 NA 1.763171e-12                  6
    ##      n_observed_treatment detection_rate_control detection_rate_treatment
    ## 3728                    6                      1                        1
    ## 4017                    6                      1                        1
    ## 4576                    6                      1                        1
    ## 3345                    6                      1                        1
    ## 4044                    6                      1                        1
    ## 3758                    6                      1                        1
    ##      n_imputed_control n_imputed_treatment missingness_pattern
    ## 3728                 0                   0       both_detected
    ## 4017                 0                   0       both_detected
    ## 4576                 0                   0       both_detected
    ## 3345                 0                   0       both_detected
    ## 4044                 0                   0       both_detected
    ## 3758                 0                   0       both_detected
    ##      imputation_dependent
    ## 3728                FALSE
    ## 4017                FALSE
    ## 4576                FALSE
    ## 3345                FALSE
    ## 4044                FALSE
    ## 3758                FALSE

``` r

head(lm)
```

    ##              PG.ProteinGroups PG.Genes  Day28_1  Day28_2  Day28_3  Day28_4
    ## 4497                   Q12860    CNTN1 19.46505 19.42297 19.39618 19.50514
    ## 3728                   P31150     GDI1 21.67376 21.68639 21.82988 21.76251
    ## 601  A0A1B0GWD1;A8K340;O43602      DCX 21.13127 21.06273 21.40225 21.09620
    ## 3345                   P09104     ENO2 21.85418 21.91052 21.66379 21.88296
    ## 2876                   O60282    KIF5C 19.41026 19.46095 19.46331 19.35852
    ## 2858                   O43854    EDIL3 20.61753 20.54028 20.74847 20.64962
    ##       Day28_5  Day28_6   Day0_1   Day0_2   Day0_3   Day0_4   Day0_5   Day0_6
    ## 4497 19.42494 19.47661 12.00145 12.33329 12.29618 12.21027 12.22384 12.28062
    ## 3728 21.77060 21.73416 16.90760 17.00244 17.09396 17.08364 17.05338 17.03120
    ## 601  21.22400 21.19224 12.87129 13.31983 13.19206 12.92554 13.20885 12.97101
    ## 3345 21.86863 21.87525 16.50855 16.73998 16.60898 16.65964 16.76049 16.66636
    ## 2876 19.43308 19.40007 15.45156 15.65315 15.52505 15.57921 15.49910 15.45080
    ## 2858 20.52798 20.64155 13.18701 13.01404 13.26410 13.49730 12.91604 13.08259
    ##         logFC  AveExpr         t      P.Value    adj.P.Val        B
    ## 4497 7.224204 15.83638 123.68113 3.476017e-20 2.800279e-16 31.98509
    ## 3728 4.714180 19.38579 101.66353 3.741154e-19 1.506937e-15 30.99182
    ## 601  8.103349 17.13311  93.15327 1.079082e-18 2.897695e-15 30.47041
    ## 3345 5.185223 19.24994  90.48357 1.534798e-18 3.091084e-15 30.28598
    ## 2876 3.894557 17.47376  87.03946 2.455937e-18 3.957006e-15 30.03125
    ## 2858 7.460727 16.89054  84.92779 3.306886e-18 4.440045e-15 29.86496
    ##      n_observed_control n_observed_treatment detection_rate_control
    ## 4497                  6                    6                      1
    ## 3728                  6                    6                      1
    ## 601                   6                    6                      1
    ## 3345                  6                    6                      1
    ## 2876                  6                    6                      1
    ## 2858                  6                    6                      1
    ##      detection_rate_treatment n_imputed_control n_imputed_treatment
    ## 4497                        1                 0                   0
    ## 3728                        1                 0                   0
    ## 601                         1                 0                   0
    ## 3345                        1                 0                   0
    ## 2876                        1                 0                   0
    ## 2858                        1                 0                   0
    ##      missingness_pattern imputation_dependent
    ## 4497       both_detected                FALSE
    ## 3728       both_detected                FALSE
    ## 601        both_detected                FALSE
    ## 3345       both_detected                FALSE
    ## 2876       both_detected                FALSE
    ## 2858       both_detected                FALSE

``` r

data.frame(method = c("t-test", "limma"), tested = c(sum(is.finite(tt$P.Value)), sum(is.finite(lm$P.Value))), BH_significant = c(sum(tt$adj.P.Val <= .05, na.rm = TRUE), sum(lm$adj.P.Val <= .05, na.rm = TRUE)))
```

    ##   method tested BH_significant
    ## 1 t-test   8056           6120
    ## 2  limma   8056           6360

``` r

plot_volcano(tt, label_col = "PG.Genes", fdr_threshold = .05)
```

![](two-group_files/figure-html/unnamed-chunk-1-1.png)

``` r

plot_volcano(lm, label_col = "PG.Genes", fdr_threshold = .05)
```

![](two-group_files/figure-html/unnamed-chunk-1-2.png)

Both methods estimate a group difference on the log2 scale. Limma
moderates variance estimates across features; the t-test does not.
Neither method here accounts for paired or repeated observations.
Positive logFC indicates higher abundance at Day28. Counts use BH alone;
volcano highlights additionally apply an effect threshold. The number of
discoveries is not a measure of accuracy.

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
    ## [10] jsonlite_2.0.0      Matrix_1.7-6        ggrepel_0.9.8      
    ## [13] limma_3.68.5        scales_1.4.0        textshaping_1.1.0  
    ## [16] jquerylib_0.1.4     abind_1.4-8         cli_3.6.6          
    ## [19] rlang_1.3.0         XVector_0.52.0      splines_4.6.2      
    ## [22] withr_3.0.3         cachem_1.1.0        DelayedArray_0.38.2
    ## [25] yaml_2.3.12         otel_0.3.0          S4Arrays_1.12.1    
    ## [28] tools_4.6.2         dplyr_1.2.1         ggplot2_4.0.5      
    ## [31] vctrs_0.7.4         R6_2.6.1            lifecycle_1.0.5    
    ## [34] fs_2.1.0            htmlwidgets_1.6.4   ragg_1.6.0         
    ## [37] pkgconfig_2.0.3     desc_1.4.3          gtable_0.3.6       
    ## [40] pkgdown_2.2.1       bslib_0.12.0        pillar_1.11.1      
    ## [43] Rcpp_1.1.2          glue_1.8.1          statmod_1.5.2      
    ## [46] systemfonts_1.3.6   xfun_0.63           tibble_3.3.1       
    ## [49] tidyselect_1.2.1    knitr_1.52          farver_2.1.2       
    ## [52] htmltools_0.5.9     labeling_0.4.3      rmarkdown_2.32     
    ## [55] compiler_4.6.2      S7_1.0.1
