# Covariate-adjusted analysis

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

## Model specification

The bundled data do not establish a measured clinical covariate. To
illustrate the interface only, create a synthetic numeric covariate. Do
not interpret the adjusted results as biological evidence.

``` r

set.seed(666)
colData(se)$demo_covariate <- rnorm(ncol(se))
colData(se)$day_numeric <- as.numeric(sub("^Day", "", as.character(colData(se)$differentiation_day)))
a <- do_limma_binary(se, condition = "differentiation_day", control_group = "Day0", treatment_group = "Day28", covariates = "demo_covariate")
b <- do_linear_model(se, predictor = "day_numeric", covariates = "demo_covariate")
c <- do_anova(se, condition = "differentiation_day", covariates = "demo_covariate")
head(a)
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
    ## 4497 7.225621 15.83638 109.79897 2.838633e-18 2.286802e-14 28.09790
    ## 3728 4.711698 19.38579  89.94515 2.617389e-17 1.054284e-13 27.16999
    ## 601  8.078573 17.13311  84.76623 5.065636e-17 1.360292e-13 26.84939
    ## 3345 5.189825 19.24994  80.57421 8.909445e-17 1.770939e-13 26.55846
    ## 2876 3.907307 17.47376  79.06837 1.099143e-16 1.770939e-13 26.44630
    ## 2858 7.481478 16.89054  77.16927 1.440707e-16 1.934389e-13 26.29858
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

head(b)
```

    ##    PG.ProteinGroups PG.Genes       logFC  AveExpr         t      P.Value
    ## 1            G5E9E7     TJP1 -0.09623662 15.66309 -32.08399 5.686928e-31
    ## 2            O75369     FLNB -0.13886718 17.05230 -28.43303 6.987150e-29
    ## 3            P09960    LTA4H -0.06804383 17.31822 -27.16888 4.216475e-28
    ## 4 A0A087WVA8;Q8IWB9     TEX2  0.14099940 14.81042  25.53810 4.802615e-27
    ## 5            P11047    LAMC1 -0.14963972 16.12768 -25.04726 1.026094e-26
    ## 6        A0A087WVZ6   ZMYND8 -0.08617191 16.15513 -24.57351 2.161972e-26
    ##      adj.P.Val        B
    ## 1 4.581390e-27 60.33192
    ## 2 2.814424e-25 55.67417
    ## 3 1.132264e-24 53.92033
    ## 4 9.672466e-24 51.53646
    ## 5 1.653242e-23 50.79030
    ## 6 2.596577e-23 50.05685

``` r

head(c)
```

    ##      PG.ProteinGroups PG.Genes   Day0_1   Day0_2   Day0_3   Day0_4   Day0_5
    ## 3887           Q12860    CNTN1 12.00145 12.33329 12.29618 12.21027 12.22384
    ## 2608           P09104     ENO2 16.50855 16.73998 16.60898 16.65964 16.76049
    ## 1840           O14531   DPYSL4 12.77755 13.19421 12.75914 12.72627 13.05200
    ## 3033           P31150     GDI1 16.90760 17.00244 17.09396 17.08364 17.05338
    ## 2066           O43854    EDIL3 13.18701 13.01404 13.26410 13.49730 12.91604
    ## 3441           P54289 CACNA2D1 13.93914 14.01424 14.14753 14.04848 14.01329
    ##        Day0_6  Day28_1  Day28_2  Day28_3  Day28_4  Day28_5  Day28_6  Day03_1
    ## 3887 12.28062 19.46505 19.42297 19.39618 19.50514 19.42494 19.47661 13.14197
    ## 2608 16.66636 21.85418 21.91052 21.66379 21.88296 21.86863 21.87525 15.22351
    ## 1840 13.05065 19.06889 19.04135 19.04978 19.11240 19.01937 19.08837 16.16387
    ## 3033 17.03120 21.67376 21.68639 21.82988 21.76251 21.77060 21.73416 18.70687
    ## 2066 13.08259 20.61753 20.54028 20.74847 20.64962 20.52798 20.64155 14.95991
    ## 3441 14.08327 18.02079 18.03256 17.73754 18.07784 17.91977 18.09149 15.61959
    ##       Day03_2  Day03_3  Day03_4  Day03_5  Day03_6  Day07_1  Day07_2  Day07_3
    ## 3887 13.37480 13.22939 13.22331 13.20075 13.38294 16.47362 16.47885 16.20743
    ## 2608 15.29027 15.43754 15.22661 15.54628 15.41157 18.57266 18.71949 18.67275
    ## 1840 16.24791 16.30245 16.30448 16.23240 16.28329 17.93668 18.06551 18.05250
    ## 3033 18.77826 18.85083 19.06481 18.85738 18.97672 20.87776 21.04203 20.93414
    ## 2066 15.14743 15.20052 14.83182 14.55167 14.91324 19.63288 19.53123 19.47377
    ## 3441 15.68737 15.75330 15.71088 15.71275 15.87219 17.82992 17.95030 17.85158
    ##       Day07_4  Day07_5  Day07_6  Day10_1  Day10_2  Day10_3  Day10_4  Day10_5
    ## 3887 16.39251 16.35478 16.55345 17.36016 17.40685 17.47109 17.42339 17.38032
    ## 2608 18.58499 18.62063 18.76029 20.38750 20.47932 20.65441 20.60804 20.59155
    ## 1840 18.04501 18.11202 18.12849 18.65784 18.77396 18.80826 18.79668 18.68591
    ## 3033 20.81299 20.96292 21.00350 21.48862 21.57647 21.58082 21.58180 21.64701
    ## 2066 19.46656 19.40530 19.42542 20.01879 20.14927 20.09271 20.09499 19.93482
    ## 3441 17.78871 17.85063 17.88002 17.86262 17.86856 17.86622 17.93657 17.86006
    ##       Day10_6  Day14_1  Day14_2  Day14_3  Day14_4  Day14_5  Day14_6  Day21_1
    ## 3887 17.39813 18.27296 18.40961 18.28032 18.29509 18.32831 18.44003 19.08961
    ## 2608 20.61537 21.51206 21.52964 21.33118 21.40026 21.46123 21.43968 21.68065
    ## 1840 18.79664 19.00889 19.03309 18.96328 19.02796 19.10530 19.05700 19.02667
    ## 3033 21.57165 21.71031 21.75502 21.74287 21.68596 21.75095 21.77537 21.63736
    ## 2066 20.09828 20.53814 20.65140 20.65308 20.68884 20.69853 20.81415 20.76673
    ## 3441 17.94240 18.05230 18.10125 18.05374 18.03166 18.04958 18.02987 18.08472
    ##       Day21_2  Day21_3  Day21_4  Day21_5  Day21_6 Day03...Day0 Day07...Day0
    ## 3887 19.25299 19.06099 19.32329 19.24502 19.25021     1.031758     4.181771
    ## 2608 21.75801 21.80646 21.89397 21.78855 21.76838    -1.298668     2.001679
    ## 1840 19.08646 19.07821 19.10110 19.06236 19.06683     3.325546     5.124964
    ## 3033 21.73732 21.74662 21.76911 21.72667 21.63503     1.846419     3.913981
    ## 2066 20.85171 20.75987 20.77350 20.63810 20.65674     1.768254     6.320886
    ## 3441 18.09165 18.09838 18.10509 18.10045 18.06059     1.685824     3.818684
    ##      Day10...Day0 Day14...Day0 Day21...Day0 Day28...Day0  AveExpr        F
    ## 3887     5.171696     6.111721     6.977695     7.217016 16.61283 5318.190
    ## 2608     3.908903     4.789988     5.126971     5.192087 19.47077 4477.909
    ## 1840     5.813154     6.103786     6.141486     6.127694 17.59407 3607.025
    ## 3033     4.555671     4.709652     4.681582     4.720892 20.51468 3053.491
    ## 2066     6.883244     7.510394     7.577503     7.446340 18.52633 3015.970
    ## 3441     3.851445     4.012564     4.049640     3.941046 17.09116 2477.447
    ##           P.Value    adj.P.Val
    ## 3887 5.597985e-52 4.509736e-48
    ## 2608 1.272346e-50 5.125010e-47
    ## 1840 6.457825e-49 1.734141e-45
    ## 3033 1.328562e-47 2.675724e-44
    ## 2066 1.662758e-47 2.679035e-44
    ## 3441 5.897864e-46 7.918866e-43

``` r

plot_volcano(a, label_col = "PG.Genes", fdr_threshold = .05)
```

![](covariate-adjustment_files/figure-html/unnamed-chunk-1-1.png)

Replace the synthetic covariate with scientifically justified measured
metadata in real studies. Check missing metadata, design rank, residual
degrees of freedom and confounding. A full-rank design does not
establish absence of confounding. Avoid adjusting for mediators or
colliders without a causal rationale. The t-test and Spearman interfaces
do not provide covariate adjustment.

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
    ##  [9] MatrixGenerics_1.24.0       matrixStats_1.5.0          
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
