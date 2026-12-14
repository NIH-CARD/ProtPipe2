# Continuous association: Spearman and linear regression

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

How does abundance relate to differentiation day treated as a numeric
predictor?

``` r

colData(se)$day_numeric <- as.numeric(sub("^Day", "", as.character(colData(se)$differentiation_day)))
stopifnot(all(is.finite(colData(se)$day_numeric)))
s <- do_comparison_continuous(se, condition = "day_numeric")
l <- do_linear_model(se, predictor = "day_numeric")
head(s)
```

    ##                         PG.ProteinGroups PG.Genes    Day0_1    Day0_2    Day0_3
    ## 705                        E9PD68;Q14194    CRMP1 17.633873 18.011236 17.791512
    ## 2201 A0A0A0MRS5;A0A0C4DG97;F8W946;Q9BXM9    FSD1L  9.170292  9.771016  8.623943
    ## 2547                              P05787     KRT8 18.571353 19.160128 19.031401
    ## 2806                              P17612   PRKACA 13.988837 14.082451 14.013236
    ## 3256                              P48454   PPP3CC 10.191061  9.764142 10.050596
    ## 3306                              P49792   RANBP2 16.319216 16.515036 16.484259
    ##        Day0_4    Day0_5    Day0_6  Day28_1  Day28_2  Day28_3  Day28_4  Day28_5
    ## 705  17.79715 17.839764 17.963365 22.46741 22.39559 22.50140 22.47008 22.50046
    ## 2201 10.86917  8.119749  9.790228 16.83329 16.75102 16.76881 16.77657 16.73706
    ## 2547 18.76414 19.051762 19.119722 14.02228 13.91247 13.65705 14.27514 13.83556
    ## 2806 13.70110 13.553080 14.017323 17.60173 17.55392 18.10364 17.48614 17.81199
    ## 3256 10.38258 10.028290  9.541617 15.71683 15.72600 15.82746 15.62783 15.67681
    ## 3306 16.61748 16.389089 16.446617 14.36708 14.19052 14.40060 14.23430 14.40388
    ##       Day28_6  Day03_1  Day03_2  Day03_3  Day03_4  Day03_5  Day03_6  Day07_1
    ## 705  22.53556 19.31372 19.43867 19.37143 19.44346 18.98419 19.37383 21.02360
    ## 2201 16.82197 11.73632 11.66404 11.58051 12.39112 11.97381 11.83311 15.26665
    ## 2547 14.19210 17.54411 17.31294 17.43813 17.40097 17.20213 17.35155 16.40537
    ## 2806 17.48612 14.68288 14.68774 14.21200 14.28588 14.10646 14.58504 15.27636
    ## 3256 15.83435 10.77551 10.54204 10.95388 11.25282 11.31805 11.45205 12.87691
    ## 3306 14.47773 16.23763 16.13161 16.23097 16.12270 16.21326 16.13439 15.74605
    ##       Day07_2  Day07_3  Day07_4  Day07_5  Day07_6  Day10_1  Day10_2  Day10_3
    ## 705  20.99676 20.86650 20.84091 20.88364 20.99511 21.60719 21.70927 21.78272
    ## 2201 15.22498 15.39661 15.50953 15.56090 15.46790 16.05060 16.17957 16.18130
    ## 2547 16.36410 16.14903 16.31894 16.31081 16.45495 15.48170 15.43342 15.33853
    ## 2806 15.50378 15.36467 15.54062 15.56532 15.58219 16.16038 16.18184 16.33515
    ## 3256 13.36920 13.21579 12.75776 13.21644 12.56196 14.07013 14.05150 13.49873
    ## 3306 15.98095 15.72104 15.81320 15.80080 15.78947 15.16534 15.17404 15.20472
    ##       Day10_4  Day10_5  Day10_6  Day14_1  Day14_2  Day14_3  Day14_4  Day14_5
    ## 705  21.75671 21.80170 21.73803 22.08254 22.09979 21.99570 22.01718 22.12697
    ## 2201 16.16690 16.26818 16.21013 16.36471 16.38101 16.31245 16.29853 16.40416
    ## 2547 15.53008 15.50862 15.51794 14.98774 15.05270 15.04697 15.05517 15.09907
    ## 2806 16.27145 16.22988 16.28843 16.80030 16.82016 16.70908 16.51807 16.76462
    ## 3256 13.74064 13.83501 13.97984 14.78160 15.02012 14.81552 14.50896 14.90789
    ## 3306 15.27537 15.34909 15.23916 15.07434 15.02454 14.99376 15.06197 15.02327
    ##       Day14_6  Day21_1  Day21_2  Day21_3  Day21_4  Day21_5  Day21_6       rho
    ## 705  22.10814 22.15298 22.35894 22.25546 22.33580 22.21580 22.26005  0.990024
    ## 2201 16.30234 16.45882 16.55350 16.46156 16.51200 16.49599 16.47764  0.990024
    ## 2547 15.10284 14.69141 14.67858 14.68143 14.61555 14.57691 14.54585 -0.990024
    ## 2806 16.45299 16.84707 17.12241 16.92081 16.99344 16.99562 17.00145  0.990024
    ## 3256 15.11727 15.29225 15.32822 15.41803 15.27037 15.24168 15.29561  0.990024
    ## 3306 15.02636 14.83527 14.65842 14.61962 14.84138 14.86891 14.81125 -0.990024
    ##           P.Value    adj.P.Val
    ## 705  1.144605e-35 8.382673e-33
    ## 2201 1.144605e-35 8.382673e-33
    ## 2547 1.144605e-35 8.382673e-33
    ## 2806 1.144605e-35 8.382673e-33
    ## 3256 1.144605e-35 8.382673e-33
    ## 3306 1.144605e-35 8.382673e-33

``` r

head(l)
```

    ##    PG.ProteinGroups PG.Genes       logFC  AveExpr         t      P.Value
    ## 1            G5E9E7     TJP1 -0.09590787 15.66309 -32.48333 1.092020e-31
    ## 2            O75369     FLNB -0.13917338 17.05230 -29.07233 1.008808e-29
    ## 3            P09960    LTA4H -0.06792411 17.31822 -27.70762 7.072285e-29
    ## 4            P11047    LAMC1 -0.15031948 16.12768 -25.53558 1.887295e-27
    ## 5 A0A087WVA8;Q8IWB9     TEX2  0.13969416 14.81042  25.06660 3.961232e-27
    ## 6        A0A087WVZ6   ZMYND8 -0.08641907 16.15513 -25.13328 3.562293e-27
    ##      adj.P.Val        B
    ## 1 8.797311e-28 61.96360
    ## 2 4.063479e-26 57.57907
    ## 3 1.899144e-25 55.67865
    ## 4 3.801013e-24 52.45749
    ## 5 4.558812e-24 51.72772
    ## 6 4.558812e-24 51.83225

``` r

plot_correlation_volcano(s, label_col = "PG.Genes", fdr_threshold = .05)
```

![](continuous-association_files/figure-html/unnamed-chunk-1-1.png)

``` r

plot_volcano(l, label_col = "PG.Genes", lfc_threshold = .02, fdr_threshold = .05)
```

![](continuous-association_files/figure-html/unnamed-chunk-1-2.png)

Spearman rho measures monotonic association, not a slope. The linear
model estimates the log2 abundance change per day, with limma variance
moderation. Its logFC column is a coefficient, not a two-group fold
change. The illustrative 0.02 effect threshold is per day. Nonlinear
trajectories may not be captured by either summary. Neither result
establishes causality.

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
