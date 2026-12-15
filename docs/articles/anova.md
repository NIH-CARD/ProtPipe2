# Multiple-group comparison: ANOVA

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

Which proteins vary across differentiation time points, without
selecting a single pairwise contrast?

``` r

table(colData(se)$differentiation_day)
```

    ## 
    ##  Day0 Day03 Day07 Day10 Day14 Day21 Day28 
    ##     6     6     6     6     6     6     6

``` r

a <- do_anova(se, condition = "differentiation_day")
head(a)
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
    ## 3887 19.25299 19.06099 19.32329 19.24502 19.25021     1.034587     4.185832
    ## 2608 21.75801 21.80646 21.89397 21.78855 21.76838    -1.301369     1.997802
    ## 1840 19.08646 19.07821 19.10110 19.06236 19.06683     3.329101     5.130066
    ## 3033 21.73732 21.74662 21.76911 21.72667 21.63503     1.843777     3.910189
    ## 2066 20.85171 20.75987 20.77350 20.63810 20.65674     1.773917     6.329014
    ## 3441 18.09165 18.09838 18.10509 18.10045 18.06059     1.685022     3.817533
    ##      Day10...Day0 Day14...Day0 Day21...Day0 Day28...Day0  AveExpr        F
    ## 3887     5.182381     6.113445     6.979408     7.224204 16.61283 5628.886
    ## 2608     3.898700     4.788342     5.125336     5.185223 19.47077 4695.674
    ## 1840     5.826580     6.105952     6.143637     6.136726 17.59407 3880.052
    ## 3033     4.545693     4.708042     4.679983     4.714180 20.51468 3288.055
    ## 2066     6.904632     7.513845     7.580931     7.460727 18.52633 3211.513
    ## 3441     3.848415     4.012075     4.049155     3.939008 17.09116 2677.684
    ##           P.Value    adj.P.Val
    ## 3887 1.165601e-53 9.390082e-50
    ## 2608 3.431676e-52 1.382279e-48
    ## 1840 1.205635e-50 3.237531e-47
    ## 3033 2.642506e-49 5.322008e-46
    ## 2066 4.099610e-49 6.605291e-46
    ## 3441 1.214602e-47 1.630806e-44

``` r

sum(a$adj.P.Val <= .05, na.rm = TRUE)
```

    ## [1] 7398

``` r

hist(a$P.Value, breaks = 30, main = "Omnibus P-values", xlab = "P-value")
```

![](anova_files/figure-html/unnamed-chunk-1-1.png)

The omnibus F-test asks whether at least one group differs. It does not
identify the differing pair or a direction. Use planned pairwise
contrasts for direction; account for multiplicity across contrasts as
appropriate.

## Overall pathway enrichment

``` r

p <- enrich_pathways(a, gene_col = "PG.Genes", uniprot_col = "PG.ProteinGroups", mode = "overall", fdr_threshold = .05, run_gsea = FALSE, run_kegg = FALSE)
```

    ## 

    ## 

    ## 'select()' returned 1:many mapping between keys and columns
    ## 'select()' returned 1:many mapping between keys and columns

    ## Processing GO

``` r

names(p$results)
```

    ## [1] "gene_mapping"            "mapping_summary"        
    ## [3] "ora_gene_input"          "duplicate_gene_features"
    ## [5] "ora"

``` r

for (g in p$plots) if (!is.null(g)) print(g)
```

![](anova_files/figure-html/unnamed-chunk-2-1.png)

Overall ORA uses significant mapped genes without splitting them into up
and down sets. No signed GSEA is performed. Empty enrichment results are
valid.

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
    ##   [1] DBI_1.4.0               gson_0.2.2              httr2_1.3.0            
    ##   [4] rlang_1.3.0             magrittr_2.0.5          DOSE_4.6.0             
    ##   [7] otel_0.3.0              compiler_4.6.2          RSQLite_3.54.1         
    ##  [10] png_0.1-9               systemfonts_1.3.6       callr_3.8.0            
    ##  [13] vctrs_0.7.4             reshape2_1.4.5          stringr_1.6.0          
    ##  [16] pkgconfig_2.0.3         crayon_1.5.3            fastmap_1.2.0          
    ##  [19] XVector_0.52.0          labeling_0.4.3          rmarkdown_2.32         
    ##  [22] enrichplot_1.32.1       ps_1.9.3                ragg_1.6.0             
    ##  [25] purrr_1.2.2             bit_4.6.0               xfun_0.63              
    ##  [28] cachem_1.1.0            aplot_0.3.2             jsonlite_2.0.0         
    ##  [31] blob_1.3.0              tidydr_0.0.7            DelayedArray_0.38.2    
    ##  [34] tweenr_2.0.3            cluster_2.1.8.3         parallel_4.6.2         
    ##  [37] R6_2.6.1                bslib_0.12.0            stringi_1.8.9          
    ##  [40] RColorBrewer_1.1-3      limma_3.68.5            enrichit_0.2.8         
    ##  [43] jquerylib_0.1.4         GOSemSim_2.38.3         Rcpp_1.1.2             
    ##  [46] knitr_1.52              ggtangle_0.1.6          Matrix_1.7-6           
    ##  [49] splines_4.6.2           igraph_2.3.4            aisdk_1.4.12           
    ##  [52] tidyselect_1.2.1        qvalue_2.44.0           abind_1.4-8            
    ##  [55] yaml_2.3.12             processx_3.10.0         lattice_0.23-1         
    ##  [58] tibble_3.3.1            plyr_1.8.9              treeio_1.36.1          
    ##  [61] withr_3.0.3             KEGGREST_1.52.2         S7_1.0.1               
    ##  [64] evaluate_1.0.5          gridGraphics_0.5-1      desc_1.4.3             
    ##  [67] polyclip_1.10-7         scatterpie_0.2.6        Biostrings_2.80.2      
    ##  [70] pillar_1.11.1           ggtree_4.2.1            clusterProfiler_4.20.3 
    ##  [73] ggfun_0.2.3             ggplot2_4.0.5           scales_1.4.0           
    ##  [76] tidytree_0.5.0          glue_1.8.1              gdtools_0.6.0          
    ##  [79] lazyeval_0.2.3          tools_4.6.2             ggnewscale_0.5.2       
    ##  [82] ggiraph_0.9.9           fs_2.1.0                grid_4.6.2             
    ##  [85] tidyr_1.3.2             ape_5.8-1               AnnotationDbi_1.74.0   
    ##  [88] nlme_3.1-171            patchwork_1.3.2         ggforce_0.6.0          
    ##  [91] cli_3.6.6               textshaping_1.1.0       fontBitstreamVera_0.1.1
    ##  [94] S4Arrays_1.12.1         dplyr_1.2.1             gtable_0.3.6           
    ##  [97] yulab.utils_0.2.7       fontquiver_0.2.1        sass_0.5.0             
    ## [100] digest_0.6.39           SparseArray_1.12.3      ggrepel_0.9.8          
    ## [103] ggplotify_0.1.4         org.Hs.eg.db_3.23.1     htmlwidgets_1.6.4      
    ## [106] farver_2.1.2            memoise_2.0.1           htmltools_0.5.9        
    ## [109] pkgdown_2.2.1           lifecycle_1.0.5         httr_1.4.9             
    ## [112] GO.db_3.23.1            statmod_1.5.2           fontLiberation_0.1.0   
    ## [115] MASS_7.3-66             bit64_4.8.6
