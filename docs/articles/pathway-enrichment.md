# Pathway enrichment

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

## Directional ORA and GSEA

``` r

p <- enrich_pathways(de, gene_col = "PG.Genes", uniprot_col = "PG.ProteinGroups", lfc_threshold = .5, fdr_threshold = .05, source = "go", run_gsea = TRUE, run_kegg = FALSE)
```

    ## 

    ## 

    ## 'select()' returned 1:many mapping between keys and columns
    ## 'select()' returned 1:many mapping between keys and columns

    ## Processing GO
    ## Processing GO
    ## Processing GSEA GO

    ## Warning in gsea(geneList = geneList, gene_sets = geneSets, weight = weight, :
    ## For some pathways, in reality P-values are less than 1e-10. You can set the eps
    ## argument to zero for better estimation.

``` r

names(p$results)
```

    ## [1] "gene_mapping"            "mapping_summary"        
    ## [3] "ora_direction_conflicts" "ora_gene_input"         
    ## [5] "duplicate_gene_features" "ora_up"                 
    ## [7] "ora_down"                "gsea_gene_input"        
    ## [9] "gsea"

``` r

p$results$mapping_summary
```

    ##                     status Freq
    ## 1 ambiguous_or_conflicting   96
    ## 2          symbol_fallback  159
    ## 3          symbol_resolved   19
    ## 4                  uniprot 7764
    ## 5                 unmapped   18

``` r

head(p$results$ora_gene_input)
```

    ##   ENTREZID direction
    ## 1     1272        up
    ## 2     2664        up
    ## 3     1641        up
    ## 4     2026        up
    ## 5     3800        up
    ## 6    10085        up

``` r

head(p$results$gsea_gene_input)
```

    ##   ENTREZID     score
    ## 1     2869 11.284195
    ## 2     4137 10.803122
    ## 3     6623  9.288632
    ## 4     1995  9.205165
    ## 5     9118  8.913098
    ## 6     4684  8.752578

``` r

for (g in p$plots) if (inherits(g, "ggplot")) print(g)
```

![](pathway-enrichment_files/figure-html/unnamed-chunk-2-1.png)![](pathway-enrichment_files/figure-html/unnamed-chunk-2-2.png)![](pathway-enrichment_files/figure-html/unnamed-chunk-2-3.png)

ORA uses unique mapped genes from valid tested features, restricted to
the annotation universe. Conflicting directional assignments are
excluded from directional foregrounds. GSEA summarizes duplicate gene
ranking statistics by their median. Tied ranks and imputation
sensitivity can affect results. Empty results are valid.

## Omnibus ORA

``` r

a <- do_anova(se, condition = condition)
q <- enrich_pathways(a, gene_col = "PG.Genes", uniprot_col = "PG.ProteinGroups", mode = "overall", fdr_threshold = .05, run_gsea = FALSE, run_kegg = FALSE)
```

    ## 'select()' returned 1:many mapping between keys and columns
    ## 'select()' returned 1:many mapping between keys and columns

    ## Processing GO

``` r

head(q$results$ora_gene_input)
```

    ##   ENTREZID significant
    ## 1     1272        TRUE
    ## 2     2026        TRUE
    ## 3    10570        TRUE
    ## 4     2664        TRUE
    ## 5    10085        TRUE
    ## 6      781        TRUE

``` r

for (g in q$plots) if (inherits(g, "ggplot")) print(g)
```

![](pathway-enrichment_files/figure-html/unnamed-chunk-3-1.png)

An omnibus F test has no single direction; use non-directional ORA, not
signed GSEA. KEGG requires network access and is not run during this
website build. Custom gene sets require consistent identifiers and a
documented annotation version.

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
