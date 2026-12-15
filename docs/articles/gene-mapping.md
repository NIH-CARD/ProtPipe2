# Gene mapping and feature identity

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

## Map feature annotations

``` r

mapped <- add_entrez(de, gene_col = "PG.Genes", uniprot_col = "PG.ProteinGroups")
```

    ## 

    ## 'select()' returned 1:many mapping between keys and columns
    ## 'select()' returned 1:many mapping between keys and columns

``` r

table(mapped$entrez_mapping_status, useNA = "always")
```

    ## 
    ## ambiguous_or_conflicting          symbol_fallback          symbol_resolved 
    ##                       96                      159                       19 
    ##                  uniprot                 unmapped                     <NA> 
    ##                     7764                       18                        0

``` r

head(mapped[, c("PG.Genes", "PG.ProteinGroups", "entrez_mapping_status", "uniprot_entrez_candidates", "symbol_entrez_candidates")])
```

    ##      PG.Genes         PG.ProteinGroups entrez_mapping_status
    ## 4497    CNTN1                   Q12860               uniprot
    ## 3728     GDI1                   P31150               uniprot
    ## 601       DCX A0A1B0GWD1;A8K340;O43602               uniprot
    ## 3345     ENO2                   P09104               uniprot
    ## 2876    KIF5C                   O60282               uniprot
    ## 2858    EDIL3                   O43854               uniprot
    ##      uniprot_entrez_candidates symbol_entrez_candidates
    ## 4497                      1272                     1272
    ## 3728                      2664                     2664
    ## 601                       1641                     1641
    ## 3345                      2026                     2026
    ## 2876                      3800                     3800
    ## 2858                     10085                    10085

UniProt is prioritized, with gene-symbol fallback where appropriate.
Ambiguous gene mappings are not resolved by arbitrarily selecting the
first symbol. Feature-level statistics remain separate from gene-level
interpretation.

## Inspect mapping conflicts

``` r

head(mapped[mapped$uniprot_entrez_candidates != mapped$symbol_entrez_candidates, c("PG.Genes", "uniprot_entrez_candidates", "symbol_entrez_candidates", "entrez_mapping_status")])
```

    ##      PG.Genes uniprot_entrez_candidates symbol_entrez_candidates
    ## 941      ANK2                                                287
    ## 7335  TMEM30A                     55754                         
    ## 761      CASK                                               8573
    ## 7483   H2AFY2                     55506                         
    ## 511     AP2A2                                                161
    ## 963   ALDH5A1                                               7915
    ##      entrez_mapping_status
    ## 941        symbol_fallback
    ## 7335               uniprot
    ## 761        symbol_fallback
    ## 7483               uniprot
    ## 511        symbol_fallback
    ## 963        symbol_fallback

Multiple protein groups or affinity reagents may represent one gene.
Mapping coverage is not mapping accuracy. Use the pathway diagnostics to
inspect duplicate features and the final gene universe. See [pathway
enrichment](https://nih-card.github.io/ProtPipe2/docs/articles/pathway-enrichment.md).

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
    ##  [1] sass_0.5.0           SparseArray_1.12.3   RSQLite_3.54.1      
    ##  [4] lattice_0.23-1       digest_0.6.39        magrittr_2.0.5      
    ##  [7] evaluate_1.0.5       grid_4.6.2           blob_1.3.0          
    ## [10] fastmap_1.2.0        jsonlite_2.0.0       Matrix_1.7-6        
    ## [13] AnnotationDbi_1.74.0 DBI_1.4.0            limma_3.68.5        
    ## [16] httr_1.4.9           Biostrings_2.80.2    textshaping_1.1.0   
    ## [19] jquerylib_0.1.4      abind_1.4-8          cli_3.6.6           
    ## [22] crayon_1.5.3         rlang_1.3.0          XVector_0.52.0      
    ## [25] bit64_4.8.6          splines_4.6.2        withr_3.0.3         
    ## [28] cachem_1.1.0         DelayedArray_0.38.2  yaml_2.3.12         
    ## [31] otel_0.3.0           S4Arrays_1.12.1      tools_4.6.2         
    ## [34] memoise_2.0.1        dplyr_1.2.1          org.Hs.eg.db_3.23.1 
    ## [37] png_0.1-9            vctrs_0.7.4          R6_2.6.1            
    ## [40] lifecycle_1.0.5      KEGGREST_1.52.2      bit_4.6.0           
    ## [43] fs_2.1.0             htmlwidgets_1.6.4    ragg_1.6.0          
    ## [46] pkgconfig_2.0.3      desc_1.4.3           pkgdown_2.2.1       
    ## [49] bslib_0.12.0         pillar_1.11.1        glue_1.8.1          
    ## [52] statmod_1.5.2        systemfonts_1.3.6    xfun_0.63           
    ## [55] tibble_3.3.1         tidyselect_1.2.1     knitr_1.52          
    ## [58] htmltools_0.5.9      rmarkdown_2.32       compiler_4.6.2
