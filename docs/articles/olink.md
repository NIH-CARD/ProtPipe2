# Olink: NPX group comparison

## Scientific question and data

Demonstrate a two-group comparison using the example distributed with
OlinkAnalyze. This is not the publication cohort. Install the optional
dependency before rendering this article.

``` r

install.packages("OlinkAnalyze")
```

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

## Import

``` r

se <- ProtPipe2::load_example_data("olink")
```

    ## Excluded 3 Olink sample(s) with QC warnings.

## Inspect the imported data

``` r

dim(se)
```

    ## [1] 184 155

``` r

head(as.data.frame(colData(se)))
```

    ##      Batch Age  Condition base_condition
    ## A1  Batch1  55 TreatmentA             A1
    ## A10 Batch1  38 TreatmentA            A10
    ## A11 Batch1  52 TreatmentA            A11
    ## A12 Batch2  57 TreatmentB            A12
    ## A13 Batch2  61 TreatmentB            A13
    ## A14 Batch2  59 TreatmentA            A14

``` r

head(as.data.frame(rowData(se)))
```

    ##   Protein_Group  Genes  OlinkID       LOD
    ## 1        O00300    OPG OID00479 0.0000000
    ## 2        O00533   CHL1 OID01216 2.3684666
    ## 3        O14625 CXCL11 OID00486 0.0000000
    ## 4        O14786   NRP1 OID01217 0.1563203
    ## 5        O14788 TRANCE OID00521 0.0000000
    ## 6        O15031 PLXNB2 OID01218 0.2607810

``` r

assayNames(se)
```

    ## [1] "intensities" "detected"

``` r

ProtPipe2::plot_pg_counts(se)
```

![](olink_files/figure-html/unnamed-chunk-3-1.png)

``` r

ProtPipe2::plot_pg_intensities(se)
```

![](olink_files/figure-html/unnamed-chunk-3-2.png)

``` r

ProtPipe2::plot_correlation_heatmap(se)
```

![](olink_files/figure-html/unnamed-chunk-3-3.png)

Inspect sample counts and distributions before selecting exclusions.
Correlation alone does not establish sample quality. \## Detection and
preprocessing

NPX is already on the log2 scale. Do not transform again. Detection is
stored separately from abundance. Olink uses LOD and assay QC
information. The 10% minimum detection thresholds below are deliberately
permissive and illustrative, not universal recommendations.

``` r

summary(rowMeans(assay(se, "detected"), na.rm = TRUE))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.8968  0.9226  0.9419  0.9464  0.9742  1.0000

``` r

processed <- ProtPipe2::filter_by_detection_rate(se, 10, 10)
# For this complete-case demonstration, retain finite rows only.
processed <- processed[rowSums(!is.finite(assay(processed))) == 0, ]
dim(processed)
```

    ## [1] 184 155

Complete-case filtering can favor high-detection features. No imputation
or additional normalization is assumed here. Detection filtering does
not replace below-threshold reported abundances with missing values. \##
Explore and compare samples

``` r

stopifnot(all(is.finite(assay(processed))))
ProtPipe2::plot_PCs(processed, condition = "Condition")
```

![](olink_files/figure-html/unnamed-chunk-5-1.png)

``` r

table(colData(processed)[["Condition"]])
```

    ## 
    ##    Control TreatmentA TreatmentB 
    ##         43         60         52

``` r

de <- ProtPipe2::do_limma_binary(processed,
  condition = "Condition", control_group = "Control",
  treatment_group = "TreatmentA")
head(de[, c("Genes", "logFC", "P.Value", "adj.P.Val")])
```

    ##      Genes      logFC    P.Value adj.P.Val
    ## 83    TCN2 -2.6048682 0.01755246 0.7412691
    ## 155  SIRT2  1.6649025 0.03570899 0.7412691
    ## 65    CCL5 -1.5906766 0.03625773 0.7412691
    ## 5   TRANCE -1.0899623 0.01063323 0.7412691
    ## 61    CDH1 -0.8379449 0.03461862 0.7412691
    ## 144  LTBP2  0.7410346 0.01806596 0.7412691

``` r

sum(de$adj.P.Val <= 0.05, na.rm = TRUE)
```

    ## [1] 0

``` r

ProtPipe2::plot_volcano(de, label_col = "Genes")
```

![](olink_files/figure-html/unnamed-chunk-5-2.png)

Positive logFC indicates higher abundance in TreatmentA relative to
Control. Use BH-adjusted P-values for inference; these example
comparisons demonstrate the software, not validated biological
discoveries.

## Pathway interpretation

``` r

pathways <- ProtPipe2::enrich_pathways(de,
  gene_col = "Genes", uniprot_col = "Protein_Group",
  lfc_threshold = 0.5, fdr_threshold = 0.05,
  source = "go", run_gsea = FALSE, run_kegg = FALSE)
```

    ## 

    ## 

    ## 'select()' returned 1:many mapping between keys and columns

    ## 'select()' returned 1:1 mapping between keys and columns

``` r

head(pathways$results$ora_gene_input)
```

    ##   ENTREZID  direction
    ## 1     6948 background
    ## 2    22933 background
    ## 3     6352 background
    ## 4     8600 background
    ## 5      999 background
    ## 6     4053 background

``` r

for (nm in c("ora_up", "ora_down")) {
  print(head(pathways$results[[nm]]))
  if (!is.null(pathways$plots[[paste0(nm, "_dotplot")]]))
    print(pathways$plots[[paste0(nm, "_dotplot")]])
}
```

    ## NULL
    ## NULL

The background consists of unique mapped genes with valid comparison
statistics. Empty enrichment results are valid and should not be
interpreted as evidence of no biological effect.

## Export the processed object

``` r

ProtPipe2::export_protpipe_results(processed, output_dir = "protpipe-results")
write.table(de, "differential-results.tsv", sep = "\t", row.names = FALSE)
saveRDS(pathways, "pathways.rds")
```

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
    ##   [1] RColorBrewer_1.1-3      jsonlite_2.0.0          tidydr_0.0.7           
    ##   [4] magrittr_2.0.5          ggtangle_0.1.6          farver_2.1.2           
    ##   [7] rmarkdown_2.32          fs_2.1.0                ragg_1.6.0             
    ##  [10] vctrs_0.7.4             memoise_2.0.1           ggtree_4.2.1           
    ##  [13] htmltools_0.5.9         S4Arrays_1.12.1         SparseArray_1.12.3     
    ##  [16] gridGraphics_0.5-1      sass_0.5.0              bslib_0.12.0           
    ##  [19] htmlwidgets_1.6.4       desc_1.4.3              plyr_1.8.9             
    ##  [22] httr2_1.3.0             cachem_1.1.0            igraph_2.3.4           
    ##  [25] lifecycle_1.0.5         pkgconfig_2.0.3         Matrix_1.7-6           
    ##  [28] R6_2.6.1                fastmap_1.2.0           gson_0.2.2             
    ##  [31] digest_0.6.39           aplot_0.3.2             enrichplot_1.32.1      
    ##  [34] ggnewscale_0.5.2        patchwork_1.3.2         AnnotationDbi_1.74.0   
    ##  [37] aisdk_1.4.12            ps_1.9.3                textshaping_1.1.0      
    ##  [40] RSQLite_3.54.1          org.Hs.eg.db_3.23.1     labeling_0.4.3         
    ##  [43] httr_1.4.9              polyclip_1.10-7         abind_1.4-8            
    ##  [46] compiler_4.6.2          bit64_4.8.6             fontquiver_0.2.1       
    ##  [49] withr_3.0.3             S7_1.0.1                DBI_1.4.0              
    ##  [52] ggforce_0.6.0           duckdb_2.0.1            MASS_7.3-66            
    ##  [55] DelayedArray_0.38.2     tools_4.6.2             otel_0.3.0             
    ##  [58] ape_5.8-1               scatterpie_0.2.6        glue_1.8.1             
    ##  [61] callr_3.8.0             nlme_3.1-171            GOSemSim_2.38.3        
    ##  [64] grid_4.6.2              cluster_2.1.8.3         reshape2_1.4.5         
    ##  [67] gtable_0.3.6            tidyr_1.3.2             data.table_1.18.6.1    
    ##  [70] XVector_0.52.0          ggrepel_0.9.8           pillar_1.11.1          
    ##  [73] stringr_1.6.0           yulab.utils_0.2.7       limma_3.68.5           
    ##  [76] splines_4.6.2           dplyr_1.2.1             tweenr_2.0.3           
    ##  [79] treeio_1.36.1           lattice_0.23-1          bit_4.6.0              
    ##  [82] tidyselect_1.2.1        fontLiberation_0.1.0    GO.db_3.23.1           
    ##  [85] Biostrings_2.80.2       knitr_1.52              fontBitstreamVera_0.1.1
    ##  [88] xfun_0.63               OlinkAnalyze_5.1.0      statmod_1.5.2          
    ##  [91] stringi_1.8.9           lazyeval_0.2.3          ggfun_0.2.3            
    ##  [94] yaml_2.3.12             evaluate_1.0.5          gdtools_0.6.0          
    ##  [97] tibble_3.3.1            qvalue_2.44.0           ggplotify_0.1.4        
    ## [100] cli_3.6.6               systemfonts_1.3.6       processx_3.10.0        
    ## [103] jquerylib_0.1.4         Rcpp_1.1.2              dbplyr_2.6.0           
    ## [106] png_0.1-9               parallel_4.6.2          pkgdown_2.2.1          
    ## [109] ggplot2_4.0.5           blob_1.3.0              clusterProfiler_4.20.3 
    ## [112] DOSE_4.6.0              tidytree_0.5.0          ggiraph_0.9.9          
    ## [115] enrichit_0.2.8          scales_1.4.0            purrr_1.2.2            
    ## [118] crayon_1.5.3            rlang_1.3.0             KEGGREST_1.52.2
