# SomaScan: RFU group comparison

## Scientific question and data

Demonstrate a two-group comparison using the example distributed with
SomaDataIO. This is not the publication cohort. Install the optional
dependency before rendering this article.

``` r

install.packages("SomaDataIO")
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

se <- ProtPipe2::load_example_data("somascan")
```

## Inspect the imported data

``` r

dim(se)
```

    ## [1] 5284  170

``` r

head(as.data.frame(colData(se)))
```

    ##                PlateId PlateRunDate  ScannerID PlatePosition      SlideId
    ## X1 Example Adat Set001   2020-06-18 SG15214400            H9 258495800012
    ## X2 Example Adat Set001   2020-06-18 SG15214400            H8 258495800004
    ## X3 Example Adat Set001   2020-06-18 SG15214400            H7 258495800010
    ## X4 Example Adat Set001   2020-06-18 SG15214400            H6 258495800003
    ## X5 Example Adat Set001   2020-06-18 SG15214400            H5 258495800009
    ## X6 Example Adat Set001   2020-06-18 SG15214400            H4 258495800012
    ##    Subarray SampleType PercentDilution SampleMatrix Barcode Barcode2d
    ## X1        3     Sample              20   Plasma-PPT      NA      <NA>
    ## X2        7     Sample              20   Plasma-PPT      NA      <NA>
    ## X3        8     Sample              20   Plasma-PPT      NA      <NA>
    ## X4        4     Sample              20   Plasma-PPT      NA      <NA>
    ## X5        4     Sample              20   Plasma-PPT      NA      <NA>
    ## X6        8     Sample              20   Plasma-PPT      NA      <NA>
    ##    SampleName SampleNotes AliquotingNotes SampleDescription AssayNotes
    ## X1         NA          NA              NA              <NA>         NA
    ## X2         NA          NA              NA              <NA>         NA
    ## X3         NA          NA              NA              <NA>         NA
    ## X4         NA          NA              NA              <NA>         NA
    ## X5         NA          NA              NA              <NA>         NA
    ## X6         NA          NA              NA              <NA>         NA
    ##    TimePoint ExtIdentifier SsfExtId SampleGroup SiteId TubeUniqueID CLI
    ## X1        NA            NA       NA          NA     NA           NA  NA
    ## X2        NA            NA       NA          NA     NA           NA  NA
    ## X3        NA            NA       NA          NA     NA           NA  NA
    ## X4        NA            NA       NA          NA     NA           NA  NA
    ## X5        NA            NA       NA          NA     NA           NA  NA
    ## X6        NA            NA       NA          NA     NA           NA  NA
    ##    HybControlNormScale RowCheck NormScale_20 NormScale_0_005 NormScale_0_5
    ## X1           0.9818600     PASS    1.0369358       0.8570162     0.7771749
    ## X2           0.9667183     PASS    0.9602251       0.8485842     0.8520195
    ## X3           1.0019307     PASS    0.9841162       1.0327016     0.9151915
    ## X4           0.9401796     PASS    1.0783988       0.9462684     0.9124673
    ## X5           0.9462110     PASS    0.8467945       0.9290455     0.7741306
    ## X6           0.9608599     PASS    0.8503187       1.0687939     1.0239602
    ##    ANMLFractionUsed_20 ANMLFractionUsed_0_005 ANMLFractionUsed_0_5 Age Sex
    ## X1               0.914                  0.869                0.903  76   F
    ## X2               0.937                  0.956                0.973  55   F
    ## X3               0.907                  0.919                0.915  47   M
    ## X4               0.934                  0.919                0.912  37   M
    ## X5               0.707                  0.894                0.708  71   F
    ## X6               0.634                  0.844                0.658  41   F
    ##    base_condition
    ## X1              1
    ## X2              2
    ## X3              3
    ## X4              4
    ## X5              5
    ## X6              6

``` r

head(as.data.frame(rowData(se)))
```

    ##        AptName                                     TargetFullName Protein_Group
    ## 1 seq.10000.28                                 Beta-crystallin B2        P43320
    ## 2  seq.10001.7 RAF proto-oncogene serine/threonine-protein kinase        P04049
    ## 3 seq.10003.15                             Zinc finger protein 41        P51814
    ## 4 seq.10006.25                ETS domain-containing protein Elk-1        P19419
    ## 5 seq.10008.43              Guanylyl cyclase-activating protein 1        P43080
    ## 6 seq.10011.65        Inositol polyphosphate 5-phosphatase OCRL-1        Q01968
    ##    Genes Organism    Type   Buffer Calibrator
    ## 1 CRYBB2    Human Protein 43.46667     691.99
    ## 2   RAF1    Human Protein 45.38333     227.30
    ## 3  ZNF41    Human Protein 37.78333     123.78
    ## 4   ELK1    Human Protein 38.95000     633.61
    ## 5 GUCA1A    Human Protein 36.81667     580.86
    ## 6   OCRL    Human Protein 91.81667    2795.75

``` r

assayNames(se)
```

    ## [1] "intensities" "detected"

``` r

ProtPipe2::plot_pg_counts(se)
```

![](somascan_files/figure-html/unnamed-chunk-3-1.png)

``` r

ProtPipe2::plot_pg_intensities(se)
```

![](somascan_files/figure-html/unnamed-chunk-3-2.png)

``` r

ProtPipe2::plot_correlation_heatmap(se)
```

![](somascan_files/figure-html/unnamed-chunk-3-3.png)

Inspect sample counts and distributions before selecting exclusions.
Correlation alone does not establish sample quality. \## Detection and
preprocessing

RFU is linear; transform once before comparison. Detection is stored
separately from abundance. SomaScan uses buffer-referenced detection,
not a validated assay LOD. The 10% minimum detection thresholds below
are deliberately permissive and illustrative, not universal
recommendations.

``` r

summary(rowMeans(assay(se, "detected"), na.rm = TRUE))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.1471  1.0000  1.0000  0.9982  1.0000  1.0000

``` r

processed <- ProtPipe2::filter_by_detection_rate(se, 10, 10)
processed <- ProtPipe2::log2_transform(processed)
# For this complete-case demonstration, retain finite rows only.
processed <- processed[rowSums(!is.finite(assay(processed))) == 0, ]
dim(processed)
```

    ## [1] 5284  170

Complete-case filtering can favor high-detection features. No imputation
or additional normalization is assumed here. Detection filtering does
not replace below-threshold reported abundances with missing values. \##
Explore and compare samples

``` r

stopifnot(all(is.finite(assay(processed))))
ProtPipe2::plot_PCs(processed, condition = "Sex")
```

![](somascan_files/figure-html/unnamed-chunk-5-1.png)

``` r

table(colData(processed)[["Sex"]])
```

    ## 
    ##  F  M 
    ## 85 85

``` r

de <- ProtPipe2::do_limma_binary(processed,
  condition = "Sex", control_group = "F",
  treatment_group = "M")
head(de[, c("Genes", "logFC", "P.Value", "adj.P.Val")])
```

    ##         Genes      logFC      P.Value    adj.P.Val
    ## 4621     KLK3  2.5670491 2.084060e-52 1.101218e-48
    ## 4018      PZP -3.6404794 3.010097e-31 7.952677e-28
    ## 4371   SPINT3  0.8461127 6.144152e-22 1.082190e-18
    ## 2847 CGA FSHB -1.8595247 3.821340e-18 5.047990e-15
    ## 1876    ENPP2 -0.4791569 6.242353e-17 6.596919e-14
    ## 3751 DEFB104A  0.8897087 1.860560e-15 1.638533e-12

``` r

sum(de$adj.P.Val <= 0.05, na.rm = TRUE)
```

    ## [1] 105

``` r

ProtPipe2::plot_volcano(de, label_col = "Genes")
```

![](somascan_files/figure-html/unnamed-chunk-5-2.png)

Positive logFC indicates higher abundance in M relative to F. Use
BH-adjusted P-values for inference; these example comparisons
demonstrate the software, not validated biological discoveries.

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
    ## 'select()' returned 1:many mapping between keys and columns

    ## Processing GO
    ## Processing GO

``` r

head(pathways$results$ora_gene_input)
```

    ##   ENTREZID  direction
    ## 1      354         up
    ## 2     5858       down
    ## 3    10816         up
    ## 4     5168 background
    ## 5   140596         up
    ## 6     7180         up

``` r

for (nm in c("ora_up", "ora_down")) {
  print(head(pathways$results[[nm]]))
  if (!is.null(pathways$plots[[paste0(nm, "_dotplot")]]))
    print(pathways$plots[[paste0(nm, "_dotplot")]])
}
```

    ##                    ID                   Description GeneRatio  BgRatio
    ## GO:0009617 GO:0009617         response to bacterium       5/7 308/4421
    ## GO:0042742 GO:0042742 defense response to bacterium       4/7 168/4421
    ##            RichFactor FoldEnrichment oddsRatio   zScore       pvalue
    ## GO:0009617 0.01623377       10.25278  33.91914 6.703666 2.972234e-05
    ## GO:0042742 0.02380952       15.03741  34.55285 7.386489 6.440956e-05
    ##               p.adjust      qvalue                         geneID Count SetSize
    ## GO:0009617 0.006211968 0.004974580 KLK3/DEFB104A/REN/DEFB4A/LACRT     5     308
    ## GO:0042742 0.006730800 0.005390064     KLK3/DEFB104A/DEFB4A/LACRT     4     168
    ##            DESize UniverseSize
    ## GO:0009617      7         4421
    ## GO:0042742      7         4421

![](somascan_files/figure-html/unnamed-chunk-6-1.png)

    ##                    ID                                     Description GeneRatio
    ## GO:0032757 GO:0032757 positive regulation of interleukin-8 production       2/3
    ## GO:0042267 GO:0042267       natural killer cell mediated cytotoxicity       2/3
    ## GO:0002228 GO:0002228           natural killer cell mediated immunity       2/3
    ## GO:0030101 GO:0030101                  natural killer cell activation       2/3
    ## GO:0032637 GO:0032637                        interleukin-8 production       2/3
    ## GO:0032677 GO:0032677          regulation of interleukin-8 production       2/3
    ##            BgRatio RichFactor FoldEnrichment oddsRatio   zScore       pvalue
    ## GO:0032757 45/4421 0.04444444       65.49630  203.4884 11.33082 0.0003020071
    ## GO:0042267 46/4421 0.04347826       64.07246  198.8182 11.20440 0.0003156868
    ## GO:0002228 48/4421 0.04166667       61.40278  190.0870 10.96344 0.0003439483
    ## GO:0030101 53/4421 0.03773585       55.61006  171.2549 10.42145 0.0004198588
    ## GO:0032637 55/4421 0.03636364       53.58788  164.7170 10.22549 0.0004523228
    ## GO:0032677 55/4421 0.03636364       53.58788  164.7170 10.22549 0.0004523228
    ##              p.adjust     qvalue  geneID Count SetSize DESize UniverseSize
    ## GO:0032757 0.03301956 0.01785485 LEP/CD2     2      45      3         4421
    ## GO:0042267 0.03301956 0.01785485 LEP/CD2     2      46      3         4421
    ## GO:0002228 0.03301956 0.01785485 LEP/CD2     2      48      3         4421
    ## GO:0030101 0.03301956 0.01785485 LEP/CD2     2      53      3         4421
    ## GO:0032637 0.03301956 0.01785485 LEP/CD2     2      55      3         4421
    ## GO:0032677 0.03301956 0.01785485 LEP/CD2     2      55      3         4421

![](somascan_files/figure-html/unnamed-chunk-6-2.png)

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
    ##  [13] htmltools_0.5.9         S4Arrays_1.12.1         cellranger_1.1.0       
    ##  [16] SparseArray_1.12.3      gridGraphics_0.5-1      sass_0.5.0             
    ##  [19] bslib_0.12.0            htmlwidgets_1.6.4       desc_1.4.3             
    ##  [22] plyr_1.8.9              httr2_1.3.0             cachem_1.1.0           
    ##  [25] igraph_2.3.4            lifecycle_1.0.5         pkgconfig_2.0.3        
    ##  [28] Matrix_1.7-6            R6_2.6.1                fastmap_1.2.0          
    ##  [31] gson_0.2.2              digest_0.6.39           aplot_0.3.2            
    ##  [34] enrichplot_1.32.1       ggnewscale_0.5.2        patchwork_1.3.2        
    ##  [37] AnnotationDbi_1.74.0    aisdk_1.4.12            ps_1.9.3               
    ##  [40] textshaping_1.1.0       RSQLite_3.54.1          org.Hs.eg.db_3.23.1    
    ##  [43] labeling_0.4.3          httr_1.4.9              polyclip_1.10-7        
    ##  [46] abind_1.4-8             compiler_4.6.2          bit64_4.8.6            
    ##  [49] fontquiver_0.2.1        withr_3.0.3             S7_1.0.1               
    ##  [52] DBI_1.4.0               ggforce_0.6.0           MASS_7.3-66            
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
    ##  [88] xfun_0.63               statmod_1.5.2           stringi_1.8.9          
    ##  [91] lazyeval_0.2.3          ggfun_0.2.3             yaml_2.3.12            
    ##  [94] evaluate_1.0.5          gdtools_0.6.0           tibble_3.3.1           
    ##  [97] qvalue_2.44.0           ggplotify_0.1.4         cli_3.6.6              
    ## [100] systemfonts_1.3.6       processx_3.10.0         jquerylib_0.1.4        
    ## [103] Rcpp_1.1.2              readxl_1.6.0            png_0.1-9              
    ## [106] parallel_4.6.2          pkgdown_2.2.1           ggplot2_4.0.5          
    ## [109] blob_1.3.0              clusterProfiler_4.20.3  DOSE_4.6.0             
    ## [112] tidytree_0.5.0          SomaDataIO_6.6.1        ggiraph_0.9.9          
    ## [115] enrichit_0.2.8          scales_1.4.0            purrr_1.2.2            
    ## [118] crayon_1.5.3            rlang_1.3.0             KEGGREST_1.52.2
