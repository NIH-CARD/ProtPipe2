# Getting started with ProtPipe2

## Introduction

The `ProtPipe2` package provides downstream proteomics workflows based
on `SummarizedExperiment`. This vignette uses a packaged example object
so the analysis starts from a ready-to-use dataset rather than
reconstructing the object from raw files.

## Setup and Data Loading

First, we load the `ProtPipe2` package.

``` r

suppressPackageStartupMessages(library(ProtPipe2))
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
library(SummarizedExperiment)
library(ggplot2) # For plot customization
```

Load the packaged example object with
[`data()`](https://rdrr.io/r/utils/data.html). This object was created
from `EXAMPLES/basic_example_data/iPSC.csv` without supplying external
sample metadata, so the only sample annotation present initially is
`differentiation_day`.

``` r

data("protpipe_example_se")
se <- protpipe_example_se

se
#> class: SummarizedExperiment 
#> dim: 9119 42 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(2): PG.ProteinGroups PG.Genes
#> colnames(42): Day0_1 Day0_2 ... Day21_5 Day21_6
#> colData names(1): differentiation_day
colData(se)
#> DataFrame with 42 rows and 1 column
#>         differentiation_day
#>                 <character>
#> Day0_1                 Day0
#> Day0_2                 Day0
#> Day0_3                 Day0
#> Day0_4                 Day0
#> Day0_5                 Day0
#> ...                     ...
#> Day21_2               Day21
#> Day21_3               Day21
#> Day21_4               Day21
#> Day21_5               Day21
#> Day21_6               Day21
```

## Initial Quality Control (QC)

Before normalization and analysis, we should assess the quality of our
data.

### Protein Counts and Intensity Distributions

We can check the number of proteins identified in each sample and
visualize the intensity distributions with boxplots.

``` r

# Get the number of identified proteins per sample
ProtPipe2::get_pg_counts(se)
#>          Sample Protein_Groups
#> Day0_1   Day0_1           8746
#> Day0_2   Day0_2           8451
#> Day0_3   Day0_3           8571
#> Day0_4   Day0_4           8697
#> Day0_5   Day0_5           8592
#> Day0_6   Day0_6           8433
#> Day28_1 Day28_1           7686
#> Day28_2 Day28_2           7541
#> Day28_3 Day28_3           7305
#> Day28_4 Day28_4           7570
#> Day28_5 Day28_5           7500
#> Day28_6 Day28_6           7631
#> Day03_1 Day03_1           8334
#> Day03_2 Day03_2           8261
#> Day03_3 Day03_3           8193
#> Day03_4 Day03_4           7734
#> Day03_5 Day03_5           8259
#> Day03_6 Day03_6           8229
#> Day07_1 Day07_1           7660
#> Day07_2 Day07_2           7569
#> Day07_3 Day07_3           7939
#> Day07_4 Day07_4           8026
#> Day07_5 Day07_5           7935
#> Day07_6 Day07_6           7755
#> Day10_1 Day10_1           7835
#> Day10_2 Day10_2           7965
#> Day10_3 Day10_3           7663
#> Day10_4 Day10_4           7902
#> Day10_5 Day10_5           7629
#> Day10_6 Day10_6           7724
#> Day14_1 Day14_1           7813
#> Day14_2 Day14_2           7777
#> Day14_3 Day14_3           7827
#> Day14_4 Day14_4           7725
#> Day14_5 Day14_5           7756
#> Day14_6 Day14_6           7653
#> Day21_1 Day21_1           7810
#> Day21_2 Day21_2           7654
#> Day21_3 Day21_3           7815
#> Day21_4 Day21_4           7696
#> Day21_5 Day21_5           7765
#> Day21_6 Day21_6           7771

# Plot the counts for each sample
ProtPipe2::plot_pg_counts(se)
```

![](getting-started_files/figure-html/qc-plots-1.png)

``` r


# Plot the intensity distributions for each sample
ProtPipe2::plot_pg_intensities(se)
```

![](getting-started_files/figure-html/qc-plots-2.png) These plots help
us identify any samples that behave as strong outliers.

### Sample Correlation

Next, we can assess the reproducibility between replicates by plotting a
correlation heatmap. Samples from the same condition should generally
cluster together.

``` r

ProtPipe2::plot_correlation_heatmap(se)
```

![](getting-started_files/figure-html/correlation-heatmap-1.png)

### Coefficient of variation (MS)

Calculate CV (100 × SD / mean) on observed linear-scale intensities
before log2 transformation and imputation. Technical replicates assess
precision; biological replicates also include biological variability.
Features with fewer than two observed values have undefined CV (NA).

``` r

ProtPipe2::plot_CVs(se, condition = "differentiation_day")
#> Insufficient observations in group Day0: 279 protein(s); CV set to NA.
#> Insufficient observations in group Day28: 1143 protein(s); CV set to NA.
#> Insufficient observations in group Day03: 597 protein(s); CV set to NA.
#> Insufficient observations in group Day07: 876 protein(s); CV set to NA.
#> Insufficient observations in group Day10: 982 protein(s); CV set to NA.
#> Insufficient observations in group Day14: 1013 protein(s); CV set to NA.
#> Insufficient observations in group Day21: 1022 protein(s); CV set to NA.
```

![](getting-started_files/figure-html/cv-1.png)

## Data Pre-processing

`ProtPipe2` includes functions for common pre-processing steps like
normalization and imputation. Each operation records its name,
parameters, and details in `metadata(se)$processing_log`.

### Normalization

Here, we apply median normalization to align the intensity distributions
across all samples.

``` r

se_normalized <- ProtPipe2::median_normalize(se)

# We can re-plot the intensities to see the effect of normalization
ProtPipe2::plot_pg_intensities(se_normalized)
```

![](getting-started_files/figure-html/normalization-1.png)

### Transformation

Downstream multivariate and differential analyses use log2-scale
abundance. For linear-scale inputs, transform once after optional
normalization. Olink NPX is already log2 scaled and must not be
transformed again.

``` r

se_log2 <- ProtPipe2::log2_transform(se_normalized)
```

### Imputation

Missing values must be handled before many downstream analyses. For this
DIA example, we use sample-wise down-shifted normal imputation (the
default), assuming missingness is primarily due to low abundance. This
assumption is not universal and should not be automatically applied to
Olink or SomaScan. Set a seed for reproducibility. Use
`method = "protein"` to reproduce the previous default. Both methods
leave entirely missing features unresolved. If no log2 step is recorded,
[`impute_left_dist()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_left_dist.md)
assumes linear intensities and automatically applies `log2(x + 1)` with
a message. Externally log2-scaled inputs must be marked in the
processing history before calling it. Unresolved missing values must be
checked before downstream analysis.

``` r

se_imputed <- ProtPipe2::impute_left_dist(se_log2, seed = 123, method = "sample")

# Check for unresolved missing values before downstream analysis
any(is.na(assay(se_imputed)))
#> [1] FALSE

# Create a preprocessing report 
report <- tempfile(fileext = ".md")
tryCatch({
  generate_preprocessing_report(se_imputed, output_file = report)
}, finally = unlink(report))
#> Preprocessing report written to: /tmp/RtmpqC6Kd9/file237b4e07151c.md
```

### Exporting a reproducible analysis bundle

The same analysis object used by the Shiny app can be exported for local
inspection or reuse. The bundle includes the processed abundance matrix,
feature and sample annotations, an ordered Markdown processing report,
and the complete `SummarizedExperiment` object.

``` r

out_dir <- tempfile("protpipe-export-")
dir.create(out_dir)
tryCatch({
  export_protpipe_results(se_imputed, output_dir = out_dir)
}, finally = unlink(out_dir, recursive = TRUE))
```

For Olink and SomaScan imports, detection filtering preserves the
reported NPX or RFU values. Subsequent preprocessing may change the
exported abundance matrix. Platform-aware detection information remains
in the object’s separate `detected` assay.

## Downstream Analysis and Visualization

With a clean, complete dataset, we can now explore the relationships
between samples and proteins.

### Principal Component Analysis (PCA)

PCA is a powerful tool for visualizing the primary sources of variation
in the data and assessing sample clustering.

``` r

# The plot_PCs function is a convenient wrapper that calculates and plots the results
ProtPipe2::plot_PCs(se_imputed, condition = "differentiation_day") +
  labs(title = "PCA by time point")
```

![](getting-started_files/figure-html/pca-plot-1.png)

### UMAP

Lets plot a UMAP.

``` r

# plot_umap calculates the embedding and returns a ggplot object.
ProtPipe2::plot_umap(se_imputed, condition = "differentiation_day", neighbors = 6, seed = 123) +
  labs(title = "UMAP by time point")
```

![](getting-started_files/figure-html/umap-plot-1.png)

### Differential Expression

To illustrate a simple two-group comparison, we compare Day 28 and Day 0
directly with limma. For adjusted analyses, supply covariate column
names through `covariates`. Inspect confounding with
[`diagnose_batch()`](https://nih-card.github.io/ProtPipe2/docs/reference/diagnose_batch.md)
before batch correction; completely confounded effects cannot be
separated.

``` r

de <- ProtPipe2::do_limma_binary(
  se_imputed,
  condition = "differentiation_day",
  control_group = "Day0",
  treatment_group = "Day28"
)

ProtPipe2::plot_volcano(
  de,
  label_col = "PG.Genes"
)
```

![](getting-started_files/figure-html/volcano-plot-1.png)

### Pathway Analysis

We can perform a simple Gene Ontology enrichment analysis on the
differential expression results. UniProt-first mapping retains
protein-level results and excludes unresolved mappings only from
enrichment. ORA uses unique valid tested mapped genes as its universe;
GSEA uses median finite effects per gene. BH-adjusted P-values determine
enrichment significance. Imputation choice and gene-level aggregation
can change pathway conclusions.

``` r

pathways <- ProtPipe2::enrich_pathways(
  de,
  gene_col = "PG.Genes",
  source = "go",
  run_gsea = FALSE,
  run_kegg = FALSE
)
#> 
#> 
#> 'select()' returned 1:many mapping between keys and columns
#> 'select()' returned 1:many mapping between keys and columns
#> Processing GO
#> Processing GO

pathways$plots$ora_up_dotplot
```

![](getting-started_files/figure-html/pathway-analysis-1.png)

### Protein Expression Heatmap

Finally, we can visualize the expression patterns of the proteins across
our samples using a heatmap. The data is automatically Z-scored by row
to highlight relative expression changes.

``` r

# Plot a heatmap of all proteins with row and column clustering
ProtPipe2::plot_proteomics_heatmap(
  se_imputed,
  protmeta_col = "PG.Genes",
  condition = "differentiation_day",
  cluster_rows = TRUE,
  cluster_cols = TRUE
)
#> Condition provided. Summarizing replicates into means...
```

![](getting-started_files/figure-html/final-heatmap-1.png)

``` r


top_genes <- unique(stats::na.omit(de$PG.Genes))[1:4]

ProtPipe2::plot_proteomics_heatmap(
  se_imputed,
  protmeta_col = "PG.Genes",
  condition = "differentiation_day",
  genes = top_genes,
  cluster_rows = TRUE,
  cluster_cols = TRUE
)
#> Condition provided. Summarizing replicates into means...
```

![](getting-started_files/figure-html/final-heatmap-2.png)

## Conclusion

This vignette demonstrated a complete ProtPipe2 workflow starting from a
packaged `SummarizedExperiment`. The same pattern extends to
user-supplied objects constructed with
[`create_se()`](https://nih-card.github.io/ProtPipe2/docs/reference/create_se.md).

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] ggplot2_4.0.5               SummarizedExperiment_1.42.0
#>  [3] Biobase_2.72.0              GenomicRanges_1.64.0       
#>  [5] Seqinfo_1.2.0               IRanges_2.46.0             
#>  [7] S4Vectors_0.50.3            BiocGenerics_0.58.1        
#>  [9] generics_0.1.4              MatrixGenerics_1.24.0      
#> [11] matrixStats_1.6.0           ProtPipe2_0.99.0           
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3      jsonlite_2.0.0          tidydr_0.0.7           
#>   [4] umap_0.2.10.0           magrittr_2.0.5          ggtangle_0.1.6         
#>   [7] farver_2.1.2            rmarkdown_2.32          fs_2.1.0               
#>  [10] ragg_1.6.0              vctrs_0.7.4             memoise_2.0.1          
#>  [13] ggtree_4.2.1            askpass_1.2.1           htmltools_0.5.9        
#>  [16] S4Arrays_1.12.1         SparseArray_1.12.3      gridGraphics_0.5-1     
#>  [19] sass_0.5.0              bslib_0.12.0            htmlwidgets_1.6.4      
#>  [22] desc_1.4.3              plyr_1.8.9              httr2_1.3.0            
#>  [25] cachem_1.1.0            igraph_2.3.4            lifecycle_1.0.5        
#>  [28] pkgconfig_2.0.3         gson_0.2.2              Matrix_1.7-6           
#>  [31] R6_2.6.1                fastmap_1.2.0           digest_0.6.39          
#>  [34] aplot_0.3.2             enrichplot_1.32.1       ggnewscale_0.5.2       
#>  [37] patchwork_1.3.2         AnnotationDbi_1.74.0    aisdk_1.4.12           
#>  [40] ps_1.9.3                RSpectra_0.16-2         textshaping_1.1.0      
#>  [43] RSQLite_3.54.1          org.Hs.eg.db_3.23.1     labeling_0.4.3         
#>  [46] httr_1.4.9              polyclip_1.10-7         abind_1.4-8            
#>  [49] compiler_4.6.2          bit64_4.8.6             fontquiver_0.2.1       
#>  [52] withr_3.0.3             S7_1.0.1                DBI_1.4.0              
#>  [55] ggforce_0.6.0           MASS_7.3-66             openssl_3.0.0          
#>  [58] DelayedArray_0.38.2     tools_4.6.2             otel_0.3.0             
#>  [61] ape_5.8-1               scatterpie_0.2.6        glue_1.8.1             
#>  [64] callr_3.8.0             nlme_3.1-171            GOSemSim_2.38.3        
#>  [67] grid_4.6.2              cluster_2.1.8.3         reshape2_1.4.5         
#>  [70] gtable_0.3.6            tidyr_1.3.2             data.table_1.18.6.1    
#>  [73] XVector_0.52.0          ggrepel_0.9.8           pillar_1.11.1          
#>  [76] stringr_1.6.0           yulab.utils_0.2.7       limma_3.68.5           
#>  [79] splines_4.6.2           tweenr_2.0.3            dplyr_1.2.1            
#>  [82] treeio_1.36.1           lattice_0.23-1          bit_4.6.0              
#>  [85] tidyselect_1.2.1        fontLiberation_0.1.0    GO.db_3.23.1           
#>  [88] Biostrings_2.80.2       knitr_1.52              fontBitstreamVera_0.1.1
#>  [91] xfun_0.63               statmod_1.5.2           stringi_1.8.9          
#>  [94] lazyeval_0.2.3          ggfun_0.2.3             yaml_2.3.12            
#>  [97] evaluate_1.0.5          qvalue_2.44.0           gdtools_0.6.0          
#> [100] tibble_3.3.1            ggplotify_0.1.4         cli_3.6.6              
#> [103] reticulate_1.48.0       systemfonts_1.3.6       processx_3.10.0        
#> [106] jquerylib_0.1.4         Rcpp_1.1.2              png_0.1-9              
#> [109] parallel_4.6.2          pkgdown_2.2.1           blob_1.3.0             
#> [112] clusterProfiler_4.20.3  DOSE_4.6.0              tidytree_0.5.0         
#> [115] ggiraph_0.9.9           enrichit_0.2.8          scales_1.4.0           
#> [118] purrr_1.2.2             crayon_1.5.3            rlang_1.3.0            
#> [121] KEGGREST_1.52.2
```
