# Perform Gene Ontology (GO) Gene Set Enrichment Analysis (GSEA)

A wrapper around clusterProfiler::gseGO to perform GSEA for Gene
Ontology terms on a ranked list of genes.

## Usage

``` r
gse_go(
  gene_list,
  enrich_pvalue = 1,
  org = org.Hs.eg.db::org.Hs.eg.db,
  ont = "BP"
)
```

## Arguments

- gene_list:

  A named numeric vector of genes. Names should be Entrez IDs and values
  should be the ranking metric (e.g., log2 fold change).

- enrich_pvalue:

  The BH-adjusted p-value cutoff. Defaults to 1 (no cutoff).

- org:

  An organism annotation database (e.g., org.Hs.eg.db).

- ont:

  GO ontology to test. One of `"BP"`, `"MF"`, `"CC"`, or `"ALL"`.

## Value

A gseResult object if the analysis is successful and finds enriched
terms, otherwise NULL.

## Examples

``` r
# \donttest{
genes <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,
                             keytype = "ENTREZID")
genes <- sort(genes)[seq_len(200)]
ranks <- stats::setNames(seq(2, -2, length.out = 200), genes)
withr::with_seed(17, gse_go(ranks))
#> Processing GSEA GO
#> #
#> # Gene Set Enrichment Analysis
#> #
#> #...@organism     Homo sapiens 
#> #...@setType      BP 
#> #...@keytype      ENTREZID 
#> #...@geneList     Named num [1:200] 2 1.98 1.96 1.94 1.92 ...
#>  - attr(*, "names")= chr [1:200] "1" "10" "100" "1000" ...
#> #...nPerm     1000 
#> #...pvalues adjusted by 'BH' with cutoff < 1
#> #...26 enriched terms found
#> 'data.frame':    26 obs. of  12 variables:
#>  $ ID             : chr  "GO:0006396" "GO:0016070" "GO:0032774" "GO:0090304" ...
#>  $ Description    : chr  "RNA processing" "RNA metabolic process" "RNA biosynthetic process" "nucleic acid metabolic process" ...
#>  $ setSize        : int  63 68 68 68 68 71 72 72 73 77 ...
#>  $ enrichmentScore: num  0.591 0.519 0.519 0.519 0.519 ...
#>  $ NES            : num  2.7 2.39 2.39 2.39 2.39 ...
#>  $ pvalue         : num  8.73e-09 9.52e-07 9.52e-07 9.52e-07 9.52e-07 ...
#>  $ p.adjust       : num  2.27e-07 4.95e-06 4.95e-06 4.95e-06 4.95e-06 ...
#>  $ qvalue         : num  9.19e-08 2.00e-06 2.00e-06 2.00e-06 2.00e-06 ...
#>  $ rank           : int  119 119 119 119 119 119 119 119 119 119 ...
#>  $ leading_edge   : chr  "tags=100%, list=60%, signal=59%" "tags=97%, list=60%, signal=60%" "tags=97%, list=60%, signal=60%" "tags=97%, list=60%, signal=60%" ...
#>  $ core_enrichment: chr  "SNORD116-1/SNORD116-2/SNORD116-3/SNORD116-4/SNORD116-5/SNORD116-6/SNORD116-8/SNORD116-10/SNORD116-11/SNORD116-1"| __truncated__ "MED6/NR2E3/DUXB/SNORD116-1/SNORD116-2/SNORD116-3/SNORD116-4/SNORD116-5/SNORD116-6/SNORD116-8/SNORD116-10/SNORD1"| __truncated__ "MED6/NR2E3/DUXB/SNORD116-1/SNORD116-2/SNORD116-3/SNORD116-4/SNORD116-5/SNORD116-6/SNORD116-8/SNORD116-10/SNORD1"| __truncated__ "MED6/NR2E3/DUXB/SNORD116-1/SNORD116-2/SNORD116-3/SNORD116-4/SNORD116-5/SNORD116-6/SNORD116-8/SNORD116-10/SNORD1"| __truncated__ ...
#>  $ log2err        : num  0.748 0.659 0.659 0.659 0.659 ...
#> #...Citation
# }
```
