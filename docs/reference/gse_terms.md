# Run GSEA for Custom Gene Sets

A thin wrapper around
[`clusterProfiler::GSEA()`](https://rdrr.io/pkg/clusterProfiler/man/GSEA.html)
for user-supplied gene sets represented as `TERM2GENE` and optional
`TERM2NAME` tables.

## Usage

``` r
gse_terms(gene_list, term2gene, term2name = NULL, enrich_pvalue = 1)
```

## Arguments

- gene_list:

  A named numeric vector of ranked genes.

- term2gene:

  A two-column data frame with term IDs in the first column and gene IDs
  in the second.

- term2name:

  An optional two-column data frame with term IDs and readable term
  names.

- enrich_pvalue:

  The BH-adjusted p-value cutoff. Defaults to `1`.

## Value

A `gseaResult` object, or `NULL` if no terms are enriched.

## Examples

``` r
universe <- as.character(seq_len(20))
sets <- data.frame(term = rep(c("A", "B"), each = 10),
                   gene = universe)
ranks <- stats::setNames(c(seq(2, 1.1, length.out = 10),
                          seq(-1.1, -2, length.out = 10)), universe)
withr::with_seed(17, gse_terms(ranks, sets))
#> #
#> # Gene Set Enrichment Analysis
#> #
#> #...@organism     unknown 
#> #...@setType      unknown 
#> #...@keytype      unknown 
#> #...@geneList     Named num [1:20] 2 1.9 1.8 1.7 1.6 1.5 1.4 1.3 1.2 1.1 ...
#>  - attr(*, "names")= chr [1:20] "1" "2" "3" "4" ...
#> #...nPerm     1000 
#> #...pvalues adjusted by 'BH' with cutoff < 1
#> #...2 enriched terms found
#> 'data.frame':    2 obs. of  12 variables:
#>  $ ID             : chr  "A" "B"
#>  $ Description    : chr  "A" "B"
#>  $ setSize        : int  10 10
#>  $ enrichmentScore: num  1 -1
#>  $ NES            : num  2.76 -2.73
#>  $ pvalue         : num  1 1
#>  $ p.adjust       : num  1 1
#>  $ qvalue         : num  1 1
#>  $ rank           : int  10 11
#>  $ leading_edge   : chr  "tags=100%, list=50%, signal=100%" "tags=100%, list=55%, signal=90%"
#>  $ core_enrichment: chr  "1/2/3/4/5/6/7/8/9/10" "11/12/13/14/15/16/17/18/19/20"
#>  $ log2err        : num  0.144 0.144
#> #...Citation
```
