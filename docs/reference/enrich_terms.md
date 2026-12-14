# Run Over-Representation Analysis for Custom Gene Sets

A thin wrapper around
[`clusterProfiler::enricher()`](https://rdrr.io/pkg/clusterProfiler/man/enricher.html)
for user-supplied gene sets represented as `TERM2GENE` and optional
`TERM2NAME` tables.

## Usage

``` r
enrich_terms(
  gene_id,
  all_gene_vector,
  term2gene,
  term2name = NULL,
  enrich_pvalue = 1
)
```

## Arguments

- gene_id:

  A character vector of significant gene IDs.

- all_gene_vector:

  A character vector containing the background universe.

- term2gene:

  A two-column data frame with term IDs in the first column and gene IDs
  in the second.

- term2name:

  An optional two-column data frame with term IDs and readable term
  names.

- enrich_pvalue:

  The BH-adjusted p-value cutoff. Defaults to `1`. Q-values are not used
  for filtering.

## Value

An `enrichResult` object, or `NULL` if no terms are enriched.

## Examples

``` r
universe <- as.character(seq_len(20))
sets <- data.frame(term = rep(c("A", "B"), each = 10),
                   gene = universe)
enrich_terms(universe[seq_len(10)], universe, sets)
#> qvalue::qvalue() could not estimate q-values; the qvalue column is NA and p.adjust is unaffected. Reason: ERROR: The estimated pi0 <= 0. Check that you have valid p-values or use a different range of lambda.
#> #
#> # over-representation test
#> #
#> #...@organism     unknown 
#> #...@ontology     unknown 
#> #...@keytype      unknown 
#> #...@gene     chr [1:10] "1" "2" "3" "4" "5" "6" "7" "8" "9" "10"
#> #...pvalues adjusted by 'BH' with cutoff < 1
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> #...1 enriched terms found
#> 'data.frame':    1 obs. of  16 variables:
#>  $ ID            : chr "A"
#>  $ Description   : chr "A"
#>  $ GeneRatio     : chr "10/10"
#>  $ BgRatio       : chr "10/20"
#>  $ RichFactor    : num 1
#>  $ FoldEnrichment: num 2
#>  $ oddsRatio     : num Inf
#>  $ zScore        : num 4.36
#>  $ pvalue        : num 5.41e-06
#>  $ p.adjust      : num 5.41e-06
#>  $ qvalue        : num NA
#>  $ geneID        : chr "1/2/3/4/5/6/7/8/9/10"
#>  $ Count         : int 10
#>  $ SetSize       : int 10
#>  $ DESize        : int 10
#>  $ UniverseSize  : int 20
#> #...Citation
```
