# Perform Gene Ontology (GO) Over-Representation Analysis (ORA)

A wrapper around clusterProfiler::enrichGO to perform ORA to find
enriched GO terms (Biological Process, Molecular Function, Cellular
Component).

## Usage

``` r
enrich_go(
  gene_id,
  all_gene_vector,
  enrich_pvalue = 1,
  org = org.Hs.eg.db::org.Hs.eg.db,
  ont = "BP"
)
```

## Arguments

- gene_id:

  A character vector of significant Entrez gene IDs to test.

- all_gene_vector:

  A character vector of all background (universe) Entrez gene IDs
  against which to test.

- enrich_pvalue:

  The BH-adjusted p-value cutoff. Defaults to 1. Q-values are not used
  for filtering.

- org:

  An organism annotation database (e.g., org.Hs.eg.db).

- ont:

  GO ontology to test. One of `"BP"`, `"MF"`, `"CC"`, or `"ALL"`.

## Value

An enrichResult object if the analysis is successful and finds enriched
terms, otherwise NULL.

## Examples

``` r
# \donttest{
genes <- c("7157", "1956", "672", "7124", "3569", "7422")
enrich_go(genes[seq_len(3)], genes)
#> 
#> Processing GO
#> No gene sets have size between 10 and 500 ...
#> --> return NULL...
#> NULL
# }
```
