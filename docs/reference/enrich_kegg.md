# Perform KEGG Over-Representation Analysis (ORA)

A wrapper around clusterProfiler::enrichKEGG to perform ORA to find
enriched KEGG pathways from a list of significant genes.

## Usage

``` r
enrich_kegg(
  gene_id,
  all_gene_vector,
  enrich_pvalue = 1,
  org = org.Hs.eg.db::org.Hs.eg.db,
  organism = "hsa"
)
```

## Arguments

- gene_id:

  A character vector of significant Entrez gene IDs to test for
  enrichment.

- all_gene_vector:

  A character vector of all background (universe) Entrez gene IDs
  against which to test.

- enrich_pvalue:

  The BH-adjusted p-value cutoff. Defaults to 1. Q-values are not used
  for filtering.

- org:

  An organism annotation database (e.g., org.Hs.eg.db) used to map
  Entrez IDs to gene symbols.

- organism:

  A character string for the KEGG organism code (e.g., 'hsa' for human).

## Value

An enrichResult object if the analysis is successful and finds enriched
pathways, otherwise NULL.

## Examples

``` r
# \donttest{
genes <- c("7157", "1956", "672", "7124", "3569", "7422")
enrich_kegg(genes[seq_len(3)], genes) # Requires internet access.
#> Processing KEGG
#> Reading KEGG annotation online: "https://rest.kegg.jp/link/hsa/pathway"...
#> Reading KEGG annotation online: "https://rest.kegg.jp/list/pathway/hsa"...
#> No gene sets have size between 10 and 500 ...
#> --> return NULL...
#> NULL
# }
```
