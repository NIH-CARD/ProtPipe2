# Add Entrez Gene IDs to a Data Frame

Maps protein accessions and gene symbols to unique Entrez IDs. Original
feature rows and annotations are retained, including unresolved rows.

## Usage

``` r
add_entrez(
  DE,
  org = org.Hs.eg.db::org.Hs.eg.db,
  gene_col = "Genes",
  uniprot_col = NULL
)
```

## Arguments

- DE:

  A data frame containing protein-level results.

- org:

  An organism annotation database object.

- gene_col:

  Column containing gene symbols.

- uniprot_col:

  Optional UniProt column. NULL detects PG.ProteinGroups or
  Protein_Group when present. Otherwise only symbols are used.

## Value

A data frame with ENTREZID, mapping status and candidate columns.
Unresolved features retain NA IDs; no feature rows are removed.

## Details

Semicolon, comma and whitespace delimit identifiers. UniProt is
preferred, with unique SYMBOL fallback or disambiguation. For Olink rows
identified by OlinkID, Genes and Assay labels are matched only as
complete strings, not split into words. Supply a verified gene-symbol
column via gene_col when available. Explicitly conflicting multi-gene
targets are excluded from gene-level enrichment.

## Examples

``` r
add_entrez(data.frame(Genes = c("TP53", "EGFR"),
                      Protein_Group = c("P04637", "P00533")))
#> 'select()' returned 1:1 mapping between keys and columns
#> 'select()' returned 1:1 mapping between keys and columns
#>   Genes Protein_Group ENTREZID entrez_mapping_status uniprot_entrez_candidates
#> 1  TP53        P04637     7157               uniprot                      7157
#> 2  EGFR        P00533     1956               uniprot                      1956
#>   symbol_entrez_candidates
#> 1                     7157
#> 2                     1956
```
