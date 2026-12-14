# Bundled iPSC stem cell marker genes

A data frame of stem cell marker genes used in the README heatmap
example.

## Usage

``` r
data(ipsc_stem_cell_genes)
```

## Format

A data frame with one column, `Gene`.

## Source

Gene list curated by the ProtPipe team and previously used in the
original ProtPipe workflow. Original example input:
`EXAMPLES/basic_example_data/stem_cell_gene.csv`.

## References

Li Z, Weller CA, Shah S, et al. (2024). ProtPipe: A Multifunctional Data
Analysis Pipeline for Proteomics and Peptidomics. Genomics, Proteomics &
Bioinformatics, 22(6), qzae083.
[doi:10.1093/gpbjnl/qzae083](https://doi.org/10.1093/gpbjnl/qzae083) .

## Examples

``` r
data(ipsc_stem_cell_genes)
head(ipsc_stem_cell_genes)
#>       Gene
#> 1   POU5F1
#> 2    NANOG
#> 3    LIN28
#> 4   SSEA-4
#> 5 TRA-1-60
#> 6    ZFP42
```
