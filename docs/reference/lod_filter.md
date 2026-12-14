# Filter Assay Based on Limit of Detection (LOD)

Filters the assay data of a SummarizedExperiment by comparing
intensities against a specific Limit of Detection (LOD). The LOD values
can be sourced either from a metadata column (rowData) or a specific
reference sample (e.g., a Buffer column in the assay).

## Usage

``` r
lod_filter(se, lod_col = "Buffer")

# S4 method for class 'SummarizedExperiment'
lod_filter(se, lod_col = "Buffer")
```

## Arguments

- se:

  A `SummarizedExperiment` object.

- lod_col:

  A character string indicating where to find the LOD values. The
  function first searches `rowData(se)`, then searches the column names
  of the assay (e.g., a specific buffer sample). Defaults to "Buffer".

## Value

A `SummarizedExperiment` object where values below the defined LOD are
replaced with `NA`.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::rowData(se)$Buffer <- c(11, 19, 32)
lod_filter(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(2): Protein Buffer
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
