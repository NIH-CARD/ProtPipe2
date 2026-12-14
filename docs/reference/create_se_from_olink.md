# Create a SummarizedExperiment Object from Olink NPX Data

A wrapper function that processes a data frame of Olink NPX data,
optionally merges it with a sample condition/metadata file, and formats
the result into a SummarizedExperiment object for downstream analysis.

## Usage

``` r
create_se_from_olink(npx, condition = NULL, filter = TRUE)
```

## Arguments

- npx:

  A data frame containing Olink NPX data, typically from
  OlinkAnalyze::read_npx().

- condition:

  An optional data frame containing sample metadata. It is crucial that
  this file contains a column named 'SampleID' for merging.

- filter:

  A logical value indicating whether to exclude samples with an Olink QC
  warning. Defaults to TRUE. Measurements are not replaced with missing
  values; LOD and assay flags are stored in a separate detection assay
  for optional feature- and sample-level filtering.

## Value

A SummarizedExperiment object formatted for use with other package
functions.

## Examples

``` r
if (requireNamespace("OlinkAnalyze", quietly = TRUE)) {
  create_se_from_olink(OlinkAnalyze::npx_data1)
}
#> Excluded 3 Olink sample(s) with QC warnings.
#> `sample_metadata` not provided. Generating a basic version from column names.
#> class: SummarizedExperiment 
#> dim: 184 155 
#> metadata(3): creation_method processing_log detection_definition
#> assays(2): intensities detected
#> rownames: NULL
#> rowData names(4): Protein_Group Genes OlinkID LOD
#> colnames(155): A1 A10 ... CONTROL_SAMPLE_AS.1 CONTROL_SAMPLE_AS.2
#> colData names(1): base_condition
```
