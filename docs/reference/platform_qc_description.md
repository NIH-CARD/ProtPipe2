# Describe Platform-Aware Quality Control

Returns the quality-control and detection definition used by ProtPipe2
for a supported proteomics platform. This is useful when writing
analysis reports or providing the same guidance as the Shiny
application.

## Usage

``` r
platform_qc_description(platform)
```

## Arguments

- platform:

  One of `"Olink"`, `"SomaScan"`, or `"Standard Matrix"`.

## Value

A single character string.

## Examples

``` r
platform_qc_description("Olink")
#> [1] "Olink QC: samples with vendor QC warnings are excluded during import; detection requires NPX at or above the assay- and plate-specific LOD without an assay-level QC flag. Reported NPX values are preserved."
```
