# Create a SummarizedExperiment Object from SomaScan Data

Processes SomaScan data from an ADAT object and formats it as a
SummarizedExperiment. Reported RFU values are preserved.
Buffer-referenced detection is stored separately for quality control and
optional detection-rate filtering.

## Usage

``` r
create_se_from_soma(adat, condition = NULL, filter = FALSE)
```

## Arguments

- adat:

  A SomaScan ADAT object, typically loaded using the SomaDataIO package.

- condition:

  An optional data frame containing sample metadata. This is passed to
  the downstream create_protdata function for integration.

- filter:

  Retained for backward compatibility. Buffer-based detection is stored
  in a separate logical assay and the reported RFU values are preserved.
  Use
  [`filter_by_detection_rate()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_by_detection_rate.md)
  to apply user-defined feature and sample thresholds.

## Value

A SummarizedExperiment object formatted for use with other package
functions.

## Examples

``` r
if (requireNamespace("SomaDataIO", quietly = TRUE)) {
  create_se_from_soma(SomaDataIO::example_data)
}
#> class: SummarizedExperiment 
#> dim: 5284 170 
#> metadata(3): creation_method processing_log detection_definition
#> assays(2): intensities detected
#> rownames: NULL
#> rowData names(8): AptName TargetFullName ... Buffer Calibrator
#> colnames(170): X1 X2 ... X191 X192
#> colData names(34): PlateId PlateRunDate ... Sex base_condition
```
