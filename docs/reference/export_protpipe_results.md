# Export a Reproducible ProtPipe2 Analysis Bundle

Writes the processed abundance matrix, feature annotations, sample
annotations, processing report, and complete `SummarizedExperiment`
object to a single directory. This makes an analysis performed in the
Shiny application inspectable and repeatable in a local R session.

## Usage

``` r
export_protpipe_results(object, output_dir = ".", prefix = "protpipe", overwrite = FALSE)
```

## Arguments

- object:

  A `SummarizedExperiment` created or processed by ProtPipe2.

- output_dir:

  Directory in which to create the export bundle. It must already exist.

- prefix:

  File-name prefix for the exported files.

- overwrite:

  Whether existing files with the selected prefix may be overwritten.

## Value

Invisibly, a named character vector of created file paths.

## Details

The primary abundance assay is exported without changing its values. In
particular, Olink NPX and SomaScan RFU values remain separate from the
logical `detected` assay used for platform-aware detection filtering.

## Examples

``` r
data("protpipe_example_se")
out_dir <- tempfile("protpipe-export-")
dir.create(out_dir)
tryCatch(export_protpipe_results(protpipe_example_se, output_dir = out_dir),
         finally = unlink(out_dir, recursive = TRUE))
#> Warning: No processing log found in metadata(object)$processing_log.
```
