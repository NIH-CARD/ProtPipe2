# Load a Platform-specific ProtPipe2 Example

Loads a small mass-spectrometry example bundled with ProtPipe2, an Olink
NPX example supplied by OlinkAnalyze, or a SomaScan ADAT example
supplied by SomaDataIO. The examples demonstrate package behavior and
are not intended to support biological conclusions.

## Usage

``` r
load_example_data(platform = c("ms", "olink", "somascan"))
```

## Arguments

- platform:

  One of `"ms"`, `"olink"`, or `"somascan"`.

## Value

A ready-to-analyse `SummarizedExperiment`.

## Examples

``` r
se <- load_example_data("ms")
dim(se)
#> [1] 9119   42
```
