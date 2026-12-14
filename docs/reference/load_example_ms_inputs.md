# Load Example Mass-spectrometry Input Tables

Returns a required protein-intensity table and an optional
sample-metadata table. It demonstrates generic mass-spectrometry input
and automatic condition generation from names with replicate suffixes
such as `Condition_1`.

## Usage

``` r
load_example_ms_inputs()
```

## Value

A list with `intensities` and `sample_metadata` data frames.

## Examples

``` r
inputs <- load_example_ms_inputs()
names(inputs)
#> [1] "intensities"     "sample_metadata"
```
