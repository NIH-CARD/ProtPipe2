# Bundled sample metadata for the neuron differentiation example

A data frame containing the sample identifiers and ordered
differentiation day labels used with
`neuron_differentiation_intensities`.

## Usage

``` r
data(neuron_differentiation_metadata)
```

## Format

A data frame with 42 rows and 2 columns:

- `SampleID`:

  Sample names matching the intensity columns in
  `neuron_differentiation_intensities`.

- `differentiation_day`:

  An ordered factor with levels `day_0`, `day_3`, `day_7`, `day_10`,
  `day_14`, `day_21`, and `day_28`.

## Source

Laboratory-generated neuronal differentiation proteomics data described
by Reilly et al. (2023). Original example input:
`EXAMPLES/basic_example_data/iPSC.csv`.

## References

Reilly L, Lara E, Ramos D, Li Z, et al. (2023). A fully automated
FAIMS-DIA mass spectrometry-based proteomic pipeline. Cell Reports
Methods, 3(10), 100593.
[doi:10.1016/j.crmeth.2023.100593](https://doi.org/10.1016/j.crmeth.2023.100593)
.

## Examples

``` r
data(neuron_differentiation_metadata)
head(neuron_differentiation_metadata)
#>                     SampleID differentiation_day
#> 1 [1] Day0_1.raw.PG.Quantity               day_0
#> 2 [2] Day0_2.raw.PG.Quantity               day_0
#> 3 [3] Day0_3.raw.PG.Quantity               day_0
#> 4 [4] Day0_4.raw.PG.Quantity               day_0
#> 5 [5] Day0_5.raw.PG.Quantity               day_0
#> 6 [6] Day0_6.raw.PG.Quantity               day_0
```
