# Bundled intensity table for the neuron differentiation example

A data frame of protein group annotations and sample intensities from
the bundled neuron differentiation example dataset.

## Usage

``` r
data(neuron_differentiation_intensities)
```

## Format

A data frame with protein metadata columns followed by one column per
sample intensity measurement.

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
data(neuron_differentiation_intensities)
dim(neuron_differentiation_intensities)
#> [1] 9119   44
```
