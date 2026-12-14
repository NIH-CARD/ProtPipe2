# ProtPipe2

![Version](https://img.shields.io/badge/version-0.99.0-blue)![License](https://img.shields.io/badge/license-MIT-green)![R](https://img.shields.io/badge/R-%3E%3D%204.6-blue)

## Overview

ProtPipe2 provides reproducible downstream proteomics analysis for
processed mass spectrometry, Olink NPX and SomaScan ADAT data through a
unified `SummarizedExperiment` workflow. It supports quality control,
preprocessing, statistical comparisons, pathway enrichment and
visualization, with an accompanying Shiny interface.

![](reference/figures/graphical_abstract.png)

## Installation

Requires R \>= 4.6.0. Install the development version from GitHub:

``` r

if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}
pak::pak("NIH-CARD/ProtPipe2")
```

For optional platform importers and analysis methods, see the package
dependencies:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("OlinkAnalyze", "SomaDataIO"))
```

ProtPipe2 is not yet released on Bioconductor.

## Quick start

``` r

library(ProtPipe2)
se <- load_example_data("ms")
se
plot_pg_counts(se)
```

## Documentation and workflows

- [Getting
  started](https://nih-card.github.io/ProtPipe2/articles/getting-started.html):
  a complete example analysis using bundled MS data.
- [Analysis
  overview](https://nih-card.github.io/ProtPipe2/articles/analysis-overview.html):
  platform-specific detection, missingness, statistical models and
  pathway interpretation.
- [Function
  reference](https://nih-card.github.io/ProtPipe2/reference/index.html):
  arguments, return values and examples.
- [Documentation website](https://nih-card.github.io/ProtPipe2/):
  tutorials and Shiny access information.

## Citation

For the original ProtPipe methodology, cite Li et al.,
[ProtPipe](https://doi.org/10.1093/gpbjnl/qzae083). A dedicated
ProtPipe2 manuscript citation will be added when available.

## License and support

MIT license. Report software issues through [GitHub
Issues](https://github.com/nih-card/ProtPipe2/issues).

Contact [Ziyi Li](mailto:happyliziyi@gmail.com) or [Jacob
Epstein](mailto:jacobepstein02@gmail.com).
