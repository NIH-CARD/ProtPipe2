# ProtPipe2: Multiplatform Downstream Proteomics Analysis

Reproducible workflows for downstream analysis of processed
mass-spectrometry, Olink NPX, and SomaScan ADAT proteomics data. All
exported analysis functions use `SummarizedExperiment` objects,
retaining platform-aware detection information and the ordered
processing history.

## Imported accessors

Package code calls the `SummarizedExperiment` accessors unqualified, so
they are imported here rather than repeated across the individual method
files. The same applies to the `stats`, `utils` and `dplyr` helpers used
throughout the package.

Note that `data.table` is deliberately *not* imported: doing so would
make the package "data.table aware" and change `[` semantics package
wide, so its functions are called with `data.table::` instead.

## See also

Useful links:

- <https://nih-card.github.io/ProtPipe2/>

- <https://github.com/nih-card/ProtPipe2>

- Report bugs at <https://github.com/nih-card/ProtPipe2/issues>

## Author

**Maintainer**: Ziyi Li <happyliziyi@gmail.com>

Authors:

- Ziyi Li <happyliziyi@gmail.com>

- Jacob Epstein <jacobepstein02@gmail.com>
