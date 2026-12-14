# Changelog

## ProtPipe2 0.99.0

- Initial Bioconductor submission of the multiplatform downstream
  proteomics workflow.
- Supports processed mass-spectrometry, Olink NPX and SomaScan ADAT
  inputs.
- Provides platform-aware detection filtering, missingness tracking,
  preprocessing, covariate-adjusted differential analysis and gene-level
  pathway interpretation.
- Left-shift imputation automatically transforms unmarked linear-scale
  assays using log2(x + 1), with a message, and preserves recorded log2
  scales.
- Includes example datasets, a getting-started vignette and automated
  tests.
