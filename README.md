# ProtPipe2

![](man/figures/graphical_abstract.png)

ProtPipe2 provides reproducible workflows for downstream proteomics analysis through the ProtPipe2 R package and a Shiny interface. The package supports data import into `SummarizedExperiment`, quality control, filtering, normalization, imputation, batch correction, dimensionality reduction, clustering, differential intensity analysis, pathway analysis, and abundance profiling. For a no-code interface, use our web application which you can launch from [here](https://nih-card.github.io/ProtPipe2/)

Olink and SomaScan importers preserve the reported NPX or RFU values and add a
logical `detected` assay based on the Olink plate-specific LOD and assay flags
or the SomaScan feature-specific buffer. Use `plot_detection_rates()` to choose
feature and sample thresholds, then apply them with
`filter_by_detection_rate()`. Features are filtered first, followed by samples;
no affinity-platform values are replaced or imputed by this operation.

## Quality control and statistical models

Use `filter_by_detection_rate()` to retain features and samples according to
their detected measurement rates while preserving the reported abundance assay.
QC includes protein-count, boxplot, and `plot_pg_intensity_density()` displays.
`plot_PCs()` accepts any available pair of principal components, for example
`pc_x = "PC3"` and `pc_y = "PC7"`.

For inference, use `do_t_test_binary()` or `do_limma_binary()` for two groups,
`do_anova()` for three or more groups, and `do_linear_model()` for a numeric
predictor with optional covariate adjustment. `do_comparison_continuous()`
remains available when a non-parametric Spearman association is preferred.
Use limma rather than the binary t-test when covariate adjustment is required.
Inspect batch–covariate associations with `diagnose_batch()` before correction.
Complete confounding cannot be resolved by statistical adjustment.

Pathway analysis uses UniProt-first Entrez mapping with gene-symbol support.
Ambiguous mappings are excluded from enrichment, not protein-level inference.
ORA uses unique tested mapped genes as its background and excludes significant
bidirectional genes from directional foregrounds. GSEA aggregates finite
effects per gene by the median. BH-adjusted P-values are the primary enrichment
significance measure; unavailable q-values remain missing.

Missingness assumptions affect differential and pathway results. Sample-wise
left-shift imputation is an optional method, not an automatic preprocessing
step; compare alternative methods where conclusions depend on imputed values.
When called, `impute_left_dist()` assumes unmarked assays are linear and
automatically applies `log2(x + 1)` with a message. Mark externally log2-scaled
inputs in the processing history before calling it.

Every preprocessing operation is recorded in `metadata(se)$processing_log`.
Use `export_protpipe_results()` to write the processed matrix, feature and
sample annotations, ordered processing report, and complete
`SummarizedExperiment` object as a reproducible analysis bundle.

## Example data provenance

The bundled neuronal differentiation intensity table, sample metadata and
example `SummarizedExperiment` originate from laboratory-generated proteomics
data described by Reilly et al. (2023), [Cell Reports Methods](https://doi.org/10.1016/j.crmeth.2023.100593).
The `ipsc_stem_cell_genes` list was curated by the ProtPipe team and previously
used in the original [ProtPipe workflow](https://doi.org/10.1093/gpbjnl/qzae083)
(Li et al., 2024). The gene list is distinct from the experimental dataset.

## Installation

```r
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak", repos = "https://cran.rstudio.com")
}
pak::pak("NIH-CARD/ProtPipe2", dependencies = TRUE)
library(ProtPipe2)
```

## Contact

For questions about ProtPipe2, contact [Ziyi Li](mailto:happyliziyi@gmail.com)
or [Jacob Epstein](mailto:jacobepstein02@gmail.com).

If the installation step fails on a Bioconductor dependency, install `BiocManager` and retry after installing the missing package:

```r
install.packages("BiocManager", repos = "https://cran.rstudio.com")
BiocManager::install("<missing-package>")
```

## Quick start with bundled example data

```r
library(ProtPipe2)
library(SummarizedExperiment)

# This example uses DIA mass spectrometry data.
se <- ProtPipe2::load_example_data("ms")

# 1. Inspect detection rates and quality control
se <- ProtPipe2::filter_proteins_by_percent(
  se, percent = 50, condition_name = "differentiation_day", mode = "any"
)
ProtPipe2::plot_pg_counts(se)
ProtPipe2::plot_pg_intensity_density(se)

# Calculate CV on observed linear-scale MS intensities before transformation.
ProtPipe2::plot_CVs(se, condition = "differentiation_day")

# Prepare the object for PCA, limma, and heatmaps
# Sample-wise left-shift assumes low-abundance missingness on the log scale.
# Do not automatically apply this assumption to Olink or SomaScan.
se_ready <- se |>
  ProtPipe2::median_normalize() |>
  ProtPipe2::log2_transform() |>
  ProtPipe2::impute_left_dist(seed = 123, method = "sample")

# 2. Plot PCA
ProtPipe2::plot_PCs(se_ready, condition = "differentiation_day")

# 3. Run limma differential expression (day 28 vs day 0)
de_day0_vs_day28 <- ProtPipe2::do_limma_binary(
  se_ready,
  condition = "differentiation_day",
  control_group = "Day0",
  treatment_group = "Day28"
)
ProtPipe2::plot_volcano(de_day0_vs_day28, label_col = "PG.Genes")

# 4. Plot a heatmap
ProtPipe2::plot_proteomics_heatmap(
  se_ready,
  protmeta_col = "PG.Genes",
  condition = "differentiation_day",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  title = "Stem cell markers across differentiation"
)

# 5. Export data and the full processing history for inspection or reuse
ProtPipe2::export_protpipe_results(se_ready, output_dir = tempdir())
```

### Example data and provenance

`load_example_data("ms")` is a small mass-spectrometry protein-intensity
matrix bundled with ProtPipe2, derived from the package's `iPSC.csv` example
file. It is supplied to demonstrate data import, QC, and downstream workflows.

`load_example_data("olink")` uses the `npx_data1` example NPX export supplied
by the optional **OlinkAnalyze** package, together with the matching sample
manifest bundled in ProtPipe2. It is intended to demonstrate Olink detection
handling and is not a clinical study dataset.

`load_example_data("somascan")` uses the `example_data` ADAT object supplied
by the optional **SomaDataIO** package. It is intended to demonstrate SomaScan
import and buffer-based detection handling. Install the relevant optional
package before selecting either affinity-platform example.
