# Analysis overview and scientific considerations

Olink and SomaScan importers preserve the reported NPX or RFU values and
add a logical `detected` assay based on the Olink plate-specific LOD and
assay flags or the SomaScan feature-specific buffer. Use
[`plot_detection_rates()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_detection_rates.md)
to choose feature and sample thresholds, then apply them with
[`filter_by_detection_rate()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_by_detection_rate.md).
Features are filtered first, followed by samples; no affinity-platform
values are replaced or imputed by this operation.

## Quality control and statistical models

Use
[`filter_by_detection_rate()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_by_detection_rate.md)
to retain features and samples according to their detected measurement
rates while preserving the reported abundance assay. QC includes
protein-count, boxplot, and
[`plot_pg_intensity_density()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_pg_intensity_density.md)
displays.
[`plot_PCs()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_PCs.md)
accepts any available pair of principal components, for example
`pc_x = "PC3"` and `pc_y = "PC7"`.

For inference, use
[`do_t_test_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_t_test_binary.md)
or
[`do_limma_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_limma_binary.md)
for two groups,
[`do_anova()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_anova.md)
for three or more groups, and
[`do_linear_model()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_linear_model.md)
for a numeric predictor with optional covariate adjustment.
[`do_comparison_continuous()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_comparison_continuous.md)
remains available when a non-parametric Spearman association is
preferred. Use limma rather than the binary t-test when covariate
adjustment is required. Inspect batch–covariate associations with
[`diagnose_batch()`](https://nih-card.github.io/ProtPipe2/docs/reference/diagnose_batch.md)
before correction. Complete confounding cannot be resolved by
statistical adjustment.

Pathway analysis uses UniProt-first Entrez mapping with gene-symbol
support. Ambiguous mappings are excluded from enrichment, not
protein-level inference. ORA uses unique tested mapped genes as its
background and excludes significant bidirectional genes from directional
foregrounds. GSEA aggregates finite effects per gene by the median.
BH-adjusted P-values are the primary enrichment significance measure;
unavailable q-values remain missing.

Missingness assumptions affect differential and pathway results.
Sample-wise left-shift imputation is an optional method, not an
automatic preprocessing step; compare alternative methods where
conclusions depend on imputed values. When called,
[`impute_left_dist()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_left_dist.md)
assumes unmarked assays are linear and automatically applies
`log2(x + 1)` with a message. Mark externally log2-scaled inputs in the
processing history before calling it.

Every preprocessing operation is recorded in
`metadata(se)$processing_log`. Use
[`export_protpipe_results()`](https://nih-card.github.io/ProtPipe2/docs/reference/export_protpipe_results.md)
to write the processed matrix, feature and sample annotations, ordered
processing report, and complete `SummarizedExperiment` object as a
reproducible analysis bundle.

## Example data provenance

The bundled neuronal differentiation intensity table, sample metadata
and example `SummarizedExperiment` originate from laboratory-generated
proteomics data described by Reilly et al. (2023), [Cell Reports
Methods](https://doi.org/10.1016/j.crmeth.2023.100593). The
`ipsc_stem_cell_genes` list was curated by the ProtPipe team and
previously used in the original [ProtPipe
workflow](https://doi.org/10.1093/gpbjnl/qzae083) (Li et al., 2024). The
gene list is distinct from the experimental dataset.

### Example data and provenance

`load_example_data("ms")` is a small mass-spectrometry protein-intensity
matrix bundled with ProtPipe2, derived from the package’s `iPSC.csv`
example file. It is supplied to demonstrate data import, QC, and
downstream workflows.

`load_example_data("olink")` uses the `npx_data1` example NPX export
supplied by the optional **OlinkAnalyze** package, together with the
matching sample manifest bundled in ProtPipe2. It is intended to
demonstrate Olink detection handling and is not a clinical study
dataset.

`load_example_data("somascan")` uses the `example_data` ADAT object
supplied by the optional **SomaDataIO** package. It is intended to
demonstrate SomaScan import and buffer-based detection handling. Install
the relevant optional package before selecting either affinity-platform
example.
