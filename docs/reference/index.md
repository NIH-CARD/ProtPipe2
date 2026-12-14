# Package index

## All functions

- [`add_entrez()`](https://nih-card.github.io/ProtPipe2/docs/reference/add_entrez.md)
  : Add Entrez Gene IDs to a Data Frame

- [`apply_min_intensity()`](https://nih-card.github.io/ProtPipe2/docs/reference/apply_min_intensity.md)
  : Apply Limit of Detection Threshold

- [`batch_correct()`](https://nih-card.github.io/ProtPipe2/docs/reference/batch_correct.md)
  : Correct for Batch Effects

- [`compare_batch_pca()`](https://nih-card.github.io/ProtPipe2/docs/reference/compare_batch_pca.md)
  : Compare PCA Before and After Batch Correction

- [`compare_protein()`](https://nih-card.github.io/ProtPipe2/docs/reference/compare_protein.md)
  : Creates a ggplot bar chart comparing the intensity of a single
  protein either across all samples or grouped by a condition.

- [`convert_numeric_cols()`](https://nih-card.github.io/ProtPipe2/docs/reference/convert_numeric_cols.md)
  : Safely Convert Character Columns to Numeric Type

- [`create_se()`](https://nih-card.github.io/ProtPipe2/docs/reference/create_se.md)
  : Create a SummarizedExperiment from Proteomics Data

- [`create_se_from_olink()`](https://nih-card.github.io/ProtPipe2/docs/reference/create_se_from_olink.md)
  : Create a SummarizedExperiment Object from Olink NPX Data

- [`create_se_from_soma()`](https://nih-card.github.io/ProtPipe2/docs/reference/create_se_from_soma.md)
  : Create a SummarizedExperiment Object from SomaScan Data

- [`detect_proteomics_platform()`](https://nih-card.github.io/ProtPipe2/docs/reference/detect_proteomics_platform.md)
  : Detect the Proteomics Platform for an Input File

- [`diagnose_batch()`](https://nih-card.github.io/ProtPipe2/docs/reference/diagnose_batch.md)
  : Diagnose Batch and Covariate Associations Before Correction

- [`do_anova()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_anova.md)
  : Perform ANOVA-style differential expression across multiple groups

- [`do_comparison_continuous()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_comparison_continuous.md)
  : Calculate per-protein Spearman correlations

- [`do_limma_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_limma_binary.md)
  : Perform limma differential expression on a SummarizedExperiment

- [`do_linear_model()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_linear_model.md)
  : Fit Covariate-adjusted Per-protein Linear Models

- [`do_t_test_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_t_test_binary.md)
  : Perform t-test differential expression on a SummarizedExperiment

- [`enrich_go()`](https://nih-card.github.io/ProtPipe2/docs/reference/enrich_go.md)
  : Perform Gene Ontology (GO) Over-Representation Analysis (ORA)

- [`enrich_kegg()`](https://nih-card.github.io/ProtPipe2/docs/reference/enrich_kegg.md)
  : Perform KEGG Over-Representation Analysis (ORA)

- [`enrich_pathways()`](https://nih-card.github.io/ProtPipe2/docs/reference/enrich_pathways.md)
  : Perform Comprehensive GO and KEGG Pathway Enrichment Analysis

- [`enrich_terms()`](https://nih-card.github.io/ProtPipe2/docs/reference/enrich_terms.md)
  : Run Over-Representation Analysis for Custom Gene Sets

- [`exclude_samples()`](https://nih-card.github.io/ProtPipe2/docs/reference/exclude_samples.md)
  : Exclude Selected Samples

- [`export_protpipe_results()`](https://nih-card.github.io/ProtPipe2/docs/reference/export_protpipe_results.md)
  : Export a Reproducible ProtPipe2 Analysis Bundle

- [`filter_by_detection_rate()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_by_detection_rate.md)
  : Filter Features and Samples by Detection Rate

- [`filter_outlier_samples()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_outlier_samples.md)
  : Filter Outlier Samples Based on Protein Counts

- [`filter_overlap()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_overlap.md)
  :

  Retain proteins present in a specified group of a
  `SummarizedExperiment` object

- [`filter_proteins_by_percent()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_proteins_by_percent.md)
  : Filter Proteins by Percentage of Valid Values

- [`filter_unique_proteins()`](https://nih-card.github.io/ProtPipe2/docs/reference/filter_unique_proteins.md)
  : Removes duplicate analytes

- [`generate_preprocessing_report()`](https://nih-card.github.io/ProtPipe2/docs/reference/generate_preprocessing_report.md)
  : Generate Markdown Report of Preprocessing Steps

- [`get_CVs()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_CVs.md)
  : Calculate Coefficient of Variation (CV) for Protein Groups

- [`get_PCs()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_PCs.md)
  : Calculate Principal Components Analysis (PCA)

- [`get_detection_rates()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_detection_rates.md)
  : Calculate Feature- and Sample-Level Detection Rates

- [`get_pg_counts()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_pg_counts.md)
  : Get Protein Group Counts Per Sample

- [`get_sample_correlation()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_sample_correlation.md)
  : Calculate Pairwise Sample Correlations

- [`get_umap()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_umap.md)
  : Calculate UMAP Dimensionality Reduction

- [`gse_go()`](https://nih-card.github.io/ProtPipe2/docs/reference/gse_go.md)
  : Perform Gene Ontology (GO) Gene Set Enrichment Analysis (GSEA)

- [`gse_kegg()`](https://nih-card.github.io/ProtPipe2/docs/reference/gse_kegg.md)
  : Perform KEGG Gene Set Enrichment Analysis (GSEA)

- [`gse_terms()`](https://nih-card.github.io/ProtPipe2/docs/reference/gse_terms.md)
  : Run GSEA for Custom Gene Sets

- [`has_step()`](https://nih-card.github.io/ProtPipe2/docs/reference/has_step.md)
  : Check if a Processing Step has been Applied

- [`impute()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute.md)
  : Objects already recorded as log2 scaled in their processing history
  are returned unchanged. Negative or infinite values are not permitted
  when transforming linear-scale intensities. Impute Missing Values with
  a Constant

- [`impute_knn()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_knn.md)
  : Impute Missing Values with K Nearest Neighbors

- [`impute_left_dist()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_left_dist.md)
  : Impute from a Down-Shifted Normal Distribution

- [`impute_mean()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_mean.md)
  [`impute_median()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_mean.md)
  : Impute Missing Values with Feature Summaries

- [`impute_min()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_min.md)
  : Impute Missing Values with the Row Minimum

- [`impute_random_forest()`](https://nih-card.github.io/ProtPipe2/docs/reference/impute_random_forest.md)
  : Impute Missing Values with Random Forests

- [`ipsc_stem_cell_genes`](https://nih-card.github.io/ProtPipe2/docs/reference/ipsc_stem_cell_genes.md)
  : Bundled iPSC stem cell marker genes

- [`load_example_data()`](https://nih-card.github.io/ProtPipe2/docs/reference/load_example_data.md)
  : Load a Platform-specific ProtPipe2 Example

- [`load_example_ms_inputs()`](https://nih-card.github.io/ProtPipe2/docs/reference/load_example_ms_inputs.md)
  : Load Example Mass-spectrometry Input Tables

- [`lod_filter()`](https://nih-card.github.io/ProtPipe2/docs/reference/lod_filter.md)
  : Filter Assay Based on Limit of Detection (LOD)

- [`log2_transform()`](https://nih-card.github.io/ProtPipe2/docs/reference/log2_transform.md)
  : Log2 Transformation of Protein Intensity Values

- [`mean_normalize()`](https://nih-card.github.io/ProtPipe2/docs/reference/mean_normalize.md)
  : Mean Normalization of Proteomics Data

- [`median_normalize()`](https://nih-card.github.io/ProtPipe2/docs/reference/median_normalize.md)
  : Median Normalization of Proteomics Data

- [`neuron_differentiation_intensities`](https://nih-card.github.io/ProtPipe2/docs/reference/neuron_differentiation_intensities.md)
  : Bundled intensity table for the neuron differentiation example

- [`neuron_differentiation_metadata`](https://nih-card.github.io/ProtPipe2/docs/reference/neuron_differentiation_metadata.md)
  : Bundled sample metadata for the neuron differentiation example

- [`olink_all_output()`](https://nih-card.github.io/ProtPipe2/docs/reference/olink_all_output.md)
  : Format Olink NPX Data into Data and Condition Tables

- [`platform_qc_description()`](https://nih-card.github.io/ProtPipe2/docs/reference/platform_qc_description.md)
  : Describe Platform-Aware Quality Control

- [`plot_CVs()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_CVs.md)
  : Plot Coefficient of Variation (CV) Distributions

- [`plot_PCs()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_PCs.md)
  : Plot Principal Component Analysis Results

- [`plot_correlation_heatmap()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_correlation_heatmap.md)
  : Plot a Sample Correlation Heatmap

- [`plot_correlation_volcano()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_correlation_volcano.md)
  : Plot a Volcano Plot for Correlation Results

- [`plot_detection_rates()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_detection_rates.md)
  : Plot Feature- and Sample-Level Detection Rates

- [`plot_hierarchical_cluster()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_hierarchical_cluster.md)
  : Plot a Hierarchical Clustering Dendrogram of Samples

- [`plot_imputation_distribution()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_imputation_distribution.md)
  : Compare Imputed and Observed Abundance Distributions

- [`plot_pg_counts()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_pg_counts.md)
  : Plot Protein Group Counts

- [`plot_pg_intensities()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_pg_intensities.md)
  : Plot Sample-wise Protein Intensity Boxplots

- [`plot_pg_intensity_density()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_pg_intensity_density.md)
  : Plot Sample-wise Protein Intensity Densities

- [`plot_proteomics_heatmap()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_proteomics_heatmap.md)
  : Plot a Proteomics Heatmap

- [`plot_umap()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_umap.md)
  : Plot UMAP Dimensionality Reduction Results

- [`plot_volcano()`](https://nih-card.github.io/ProtPipe2/docs/reference/plot_volcano.md)
  : Plot a Volcano Plot for Differential Expression Results

- [`protpipe_example_se`](https://nih-card.github.io/ProtPipe2/docs/reference/protpipe_example_se.md)
  : Example SummarizedExperiment for ProtPipe workflows

- [`read_ontology()`](https://nih-card.github.io/ProtPipe2/docs/reference/read_ontology.md)
  : Read a Custom Ontology File

- [`soma_all_output()`](https://nih-card.github.io/ProtPipe2/docs/reference/soma_all_output.md)
  : format soma adat into data and condition dataframes

- [`z_score()`](https://nih-card.github.io/ProtPipe2/docs/reference/z_score.md)
  : Z-Score Normalization for Proteins Across Samples
