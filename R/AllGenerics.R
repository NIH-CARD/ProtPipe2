## Quality Control ############################################################

#' Get Protein Group Counts Per Sample
#'
#' @description
#' Calculates the number of non-missing protein groups (or features) for each
#' sample in a `SummarizedExperiment` object.
#'
#' @param object A \code{SummarizedExperiment} object.
#'
#' @return A data frame with two columns: `Sample` (the sample names) and `Protein_Groups`
#'   (the count of non-NA proteins for that sample).
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' get_pg_counts(se)
setGeneric("get_pg_counts", function(object) standardGeneric("get_pg_counts"))

#' Plot Protein Group Counts
#'
#' @description
#' Generates a bar plot showing the number of identified protein groups per sample.
#' The plot can either show counts for each individual sample, or show the
#' summarized mean and standard deviation for samples grouped by a condition.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param condition Optional. A character string specifying a column name in the
#'   `colData` slot. If provided, samples will be grouped by this variable and
#'   the plot will show the mean and standard deviation of counts per group.
#'   If `NULL` (the default), each sample is plotted individually.
#' @param flagged_samples Optional character vector of sample names to highlight
#'   when plotting individual samples.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' plot_pg_counts(se)
setGeneric(
  "plot_pg_counts",
  function(object, condition = NULL, flagged_samples = NULL) {
    standardGeneric("plot_pg_counts")
  }
)

#' Plot Sample-wise Protein Intensity Boxplots
#'
#' @description
#' Generates one boxplot per sample to compare protein-intensity distributions
#' and medians. A dashed horizontal line marks the overall median intensity.
#' This quality-control plot can reveal distribution shifts that may warrant
#' normalization or investigation of outlier samples.
#'
#' @param object A \code{SummarizedExperiment} object.
#'
#' @return A `ggplot` object showing an intensity boxplot for each sample. Linear-scale
#'   assays are displayed on a log10 axis without changing the stored values;
#'   assays already marked as log2 are displayed on their existing scale.
#'
#' @export
#'
#' @examples
#' # Create sample data
#' raw_data <- data.frame(
#'   Gene = c("GENEA", "GENEB", "GENEC", "GENED"),
#'   SampleA = c(100, 200, 150, 120),
#'   SampleB = c(110, 210, 160, 130), # Slightly higher than A
#'   SampleC = c(250, 500, 400, 300)   # Higher median and spread
#' )
#' se <- create_se(raw_data)
#'
#' # Generate the sample intensity boxplots
#' p <- plot_pg_intensities(se)
#' if (interactive()) {
#'   print(p)
#' }
#'
setGeneric(
  "plot_pg_intensities",
  function(object) {
    standardGeneric("plot_pg_intensities")
  }
)

#' Plot Sample-wise Protein Intensity Densities
#'
#' @description
#' Draws a density curve for each sample's finite protein intensities. The
#' display scale follows `plot_pg_intensities()`: linear assays are shown on a
#' log10 scale without altering the stored abundance matrix, while log2 assays
#' remain on their existing scale.
#'
#' @param object A `SummarizedExperiment` object.
#' @return A `ggplot` object.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' plot_pg_intensity_density(se)
setGeneric("plot_pg_intensity_density", function(object) {
  standardGeneric("plot_pg_intensity_density")
})

#' Calculate Coefficient of Variation (CV) for Protein Groups
#'
#' @description
#' Calculates the coefficient of variation (CV) for each protein, grouped by an
#' experimental condition. The CV is a standardized measure of dispersion,
#' calculated as the standard deviation divided by the mean, and is often used
#' to assess the reproducibility of replicates within a condition group.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param condition A character string specifying the column name in the
#'   `colData` slot which defines the replicate groups.
#' @param min_samples The minimum number of replicates in a group required to
#'   calculate CVs per protein, using finite observed values. Must be an integer
#'   of at least 2. Insufficient observations yield NA. Defaults to 2.
#'
#' @details Use nonnegative linear-scale MS intensities before log2 transformation
#'   and imputation. CV is 100 times sample SD divided by the arithmetic mean.
#'   A zero mean or insufficient observations yields NA. Recorded imputed
#'   entries are excluded using the original missingness mask. Objects marked
#'   as log2-transformed are rejected; externally transformed data must not be
#'   supplied. SD/mean on log2 intensities is not an abundance CV.
#'   Technical replicate CV reflects precision; biological replicate CV also
#'   includes biological variation. NPX and other log-scale assays are unsuitable.
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2"), A_1 = c(10, 20),
#'                   A_2 = c(12, NA_real_))
#' se <- create_se(dat, intensity_cols = 2:3)
#' get_CVs(se, "base_condition")
#' @return A data frame in long format with columns for `Protein`, `CV`
#'   (in percent), and `Condition`.
#'
#' @export
#'
setGeneric("get_CVs", function(object, condition, min_samples = 2) standardGeneric("get_CVs"))

#' Plot Coefficient of Variation (CV) Distributions
#'
#' @description
#' Generates a violin or jitter plot to visualize the distribution of protein
#' CVs for each experimental condition. This plot is useful for comparing the
#' reproducibility and technical variance across different sample groups.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param condition A character string specifying the column name in the
#'   `colData` slot which defines the replicate groups.
#' @param plot_type The type of plot to generate. Must be either `"violin"`
#'   (the default, which also includes a narrow boxplot) or `"jitter"`.
#' @param min_samples The minimum number of replicates required within a group.
#'   Insufficient observations per protein yield NA and are not plotted. Defaults to 2.
#'
#' @details Uses the linear-scale CV definition in [get_CVs()]. If no valid
#'   CVs exist, returns an empty plot with an explanatory subtitle.
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2"), A_1 = c(10, 20),
#'                   A_2 = c(12, 24))
#' se <- create_se(dat, intensity_cols = 2:3)
#' plot_CVs(se, "base_condition", plot_type = "jitter")
#' @return A `ggplot` object.
#' @export
setGeneric("plot_CVs",
           function(object, condition, plot_type = "violin", min_samples = 2) {
             standardGeneric("plot_CVs")
           }
)

#' Calculate Pairwise Sample Correlations
#'
#' @description
#' Computes a pairwise correlation matrix for all samples based on their protein
#' intensity profiles. The result is returned in a long "tidy" format data table.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param method The correlation method to use. Can be one of `"spearman"` (the
#'   default), `"pearson"`, or `"kendall"`.
#' @param num_features Optional. The number of most variable proteins to use for
#'   the correlation calculation. If `NULL` (the default), all proteins are
#'   used.
#'
#' @return A `data.table` with three columns: `SampleA`, `SampleB`, and a third
#'   column named for the method used (e.g., `Spearman`), containing the
#'   pairwise correlation coefficients.
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' get_sample_correlation(se)
setGeneric(
  "get_sample_correlation",
  function(object, method = "spearman", num_features = NULL) {
    standardGeneric("get_sample_correlation")
  }
)

#' Plot a Sample Correlation Heatmap
#'
#' @description
#' Creates a heatmap of pairwise sample correlations, calculated via the Spearman
#' method. The function includes a "smart sorting" feature to correctly order
#' axes based on numeric parts of labels (e.g., "Day1", "Day2", "Day10").
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param order_by Optional. A character string specifying a column in the
#'   condition slot by which to order the samples on the heatmap axes. If the
#'   column contains numeric parts, a natural sort is applied.
#' @param label_by Optional. A character string specifying a column in the
#'   condition slot to use for relabeling the heatmap axes.
#' @param num_features Optional. The number of most variable proteins to use for
#'   the correlation calculation. If `NULL` (the default), all proteins are
#'   used.
#'
#' @return A `ggplot` object representing the heatmap.
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' plot_correlation_heatmap(se)
setGeneric("plot_correlation_heatmap",
           function(object, order_by = NULL, label_by = NULL, num_features = NULL) {
             standardGeneric("plot_correlation_heatmap")
           }
)

## preprocessing ############################################################

#' Filter Assay Based on Limit of Detection (LOD)
#'
#' Filters the assay data of a SummarizedExperiment by comparing intensities
#' against a specific Limit of Detection (LOD). The LOD values can be sourced
#' either from a metadata column (rowData) or a specific reference sample
#' (e.g., a Buffer column in the assay).
#'
#' @param se A \code{SummarizedExperiment} object.
#' @param lod_col A character string indicating where to find the LOD values.
#'   The function first searches \code{rowData(se)}, then searches the
#'   column names of the assay (e.g., a specific buffer sample).
#'   Defaults to "Buffer".
#'
#' @return A \code{SummarizedExperiment} object where values below the
#'   defined LOD are replaced with \code{NA}.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::rowData(se)$Buffer <- c(11, 19, 32)
#' lod_filter(se)
setGeneric("lod_filter", function(se, lod_col = "Buffer") {
  standardGeneric("lod_filter")
})

#' Apply Limit of Detection Threshold
#'
#' Filters assay data by converting values below a specified Limit of Detection
#' (LOD) to \code{NA}.
#'
#' @param object A \code{SummarizedExperiment} object containing a single
#'   proteomics assay.
#' @param lod A single numeric value representing the Limit of Detection.
#'   Intensities below this value will be replaced with \code{NA}.
#'
#' @return The original \code{object} with the assay matrix updated to contain
#'   \code{NA} values where intensities were below the \code{lod}.
#'
#' @export
#'
#' @examples
#' # Create a mock SummarizedExperiment
#' counts <- matrix(c(10, 5, 2, 8, 1, 15), nrow = 3, ncol = 2)
#' se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = counts))
#'
#' # Apply LOD of 6
#' se_filtered <- apply_min_intensity(se, lod = 6)


setGeneric("apply_min_intensity", function(object, lod) {
  standardGeneric("apply_min_intensity")
})

#' @title Filter Proteins by Percentage of Valid Values
#'
#' @description
#' A generic function to filter proteins (rows) from a proteomics data object
#' based on the percentage of samples where they have valid observations.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param percent The minimum percentage (from 0 to 100) of samples in which a
#'   protein must have a finite value to be retained.
#' @param condition_name Optional column name in colData defining groups.
#' @param mode Filtering strategy: global (all samples pooled), any (at least
#'   one group meets the threshold), or all (every group meets the threshold).
#'   Group-wise modes require condition_name. For differential expression,
#'   any retains condition-specific proteins. Missingness alone does not establish
#'   differential abundance.
#' @details A threshold of zero retains all rows, including entirely missing rows.
#'
#' @return A modified object of the same class with proteins filtered.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, NA_real_, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' filter_proteins_by_percent(se, percent = 50, condition_name = "base_condition", mode = "any")

setGeneric("filter_proteins_by_percent",
           def = function(object, percent, condition_name = NULL, mode = "global") {
             standardGeneric("filter_proteins_by_percent")
           }
)

#' Removes duplicate analytes
#'
#' Given a prot_meta column name, it will remove rows so that each value in the column is unique.
#' For each row the analyte with 1) the lowest missing values and 2) the greatest median intensity will be kept.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param col a column name of the rowData slot
#'
#' @return A \code{SummarizedExperiment} object.
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' filter_unique_proteins(se, col = "Protein")

setGeneric("filter_unique_proteins", function(object, col = NULL) standardGeneric("filter_unique_proteins"))

#' Filter Outlier Samples Based on Protein Counts
#'
#' @description
#' This function identifies and removes entire samples that are considered outliers
#' based on the total number of non-missing proteins identified within them.
#'
#' The method calculates the mean and standard deviation of protein counts across
#' all samples. A sample is flagged as an outlier if its total protein count
#' falls outside the range defined by a specified number of standard deviations
#' (`sds`) from the mean.
#'
#' @param object A \code{SummarizedExperiment} object.
#' @param sds The number of standard deviations from the mean protein count to use
#'   as the outlier threshold. Defaults to 3.
#'
#' @return A \code{SummarizedExperiment} object with the outlier samples removed.
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' filter_outlier_samples(se)

setGeneric("filter_outlier_samples", function(object, sds = 3) standardGeneric("filter_outlier_samples"), signature = "object")

#' Retain proteins present in a specified group of a \code{SummarizedExperiment} object
#'
#' Filters the object to retain only proteins that are present (finite, non-missing)
#' in at least one sample within each unique group of the specified condition.
#'
#' @param object A \code{SummarizedExperiment} object
#' @param condition_name A character string specifying the column name in the
#' `colData` slot to group samples by.
#'
#' @return A new, modified \code{SummarizedExperiment} object containing only the overlapping proteins.
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' filter_overlap(se, "base_condition")

setGeneric("filter_overlap",
           def = function(object, condition_name) {
             standardGeneric("filter_overlap")
           }
)

#' Z-Score Normalization for Proteins Across Samples
#'
#' @description
#' This method performs a Z-score transformation on a protein-wise (row-wise)
#' basis. For each protein, it calculates the mean and standard deviation of its
#' abundance across all samples and then scales the values accordingly.
#'
#' This is a standard transformation for visualizing expression patterns in a
#' heatmap, as it highlights the relative change of each protein across samples,
#' independent of its absolute abundance.
#'
#' @param object A \code{SummarizedExperiment} object
#'
#' @return object A \code{SummarizedExperiment} object where the abundance values in the `assay` slot
#'   have been replaced by their row-wise Z-scores.
#'
#' @export
#'
#' @seealso [base::scale()]
#'
#' @examples
#' # Create sample data with proteins as rows and samples as columns
#' df <- data.frame(
#'   Protein = c("Protein1", "Protein2", "Protein3"),
#'   SampleA = c(100, 250, 50),
#'   SampleB = c(120, 200, 100),
#'   SampleC = c(110, 225, 75)
#' )
#'
#' sample_info <- data.frame(
#'   SampleID = c("SampleA", "SampleB", "SampleC"),
#'   group = c("Control", "Treatment", "Control")
#' )
#'
#' se <- create_se(df, sample_metadata = sample_info)
#'
#' # Check the means of each protein (row) before scaling
#' rowMeans(SummarizedExperiment::assay(se))
#'
#' # Apply the scaling method
#' scaled_se <- z_score(se)
#'
#' # The new data has row means near zero and row standard deviations of one
#' print(SummarizedExperiment::assay(scaled_se))
#' cat("Row means after scaling:\n")
#' print(rowMeans(SummarizedExperiment::assay(scaled_se)))
#' cat("\nRow standard deviations after scaling:\n")
#' print(apply(SummarizedExperiment::assay(scaled_se), 1, sd))
#'
setGeneric("z_score", function(object) standardGeneric("z_score"))

#' Median Normalization of Proteomics Data
#'
#' @description
#' Performs median normalization on the quantitative data within a
#' `SummarizedExperiment`
#' object. This method corrects for systematic, sample-specific biases (e.g.,
#' differences in sample loading or instrument sensitivity) to make the samples
#' more comparable.
#'
#' The function calculates the median intensity for each sample (column) and the
#' median of those medians (the "global median"). On a linear scale, each sample
#' is adjusted multiplicatively to the global median. For an object already
#' marked as log2 transformed, samples are centered additively instead.
#'
#' @details
#' The scale-aware adjustment preserves the input abundance scale.
#'
#' @param object A \code{SummarizedExperiment} object
#'
#' @return A \code{SummarizedExperiment} object with the abundance data in the `assay` slot
#'   normalized by the median-centering method.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' median_normalize(se)

setGeneric("median_normalize", function(object) standardGeneric("median_normalize"))

#' Mean Normalization of Proteomics Data
#'
#' @description
#' Corrects for sample-specific biases by scaling each sample (column) to have
#' the same mean abundance.
#'
#' This method aligns each sample mean to a global mean. It uses multiplicative
#' scaling for linear intensities and additive centering for data already marked
#' as log2 transformed.
#'
#' @details
#' The scale-aware adjustment preserves the input abundance scale.
#'
#' @param object A \code{SummarizedExperiment} object
#'
#' @return A \code{SummarizedExperiment} object with its data normalized by the mean-centering
#'   method.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' mean_normalize(se)

setGeneric("mean_normalize", function(object) standardGeneric("mean_normalize"))

#' Log2 Transformation of Protein Intensity Values
#'
#' @description
#' Applies a base-2 logarithmic transformation to protein
#' intensity values using a pseudocount of 1.
#'
#' @details
#' Each intensity value x is transformed as \code{log2(x + 1)}.
#' The pseudocount prevents undefined logarithms for zero
#' intensities. Zero values are transformed to zero, and
#' missing values (NA) remain unchanged.
#'
#' This method is intended for non-negative intensity values
#' on the original linear scale.
#'
#' @param object A \code{SummarizedExperiment} object
#'   containing protein intensity values on the linear scale.
#'
#' @return A \code{SummarizedExperiment} object containing
#'   log2-transformed intensity values and updated processing
#'   history.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' log2_transform(se)

setGeneric("log2_transform", function(object) standardGeneric("log2_transform"))
#' Objects already recorded as log2 scaled in their processing
#' history are returned unchanged. Negative or infinite values
#' are not permitted when transforming linear-scale intensities.
#' Impute Missing Values with a Constant
#'
#' @description
#' Replaces all missing values (`NA` and `NaN`) in the numeric columns of the
#' data with a single, user-specified constant.
#'
#' @param object A \code{SummarizedExperiment} object containing data with missing values.
#' @param value The numeric constant to use for replacing `NA` and `NaN` values.
#'
#' @return A \code{SummarizedExperiment} object with missing values imputed.
#'
#' @export
#' @examples
#' # Create a sample data frame with metadata and a missing numeric value
#' raw_data <- data.frame(
#'   Protein.ID = c("P02768", "P01023", "P60709"),
#'   Gene.Name = c("ALB", "A2M", "ACTB"),
#'   Sample_A = c(1.2e6, 2.3e6, NA),
#'   Sample_B = c(1.4e6, 2.6e6, 4.8e6)
#' )
#'
#' # Create a SummarizedExperiment object
#' se <- create_se(raw_data)
#'
#' # Impute the NA with 0
#' imputed_obj <- impute(se, value = 0)
#'
#' # View the imputed assay data
#' print(SummarizedExperiment::assay(imputed_obj))
#'
setGeneric("impute", function(object, value) standardGeneric("impute"))

#' Impute Missing Values with the Row Minimum
#'
#' @description
#' Performs row-wise minimum imputation. For each protein (row), it replaces
#' missing values (`NA`, `NaN`) with the minimum observed value found in that
#' same row.
#'
#' The imputation value can be scaled by a multiplicative factor `alpha`.
#'
#' Negative values are preserved because they are valid for log-scaled assays,
#' including Olink NPX. Proteins with no observed values in any sample (all-NA
#' rows) remain missing. Multiplicative alpha is not a low-abundance offset on log scales.
#'
#' @param object A \code{SummarizedExperiment} object containing data with missing values.
#' @param alpha A numeric scaling factor to multiply the row minimum by before
#'   imputation. Defaults to 1 (no scaling).
#'
#' @return A \code{SummarizedExperiment} object with missing values imputed on a per-protein basis.
#'
#' @export
#' @examples
#' # Create data with different minimums and NAs in each row
#' raw_data <- data.frame(
#'   Gene = c("GENEA", "GENEB"),
#'   SampleA = c(100, 500),
#'   SampleB = c(200, 600),
#'   SampleC = c(NA, NA)
#' )
#'
#' se <- create_se(raw_data)
#' cat("Original Data:\n")
#' print(SummarizedExperiment::assay(se))
#'
#' # Impute using the row minimum (alpha = 1)
#' # Row 1's NA becomes 100; Row 2's NA becomes 500.
#' imputed_obj <- impute_min(se)
#' cat("\nImputed with alpha = 1:\n")
#' print(SummarizedExperiment::assay(imputed_obj))
#'
#' # Impute using 90% of the row minimum
#' imputed_scaled <- impute_min(se, alpha = 0.9)
#' cat("\nImputed with alpha = 0.9:\n")
#' print(SummarizedExperiment::assay(imputed_scaled))
#'
setGeneric("impute_min", function(object, alpha=1) standardGeneric("impute_min"))

#' Impute from a Down-Shifted Normal Distribution
#'
#' @description
#' Performs sample-wise (default) or protein-wise imputation by drawing random values from a normal
#' distribution that is shifted to the left and narrower than the distribution of
#' observed values.
#'
#' This method assumes that missing values are primarily from proteins with low
#' abundance (i.e., below the detection limit). The default `shift` and `scale`
#' values are based on those used in the Perseus analysis platform.
#'
#' @details
#' Imputation across all samples can attenuate condition-specific differences.
#' An entirely missing group is not evidence of zero abundance.
#' The default is recommended for DIA data when missingness is plausibly driven
#' by low abundance; it is not a universal missingness model for Olink or SomaScan.
#' This imputation method should be applied to log-transformed data, as the
#' underlying assumption of a normal distribution is more appropriate in log space.
#' Protein-wise imputation leaves rows with fewer than two observations missing.
#' Sample-wise imputation fits each column independently and leaves entirely
#' missing features and columns with fewer than two observations or zero SD missing.
#' Both methods operate on the log2 scale. If no log2 processing step is
#' recorded, the function assumes linear intensities, emits a message and
#' applies log2(x + 1). Already log2-transformed external inputs must have
#' a log2 processing step recorded before calling this function. Negative
#' log2 values are valid and are not clipped. The returned assay is log2 scaled.
#' For either method, draws have mean mu - shift * SD and SD scale * SD.
#' These are estimates, not measured detection limits. A fully missing condition
#' can yield imputation-dependent fold changes and p-values.
#' The original missingness mask is stored in the protpipe_missing_mask assay.
#'
#' @param object A \code{SummarizedExperiment} object containing data with missing values.
#' @param shift A numeric value specifying how many standard deviations to shift
#'   the mean of the distribution for imputed values. Default is 1.8.
#' @param scale A numeric value to scale the standard deviation of the
#'   distribution for imputed values. Default is 0.3.
#' @param seed A non-negative integer random seed recorded in the processing
#'   history. Defaults to 666.
#'
#' @param method Either 'sample' (default, column-wise) or 'protein' (legacy distribution scope).
#' @return A \code{SummarizedExperiment} object with missing values imputed from a simulated
#'   low-abundance distribution.
#'
#' @export
#' @examples
#' # Create linear-scale data with NAs
#' raw_data <- data.frame(
#'   Gene = c("GENEA", "GENEB", "GENEC"),
#'   SampleA = c(25.1, 28.5, 23),
#'   SampleB = c(25.5, 28.9, 24),
#'   SampleC = c(NA, 28.7, 23.5)
#' )
#'
#' se <- create_se(raw_data)
#'
#' imputed_obj <- impute_left_dist(se, seed = 666)
#' cat("Data after imputation:\n")
#' print(SummarizedExperiment::assay(imputed_obj))
#'
setGeneric("impute_left_dist", function(object, shift = 1.8, scale = 0.3,
                                         seed = 666, method = "sample") standardGeneric("impute_left_dist"))

#' Correct for Batch Effects
#'
#' This function uses the `removeBatchEffect` method from the limma package to
#' adjust for known batch effects in the data.
#'
#' @param object A \code{SummarizedExperiment} object. The first assay will be used.
#' @param batch_variable A single character string specifying the column name
#'   in `colData(object)` that contains the batch information.
#' @param bio_variables An optional character vector of column names in
#'   `colData(object)` that correspond to biological variables of interest.
#'   These effects will be preserved during the correction. If `NULL` (the default),
#'   only an intercept is protected.
#'
#' @details Use normalized log-scale data. Batch and protected biological effects
#' must be identifiable in the combined design. For differential testing, prefer
#' including batch directly in the statistical model rather than testing corrected data.
#' @return A \code{SummarizedExperiment} object with its primary assay replaced by
#'   batch-corrected data. Other assays are unchanged.
#'
#' @export
#' @examples
#' # --- Create a sample SummarizedExperiment object ---
#' set.seed(666)
#' counts <- matrix(rnorm(100 * 6, mean = 10, sd = 2), nrow = 100, ncol = 6)
#' colnames(counts) <- paste0("Sample", 1:6)
#'
#' sample_info <- data.frame(
#'   row.names = colnames(counts),
#'   Condition = rep(c("A", "B"), each = 3),
#'   Batch = rep(c("Batch1", "Batch2"), times = 3)
#' )
#'
#' se <- SummarizedExperiment::SummarizedExperiment(assays = list(log_intensities = counts),
#'                            colData = sample_info)
#'
#' # --- Run batch correction, preserving the "Condition" variable ---
#' corrected_se <- batch_correct(se,
#'                               batch_variable = "Batch",
#'                               bio_variables = "Condition")
#'
#' # --- Inspect the result ---
#' SummarizedExperiment::assay(corrected_se)
#'
setGeneric("batch_correct", function(object, batch_variable, bio_variables = NULL) {
  standardGeneric("batch_correct")
})

## Clustering ############################################################

#' Calculate Principal Components Analysis (PCA)
#'
#' @description
#' Performs a principal component analysis (PCA) on the samples within a
#' `SummarizedExperiment` object.
#'
#' @details
#' This function expects data that has already been cleaned and imputed. Missing
#' values (`NA`) will cause the PCA to fail. It is also highly
#' recommended to perform log-transformation and normalization before PCA.
#' The function will automatically remove proteins (rows) with zero variance
#' across samples before running the analysis (variance <= 1e-9).
#' PCA uses centered, unit-variance-scaled features and requires at least two
#' samples and two retained features. Infinite values are rejected.
#'
#' @param object A `SummarizedExperiment` object. The first assay is used.
#' @param condition A character string specifying the column name in
#'   `colData(object)` to use for grouping the samples in the output. If `NA`
#'   (the default), groups are inferred from sample names by removing numeric suffixes.
#'
#' @return
#' A list with two elements:
#' \describe{
#'   \item{`summary`}{A data.table with the standard deviation, proportion of
#'     variance, and cumulative proportion for each component.}
#'   \item{`components`}{A data frame with the all available PCA scores
#'     for each sample, along with their assigned condition.}
#' }
#'
#' @export
#' @examples
#' # --- Create a sample SummarizedExperiment object ---
#' set.seed(666)
#' counts <- matrix(rnorm(100 * 6, mean = 10, sd = 2), nrow = 100, ncol = 6)
#' colnames(counts) <- paste0("Sample_", rep(c("A","B"), each=3), "_", 1:3)
#' sample_info <- data.frame(
#'   row.names = colnames(counts),
#'   Group = rep(c("A", "B"), each = 3)
#' )
#' se <- SummarizedExperiment::SummarizedExperiment(assays = list(log_intensities = counts),
#'                            colData = sample_info)
#'
#' # --- Run PCA, specifying the group variable ---
#' pca_results <- get_PCs(se, condition = "Group")
#' head(pca_results$components)
#'
setGeneric("get_PCs",
           function(object, condition = NA) {
             standardGeneric("get_PCs")
           }
)

#' Plot Principal Component Analysis Results
#'
#' @description
#' Generates a scatter plot of principal components to visualize the relationships
#' between samples. This function serves as a convenient wrapper that first calls
#' `calculate_pca` and then plots the results using `ggplot2`.
#'
#' @details
#' As this function calls `calculate_pca` internally, the data in the object
#' must be imputed first. It is also recommended to use log-transformed and
#' normalized data for the best results.
#'
#' @param object A `SummarizedExperiment` object.
#' @param condition A character string specifying the column name in the
#'   `condition` slot to use for coloring the points. If `NA` (the default),
#'   it will attempt to guess groups from sample names.
#' @param pc_x A character string for the principal component to plot on the
#'   x-axis (e.g., `"PC1"`). Defaults to `"PC1"`.
#' @param pc_y A character string for the principal component to plot on the
#'   y-axis (e.g., `"PC2"`). Defaults to `"PC2"`.
#'
#' @return A `ggplot` object, which can be further customized or printed.
#'
#' @export
#'
#' @examples
#' # Create a sample SummarizedExperiment object with missing data
#' raw_data <- data.frame(
#'   Gene = c("GENEA", "GENEB", "GENEC", "GENED", "GENEE", "GENEF"),
#'   Control_1 = c(10, 11, 12, 13, 14, 15),
#'   Control_2 = c(10.5, 11.5, 12.5, NA, 14.5, 15.5),
#'   Treatment_1 = c(15, 16, 17, 18, 19, 20),
#'   Treatment_2 = c(15.5, 16.5, 17.5, 18.5, 19.5, 20.5)
#' )
#' cond_df <- data.frame(
#'    SampleID = c("Control_1", "Control_2", "Treatment_1", "Treatment_2"),
#'    group = c("Control", "Control", "Treatment", "Treatment")
#' )
#' se <- create_se(raw_data, sample_metadata = cond_df)
#'
#' # Impute missing values before plotting
#' se_imputed <- impute(se, value = 13.5)
#'
#' # Generate the plot of PC1 vs PC2
#' p1 <- plot_PCs(se_imputed, condition = "group")
#' if (interactive()) {
#'   print(p1)
#' }
#'
#' # Generate a plot of PC1 vs PC3
#' p2 <- plot_PCs(se_imputed, condition = "group", pc_x = "PC1", pc_y = "PC3")
#' if (interactive()) {
#'   print(p2)
#' }
#'
setGeneric("plot_PCs",
           function(object, condition = NA, pc_x = "PC1", pc_y = "PC2") {
             standardGeneric("plot_PCs")
           }
)

#' Plot a Hierarchical Clustering Dendrogram of Samples
#'
#' @description
#' Performs hierarchical clustering on the samples based on their protein
#' abundance profiles and generates a dendrogram plot using the `ggdendro`
#' package.
#'
#' @details
#' This function expects clean, imputed data. Missing values (`NA`) will cause
#' an error. For meaningful biological results, it is highly recommended to use
#' data that has been log-transformed and normalized before clustering.
#'
#' @param object A `SummarizedExperiment` object. The data should be imputed.
#' @param dist_method The distance measure to be used by `stats::dist`. Common
#'   options include `"euclidean"`, `"maximum"`, `"manhattan"`. Defaults to `"euclidean"`.
#' @param hclust_method The agglomeration method to be used by `stats::hclust`.
#'   Common options include `"complete"`, `"ward.D2"`, `"average"`. Defaults to `"complete"`.
#'
#' @return A `ggplot` object representing the dendrogram, which can be further
#'   customized.
#'
#' @export
#'
#' @examples
#' # Create a sample SummarizedExperiment object
#' raw_data <- data.frame(
#'   Gene = c("GENEA", "GENEB", "GENEC", "GENED"),
#'   SampleA = c(10, 20, 15, 12),
#'   SampleB = c(11, 21, 16, 13), # Similar to A
#'   SampleC = c(25, 10, 30, 5),
#'   SampleD = c(26, 11, 31, 6)  # Similar to C
#' )
#' se <- create_se(raw_data)
#'
#' # Run with default methods. We expect A/B and C/D to cluster together.
#' p1 <- plot_hierarchical_cluster(se)
#' if (interactive()) {
#'   print(p1)
#' }
#'
#' # Run with different methods
#' p2 <- plot_hierarchical_cluster(se, dist_method = "manhattan", hclust_method = "ward.D2")
#' if (interactive()) {
#'   print(p2)
#' }
#'
setGeneric("plot_hierarchical_cluster",
           function(object, dist_method = "euclidean", hclust_method = "complete") {
             standardGeneric("plot_hierarchical_cluster")
           }
)

#' Calculate UMAP Dimensionality Reduction
#'
#' @description
#' Performs Uniform Manifold Approximation and Projection (UMAP) on the samples
#' to generate a 2D embedding. This is a powerful non-linear method for
#' visualizing sample relationships. This function serves as a wrapper for the
#' `umap::umap` function.
#'
#' @details
#' This function expects clean, imputed data. Missing values (`NA`) will cause
#' an error. For meaningful results, it is highly recommended to use data that has
#' been log-transformed and normalized.
#'
#' **Important:** UMAP is a stochastic algorithm, meaning it will produce slightly
#' different results each time it is run. Supply seed = 666 or set.seed(666)
#' before calling this function for reproducibility within the same environment.
#'
#' This function requires the `umap` package to be installed from CRAN.
#'
#' @param object A `SummarizedExperiment` object. The data should be imputed.
#' @param condition A character string specifying the column name in the
#'   `colData` to use for labeling points. If `NA` (the default), it
#'   will attempt to guess groups from sample names.
#' @param neighbors The size of the local neighborhood UMAP will look at. This is a
#'   key hyperparameter affecting the balance between local and global structure.
#'   Defaults to 15; must be between 2 and the sample count minus one.
#' @param seed Optional non-negative integer seed. NULL preserves caller-controlled randomness.
#'   An explicit seed restores the caller's RNG state on exit.
#' @param ... Reserved; additional arguments are not supported.
#'
#' @return A `data.table` with columns for `Sample`, `UMAP1`, `UMAP2`, and `Condition`.
#'
#' @export
#'
#' @examples
#' if (requireNamespace("umap", quietly = TRUE)) {
#'   m <- outer(seq_len(12), seq_len(10),
#'              function(i, j) sin(i * j) + cos(i + j))
#'   dimnames(m) <- list(paste0("P", seq_len(12)),
#'                       paste0("S", seq_len(10)))
#'   se <- SummarizedExperiment::SummarizedExperiment(assays = list(m))
#'   get_umap(se, neighbors = 3, seed = 42)
#' }
setGeneric("get_umap",
           function(object, condition = NA, neighbors = 15, seed = NULL, ...) {
             standardGeneric("get_umap")
           }
)

#' Plot UMAP Dimensionality Reduction Results
#'
#' @description
#' Generates a 2D scatter plot of UMAP results to visualize sample relationships.
#' This is a convenient wrapper function that first calls `get_umap` to calculate
#' the coordinates and then plots them using `ggplot2`.
#'
#' @details
#' This function requires imputed, log-transformed, and normalized data for the
#' best results, as these are the best inputs for the wrapped `get_umap` function.
#'
#' **Important:** UMAP is a stochastic algorithm. For a reproducible plot, you
#' can supply seed = 666 or set.seed(666) before calling this function.
#'
#' This function requires the `umap` and `ggplot2` packages.
#'
#' @param object A `SummarizedExperiment` object. The data should be imputed.
#' @param condition A character string specifying the column name in the
#'   `colData` to use for coloring the points. If `NA` (the default),
#'   `get_umap` will attempt to guess groups from sample names.
#' @param neighbors The size of the local neighborhood for the UMAP calculation.
#' @param seed Optional non-negative integer seed passed to get_umap.
#' @param ... Reserved; additional arguments are not supported.
#'
#' @return A `ggplot` object, which can be further customized or printed.
#'
#' @export
#'
#' @examples
#' # This example requires the 'umap' package
#' if (requireNamespace("umap", quietly = TRUE)) {
#'   # Create a sample SummarizedExperiment object
#'   raw_data <- data.frame(
#'     Gene = paste0("GENE", 1:10),
#'     Control_1 = rnorm(10, 10), Control_2 = rnorm(10, 10),
#'     Treat_A_1 = rnorm(10, 12), Treat_A_2 = rnorm(10, 12),
#'     Treat_B_1 = rnorm(10, 15), Treat_B_2 = rnorm(10, 15)
#'   )
#'   se <- create_se(raw_data)
#'
#'   # For reproducible UMAP results, set a seed!
#'   set.seed(666)
#'
#'   # Generate the UMAP plot
#'   p <- plot_umap(se, neighbors = 3)
#'
#'   # The plot can be printed in an interactive session
#'   if (interactive()) {
#'     print(p)
#'   }
#' }
#'
setGeneric("plot_umap",
           function(object, condition = NA, neighbors = 15, seed = NULL, ...) {
             standardGeneric("plot_umap")
           }
)

## Differential Expression ###############################################

#' Perform limma differential expression on a SummarizedExperiment
#'
#' This function takes a `SummarizedExperiment` object and uses group labels in
#' `colData(object)` to perform differential expression between a treatment group
#' and a control group. Covariates can be included in the model design.
#'
#' @param object A `SummarizedExperiment` object containing protein intensities and metadata.
#' @param condition String: column name in `colData(object)` that holds group labels.
#' @param treatment_group String: name of treatment group in `condition`.
#' @param control_group String: name of control group in `condition`.
#' @param covariates Optional character vector: column names in `colData(object)` to use as covariates.
#'
#' @return A data frame with metadata, intensities, log fold change, p-values, and adjusted p-values.
#' Includes original observed counts, detection fractions, imputed counts, and
#' missingness pattern for each contrast when a ProtPipe missingness mask exists.
#' `imputation_dependent` indicates at least one group has no observed values
#' but has filled values. It is not a significance or sensitivity test.
#' Without a mask these fields are NA because original detection is unknown.
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' do_limma_binary(se, "base_condition", treatment_group = "B", control_group = "A")

setGeneric("do_limma_binary", function(object,
                                condition,
                                treatment_group,
                                control_group,
                                covariates = NULL) {
  standardGeneric("do_limma_binary")
})

#' Perform t-test differential expression on a SummarizedExperiment
#'
#' This function takes a `SummarizedExperiment` object and uses group labels in
#' `colData(object)` to perform differential expression between a treatment group
#' and a control group using per-protein Welch t-tests. For covariate-adjusted
#' comparisons, use `do_limma_binary()` instead. Essentially constant features
#' for which the t-test is undefined receive missing test statistics and p-values.
#'
#' @param object A `SummarizedExperiment` object containing protein intensities and metadata.
#' @param condition String: column name in `colData(object)` that holds group labels.
#' @param treatment_group String: name of treatment group in `condition`.
#' @param control_group String: name of control group in `condition`.
#' @param covariates Reserved for compatibility; must be NULL or empty.
#'
#' @return A data frame with metadata, intensities, log fold change, p-values, and adjusted p-values.
#' Includes original observed counts, detection fractions, imputed counts, and
#' missingness pattern for each contrast when a ProtPipe missingness mask exists.
#' `imputation_dependent` indicates at least one group has no observed values
#' but has filled values. It is not a significance or sensitivity test.
#' Without a mask these fields are NA because original detection is unknown.
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' do_t_test_binary(se, "base_condition", treatment_group = "B", control_group = "A")

setGeneric("do_t_test_binary", function(object,
                                       condition,
                                       treatment_group,
                                       control_group,
                                       covariates = NULL) {
  standardGeneric("do_t_test_binary")
})

#' Calculate per-protein Spearman correlations
#'
#' Computes Spearman correlations between each protein and a numeric sample
#' variable after log2 transformation if needed. Assay missing values must
#' be resolved first. No covariate adjustment is performed; use
#' [do_linear_model()] for adjusted regression.
#'
#' @param object A SummarizedExperiment object
#' @param condition Column name in colData(object) used as the continuous predictor
#'
#' @return A data frame with metadata, intensities, rho, P.Value and BH adj.P.Val
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::colData(se)$Age <- c(20, 30, 40, 50)
#' do_comparison_continuous(se, "Age")

setGeneric("do_comparison_continuous",
           function(object, condition) standardGeneric("do_comparison_continuous"))

#' Fit Covariate-adjusted Per-protein Linear Models
#'
#' @description
#' Fits a limma linear model for every feature using a numeric predictor and
#' optional sample-level covariates. This is the parametric regression option
#' complementary to `do_comparison_continuous()`, which reports Spearman
#' associations.
#'
#' @param object A `SummarizedExperiment` object.
#' @param predictor Numeric column in `colData(object)` to test.
#' @param covariates Optional character vector of additional columns in
#'   `colData(object)` to adjust for.
#' @details Applies log2(x + 1) unless the object is already marked as log2
#'   transformed. Missing assay values are rejected before metadata filtering.
#'   Samples with missing predictor or covariate values are excluded; at least
#'   three complete samples and an estimable design with residual degrees of
#'   freedom are required. The logFC column is the fitted change in log2
#'   intensity per one-unit increase in the numeric predictor, holding covariates fixed.
#' @return A data frame containing feature annotations, model statistics,
#'   `P.Value`, and Benjamini-Hochberg `adj.P.Val`.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::colData(se)$Age <- c(20, 30, 40, 50)
#' do_linear_model(se, predictor = "Age")

setGeneric("do_linear_model", function(object, predictor, covariates = NULL) {
  standardGeneric("do_linear_model")
})

#' Perform ANOVA-style differential expression across multiple groups
#'
#' @description
#' This function takes a `SummarizedExperiment` object and uses group labels in
#' `colData(object)` to test, for each protein, whether mean abundance differs
#' across *all* levels of `condition` at once. It uses limma's moderated F-test
#' (empirical Bayes-shrunk variance, as in `do_limma_binary`) rather than a
#' classical per-protein `aov()`, which is more robust when group sizes are
#' small. `condition` must have at least 3 groups; for exactly 2 groups, use
#' `do_limma_binary` instead.
#'
#' @param object A `SummarizedExperiment` object containing protein intensities and metadata.
#' @param condition String: column name in `colData(object)` that holds group labels (>= 3 groups).
#' @param covariates Optional character vector: column names in `colData(object)` to use as covariates.
#'
#' @return A data frame with metadata, intensities, one log fold change column per
#'   non-reference group (versus an arbitrary baseline group), the omnibus `F`
#'   statistic, `P.Value`, and `adj.P.Val`.
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45),
#'                   C_1 = c(32, 28, 50), C_2 = c(35, 31, 54))
#' se <- create_se(dat, intensity_cols = 2:7)
#' do_anova(se, "base_condition")

setGeneric("do_anova", function(object, condition, covariates = NULL) {
  standardGeneric("do_anova")
})

## Heatmap ############################################################

#' Plot a Proteomics Heatmap
#'
#' @description
#' Generates a heatmap of protein expression. The function can operate in two modes
#' depending on the `condition` argument.
#'
#' 1.  **Individual Samples (default):** If `condition` is `NULL`, a heatmap of
#'     all individual samples is generated, with samples clustered by similarity.
#' 2.  **Summarized Conditions:** If a `condition` is provided, the function first
#'     calculates the mean expression for each protein across the replicates
#'     within each condition group, then generates a heatmap of these mean values.
#'
#' In both modes, the data is row-wise Z-scored before plotting.
#'
#' @param object A `SummarizedExperiment` object. It is recommended to use data that has been
#'   log-transformed and imputed.
#' @param protmeta_col A character string specifying the name of the column in
#'   the `rowData` slot to use for protein labels on the heatmap rows.
#'   Defaults to the first column of `rowData`.
#' @param genes Optional. A character vector of gene or protein names to subset
#'   the data to. Only these proteins will be included in the heatmap. The match
#'   is case-insensitive.
#' @param title Optional. A character string for the plot title.
#' @param condition Optional. A character string specifying a column name in the
#'   `colData` slot. If provided, triggers the summarized heatmap mode.
#' @param cluster_cols Logical indicating whether heatmap columns should be clustered.
#' @param cluster_rows Logical indicating whether heatmap rows should be clustered.
#' @return A `ggplot` object representing the heatmap.
#'
#' @export
#'
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' plot_proteomics_heatmap(se, protmeta_col = "Protein", genes = c("P1", "P2"))

setGeneric("plot_proteomics_heatmap",
           function(object, protmeta_col = NULL, genes = NULL, title = NULL, condition = NULL,
                    cluster_cols = FALSE, cluster_rows = FALSE) {
             standardGeneric("plot_proteomics_heatmap")
           }
)

## Protein Comparison ############################################################

#' Creates a ggplot bar chart comparing the intensity of a single protein
#' either across all samples or grouped by a condition.
#'
#' @param object The `SummarizedExperiment` object.
#' @param prot A string specifying the name of the protein to plot.
#' @param prot_meta_col A string naming the column in the `rowData` slot to search for the protein. Defaults to the first column.
#' @param condition (Optional) A string naming the column in the `colData` slot to group samples by.
#' @param selected_groups (Optional) A character vector of group names to filter by. Only used if 'condition' is provided.
#' @return A ggplot object.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' compare_protein(se, prot = "P1", prot_meta_col = "Protein")

setGeneric("compare_protein",
           def = function(object, prot, prot_meta_col = NULL, condition = NULL, selected_groups = NULL) {
             standardGeneric("compare_protein")
           }
)
