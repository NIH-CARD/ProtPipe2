#' Bundled intensity table for the neuron differentiation example
#'
#' A data frame of protein group annotations and sample intensities from the
#' bundled neuron differentiation example dataset.
#'
#' @format A data frame with protein metadata columns followed by one column per
#'   sample intensity measurement.
#' @source Laboratory-generated neuronal differentiation proteomics data described by Reilly et al. (2023).
#'   Original example input: `EXAMPLES/basic_example_data/iPSC.csv`.
#' @references Reilly L, Lara E, Ramos D, Li Z, et al. (2023). A fully automated FAIMS-DIA mass spectrometry-based proteomic pipeline. Cell Reports Methods, 3(10), 100593.
#'   <https://doi.org/10.1016/j.crmeth.2023.100593>.
#' @usage data(neuron_differentiation_intensities)
#' @examples
#' data(neuron_differentiation_intensities)
#' dim(neuron_differentiation_intensities)
"neuron_differentiation_intensities"

#' Bundled sample metadata for the neuron differentiation example
#'
#' A data frame containing the sample identifiers and ordered differentiation
#' day labels used with `neuron_differentiation_intensities`.
#'
#' @format A data frame with 42 rows and 2 columns:
#' \describe{
#'   \item{SampleID}{Sample names matching the intensity columns in
#'   `neuron_differentiation_intensities`.}
#'   \item{differentiation_day}{An ordered factor with levels `day_0`, `day_3`,
#'   `day_7`, `day_10`, `day_14`, `day_21`, and `day_28`.}
#' }
#' @source Laboratory-generated neuronal differentiation proteomics data described by Reilly et al. (2023).
#'   Original example input: `EXAMPLES/basic_example_data/iPSC.csv`.
#' @references Reilly L, Lara E, Ramos D, Li Z, et al. (2023). A fully automated FAIMS-DIA mass spectrometry-based proteomic pipeline. Cell Reports Methods, 3(10), 100593.
#'   <https://doi.org/10.1016/j.crmeth.2023.100593>.
#' @usage data(neuron_differentiation_metadata)
#' @examples
#' data(neuron_differentiation_metadata)
#' head(neuron_differentiation_metadata)
"neuron_differentiation_metadata"

#' Bundled iPSC stem cell marker genes
#'
#' A data frame of stem cell marker genes used in the README heatmap example.
#'
#' @format A data frame with one column, `Gene`.
#' @source Gene list curated by the ProtPipe team and previously used in the original ProtPipe workflow.
#'   Original example input: `EXAMPLES/basic_example_data/stem_cell_gene.csv`.
#' @references Li Z, Weller CA, Shah S, et al. (2024). ProtPipe: A Multifunctional Data Analysis Pipeline for Proteomics and Peptidomics. Genomics, Proteomics & Bioinformatics, 22(6), qzae083.
#'   <https://doi.org/10.1093/gpbjnl/qzae083>.
#' @usage data(ipsc_stem_cell_genes)
#' @examples
#' data(ipsc_stem_cell_genes)
#' head(ipsc_stem_cell_genes)
"ipsc_stem_cell_genes"
