#' Export a Reproducible ProtPipe2 Analysis Bundle
#'
#' @description
#' Writes the processed abundance matrix, feature annotations, sample
#' annotations, processing report, and the complete `SummarizedExperiment`
#' object to a single directory. This bundle is intended to make an analysis
#' performed in the Shiny application inspectable and repeatable in a local R
#' session.
#'
#' The primary abundance assay is exported without changing its values. In
#' particular, Olink NPX and SomaScan RFU values remain separate from the
#' logical `detected` assay used for platform-aware detection filtering.
#'
#' @param object A `SummarizedExperiment` created or processed by ProtPipe2.
#' @param output_dir Directory in which to create the export bundle. It must
#'   already exist.
#' @param prefix File-name prefix for the exported files.
#' @param overwrite Whether existing files with the selected prefix may be
#'   overwritten. Defaults to `FALSE`.
#'
#' @return Invisibly, a named character vector of created file paths.
#' @export
#'
#' @examples
#' \dontrun{
#' data("protpipe_example_se")
#' out_dir <- tempfile("protpipe-export-")
#' dir.create(out_dir)
#' tryCatch({
#'   export_protpipe_results(protpipe_example_se, output_dir = out_dir)
#' }, finally = unlink(out_dir, recursive = TRUE))
#' }
export_protpipe_results <- function(object, output_dir = ".", prefix = "protpipe", overwrite = FALSE) {
  if (!methods::is(object, "SummarizedExperiment")) {
    stop("'object' must be a SummarizedExperiment object.", call. = FALSE)
  }
  if (!is.character(output_dir) || length(output_dir) != 1L || !dir.exists(output_dir)) {
    stop("'output_dir' must name an existing directory.", call. = FALSE)
  }
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || !nzchar(prefix) || grepl("[/\\\\]", prefix) || prefix %in% c(".", "..")) {
    stop("'prefix' must be one non-empty character string.", call. = FALSE)
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("'overwrite' must be TRUE or FALSE.", call. = FALSE)
  }

  paths <- file.path(output_dir, paste0(prefix, c(
    "_abundance.tsv", "_features.tsv", "_samples.tsv",
    "_processing_report.md", "_analysis.rds"
  )))
  names(paths) <- c("abundance", "features", "samples", "report", "analysis")

  if (!overwrite && any(file.exists(paths))) {
    stop(
      "Export files already exist. Choose a new prefix or set 'overwrite = TRUE'.",
      call. = FALSE
    )
  }

  abundance <- data.frame(
    S4Vectors::as.data.frame(SummarizedExperiment::rowData(object)),
    SummarizedExperiment::assay(object),
    check.names = FALSE
  )
  utils::write.table(abundance, paths[["abundance"]], sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "NA")
  utils::write.table(S4Vectors::as.data.frame(SummarizedExperiment::rowData(object)),
                     paths[["features"]], sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "NA")

  samples <- S4Vectors::as.data.frame(SummarizedExperiment::colData(object))
  samples$SampleID <- NULL
  samples <- data.frame(SampleID = colnames(object), samples, check.names = FALSE)
  utils::write.table(samples, paths[["samples"]], sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "NA")
  generate_preprocessing_report(object, output_file = paths[["report"]])
  saveRDS(object, paths[["analysis"]])

  invisible(paths)
}
