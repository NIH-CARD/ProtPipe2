#' Load a Platform-specific ProtPipe2 Example
#'
#' @description
#' Loads a ready-to-analyse example for one of the three supported platforms.
#' The examples are intended to demonstrate package behavior, not to support
#' biological conclusions.
#'
#' * `"ms"` returns a small mass-spectrometry protein-intensity
#'   `SummarizedExperiment` bundled with ProtPipe2.
#' * `"olink"` creates a `SummarizedExperiment` from the example NPX export
#'   distributed with OlinkAnalyze and the bundled matching manifest.
#' * `"somascan"` creates a `SummarizedExperiment` from the example ADAT
#'   object distributed with SomaDataIO.
#'
#' @param platform One of `"ms"`, `"olink"`, or `"somascan"`.
#' @return A `SummarizedExperiment` ready for quality control and preprocessing.
#' @export
#' @examples
#' se <- load_example_data("ms")
#' dim(se)
load_example_data <- function(platform = c("ms", "olink", "somascan")) {
  platform <- match.arg(platform)

  if (identical(platform, "ms")) {
    example_env <- new.env(parent = emptyenv())
    utils::data("protpipe_example_se", package = "ProtPipe2", envir = example_env)
    return(get("protpipe_example_se", envir = example_env))
  }

  if (identical(platform, "olink")) {
    protpipe_require_packages("OlinkAnalyze", feature = "load_example_data(\"olink\")")
    manifest_path <- system.file("extdata", "manifest.tsv", package = "ProtPipe2")
    if (!nzchar(manifest_path)) {
      stop("The bundled Olink example manifest was not installed.", call. = FALSE)
    }
    manifest <- utils::read.delim(manifest_path, stringsAsFactors = FALSE)
    return(create_se_from_olink(OlinkAnalyze::npx_data1, condition = manifest))
  }

  protpipe_require_packages("SomaDataIO", feature = "load_example_data(\"somascan\")")
  create_se_from_soma(SomaDataIO::example_data)
}

#' Load Example Mass-spectrometry Input Tables
#'
#' @description
#' Returns the two tables used to demonstrate generic mass-spectrometry input:
#' a required protein-intensity table and an optional sample-metadata table.
#' Use the intensity table alone to test automatic condition generation from
#' names such as `Condition_1` and `Condition_2`, or supply both tables to
#' retain explicit sample annotations.
#'
#' @return A list with `intensities` and `sample_metadata` data frames.
#' @export
#' @examples
#' inputs <- load_example_ms_inputs()
#' names(inputs)
load_example_ms_inputs <- function() {
  example_env <- new.env(parent = emptyenv())
  utils::data("neuron_differentiation_intensities",
              package = "ProtPipe2", envir = example_env)
  utils::data("neuron_differentiation_metadata",
              package = "ProtPipe2", envir = example_env)
  list(
    intensities = get("neuron_differentiation_intensities", envir = example_env),
    sample_metadata = get("neuron_differentiation_metadata", envir = example_env)
  )
}
