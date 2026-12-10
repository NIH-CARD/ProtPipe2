#' Detect the Proteomics Platform for an Input File
#'
#' @description
#' Classifies a supported input file before import. ADAT files are identified as
#' SomaScan; tabular files containing the required Olink NPX fields are
#' identified as Olink; all other supported tabular files are treated as generic
#' processed protein-abundance matrices.
#'
#' @param file_path Path to an input file.
#'
#' @return One of `"SomaScan"`, `"Olink"`, or `"Standard Matrix"`.
#' @export
detect_proteomics_platform <- function(file_path) {
  if (!is.character(file_path) || length(file_path) != 1L || is.na(file_path) || !file.exists(file_path) || dir.exists(file_path)) {
    stop("'file_path' must be the path to an existing file.", call. = FALSE)
  }
  
  ext <- tolower(tools::file_ext(file_path))
  
  if (identical(ext, "adat")) return("SomaScan")
  
  if (!ext %in% c("csv", "tsv", "txt", "xlsx", "xls")) {
    stop("Unsupported file extension: ", ext, call. = FALSE)
  }

  if (ext %in% c("xlsx", "xls")) {
    protpipe_require_packages(
      "readxl",
      feature = "Excel file platform detection"
    )
  }
  
  if (is_olink_npx_file(file_path)) return("Olink")
  
  "Standard Matrix"
}

#' Describe Platform-Aware Quality Control
#'
#' @description
#' Returns the quality-control and detection definition used by ProtPipe2 for a
#' supported proteomics platform. This is useful when writing analysis reports
#' or providing the same guidance as the Shiny application.
#'
#' @param platform One of `"Olink"`, `"SomaScan"`, or `"Standard Matrix"`.
#'
#' @return A single character string.
#' @export
platform_qc_description <- function(platform) {
  if (!is.character(platform) || length(platform) != 1L || is.na(platform)) {
    stop("'platform' must be one character string.", call. = FALSE)
  }

  switch(
    platform,
    "Olink" = paste(
      "Olink QC: samples with vendor QC warnings are excluded during import;",
      "detection requires NPX at or above the assay- and plate-specific LOD",
      "without an assay-level QC flag. Reported NPX values are preserved."
    ),
    "SomaScan" = paste(
      "SomaScan QC: duplicated SampleId study samples are excluded during import;",
      "detection requires RFU at or above the aptamer-specific mean buffer value.",
      "Vendor-processed RFU values are preserved."
    ),
    "Standard Matrix" = paste(
      "Processed MS / standard-matrix QC: each finite, non-missing abundance is",
      "considered detected. QC summaries do not change the uploaded values."
    ),
    stop("'platform' must be one of 'Olink', 'SomaScan', or 'Standard Matrix'.",
         call. = FALSE)
  )
}

is_olink_npx_file <- function(file_path) {
  tryCatch({
    ext <- tolower(tools::file_ext(file_path))
    data <- if (ext %in% c("csv", "tsv", "txt")) {
      data.table::fread(file_path, nrows = 5, data.table = FALSE)
    } else if (ext %in% c("xlsx", "xls") && requireNamespace("readxl", quietly = TRUE)) {
      readxl::read_excel(file_path, n_max = 5)
    } else {
      return(FALSE)
    }
    if (!nrow(data) || !ncol(data)) stop("The input file contains no data.")
    required <- c("SampleID", "Assay", "NPX")
    feature_id <- c("OlinkID", "UniProt")
    all(required %in% names(data)) && any(feature_id %in% names(data))
  }, error = function(e) {
    stop("Unable to read input file: ", conditionMessage(e), call. = FALSE)
  })
}
