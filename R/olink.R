#' Create a SummarizedExperiment Object from Olink NPX Data
#'
#' @description
#' A wrapper function that processes a data frame of Olink NPX data, optionally
#' merges it with a sample condition/metadata file, and formats the result into a
#' SummarizedExperiment object for downstream analysis.
#'
#' @param npx A data frame containing Olink NPX data, typically from OlinkAnalyze::read_npx().
#' @param condition An optional data frame containing sample metadata. It is crucial
#'   that this file contains a column named 'SampleID' for merging.
#' @param filter A logical value indicating whether to exclude samples with an
#'   Olink QC warning. Defaults to TRUE. Measurements are not replaced with
#'   missing values; LOD and assay flags are stored in a separate detection
#'   assay for optional feature- and sample-level filtering.
#'
#' @return A SummarizedExperiment object formatted for use with other package functions.
#'
#' @export
#'
#' @importFrom dplyr select everything
#'
#' @examples
#' if (requireNamespace("OlinkAnalyze", quietly = TRUE)) {
#'   create_se_from_olink(OlinkAnalyze::npx_data1)
#' }
create_se_from_olink <- function(npx, condition = NULL, filter = TRUE) {
  protpipe_require_packages("tidyr", feature = "create_se_from_olink()")

  npx <- as.data.frame(npx)
  out <- olink_all_output(npx, filter = filter)
  dat <- out$data
  if(!is.null(condition)){
    if (!"SampleID" %in% colnames(condition)) {
      stop("Error: The uploaded file must contain a column named 'SampleID'.")
    }
    condition <- dplyr::select(condition, SampleID, dplyr::everything())
    condition <- condition[
      !as.character(condition$SampleID) %in% out$excluded_samples,
      , drop = FALSE
    ]
  }
  # create_se() marks Olink objects as already log2 scaled via creation_method.
  se <- create_se(data = dat, intensity_cols = seq.int(5, ncol(dat)),
                  sample_metadata = condition, creation_method = "Olink")
  colnames(out$detection) <- trim_names(colnames(out$detection))
  attach_detection_assay(
    se, out$detection,
    paste(
      "A sample-assay pair is detected when every retained plate measurement",
      "is unflagged and has NPX greater than or equal to its plate-specific LOD."
    )
  )
}


#' Format Olink NPX Data into Data and Condition Tables
#'
#' @param my_npx A data frame of Olink NPX measurements.
#' @param filter Logical; when TRUE (default), exclude samples carrying an
#'   Olink QC warning. Numeric NPX values are otherwise preserved.
#'
#' @return A list containing `data`, `condition`, `number_samples`,
#'   `detection`, and `excluded_samples`.
#' @export
#' @examples
#' if (requireNamespace("OlinkAnalyze", quietly = TRUE)) {
#'   olink_all_output(OlinkAnalyze::npx_data1)
#' }
olink_all_output <- function(my_npx, filter = TRUE){
  protpipe_require_packages("tidyr", feature = "olink_all_output()")

  my_npx <- as.data.frame(my_npx)

  required <- c("SampleID", "UniProt", "Assay", "OlinkID", "NPX", "LOD")
  missing_cols <- setdiff(required, names(my_npx))
  if (length(missing_cols)) {
    stop("Olink input is missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  if (!is.logical(filter) || length(filter) != 1L || is.na(filter)) {
    stop("'filter' must be TRUE or FALSE.", call. = FALSE)
  }
  for (key in c("SampleID", "UniProt", "Assay", "OlinkID")) {
    if (anyNA(my_npx[[key]]) ||
        any(!nzchar(trimws(as.character(my_npx[[key]]))))) {
      stop("Missing or empty Olink identifier: ", key, call. = FALSE)
    }
  }
  if (!is.numeric(my_npx$NPX) || !is.numeric(my_npx$LOD)) {
    stop("Olink NPX and LOD columns must be numeric.", call. = FALSE)
  }
  if (any(is.infinite(my_npx$NPX)) || any(is.infinite(my_npx$LOD))) {
    stop("Olink NPX and LOD must not contain infinite values.", call. = FALSE)
  }
  original_samples <- unique(as.character(my_npx$SampleID))
  if (filter) my_npx <- filter_olink_qc(my_npx)
  excluded_samples <- setdiff(original_samples, as.character(my_npx$SampleID))
  if (!nrow(my_npx)) {
    stop("No Olink measurements remain after QC filtering.", call. = FALSE)
  }
  if (any(as.character(my_npx$SampleID) %in%
          c("UniProt", "Assay", "OlinkID", "Protein_Group", "Genes", "LOD"))) {
    stop("Olink SampleID conflicts with a reserved feature column.", call. = FALSE)
  }

  assay_flag <- rep(FALSE, nrow(my_npx))
  if ("AssayFlag" %in% names(my_npx)) {
    flag <- toupper(trimws(as.character(my_npx$AssayFlag)))
    assay_flag <- !is.na(flag) & flag %in% c(
      "TRUE", "T", "1", "YES", "Y", "VERO", "WARN", "WARNING", "FLAG"
    )
  }
  my_npx$.detected <- is.finite(my_npx$NPX) & is.finite(my_npx$LOD) &
    my_npx$NPX >= my_npx$LOD & !assay_flag

  # Compute per-protein max LOD across plates before pivoting to avoid duplicate rows
  lod_per_protein <- my_npx |>
    dplyr::group_by(UniProt, Assay, OlinkID) |>
    dplyr::summarise(LOD = if (all(is.na(LOD))) NA_real_ else max(LOD, na.rm = TRUE), .groups = "drop")

  # Repeated sample-assay measurements may occur across plates. Preserve the
  # reported NPX by averaging repeats, while requiring every repeat to meet its
  # own LOD and assay flag for the consolidated pair to be called detected.
  consolidated <- my_npx |>
    dplyr::group_by(SampleID, UniProt, Assay, OlinkID) |>
    dplyr::summarise(
      NPX = if (all(is.na(NPX))) NA_real_ else mean(NPX, na.rm = TRUE),
      detected = all(.data$.detected),
      .groups = "drop"
    )

  npx_wide <- consolidated |>
    dplyr::select(SampleID, UniProt, Assay, OlinkID, NPX) |>
    tidyr::pivot_wider(names_from = SampleID, values_from = NPX) |>
    dplyr::rename(Protein_Group = UniProt, Genes = Assay) |>
    dplyr::left_join(
      lod_per_protein |> dplyr::rename(Protein_Group = UniProt, Genes = Assay),
      by = c("Protein_Group", "Genes", "OlinkID")
    ) |>
    dplyr::select(Protein_Group, Genes, OlinkID, LOD, dplyr::everything()) |>
    as.data.frame()

  detection_wide <- consolidated |>
    dplyr::select(dplyr::all_of(c(
      "SampleID", "UniProt", "Assay", "OlinkID", "detected"
    ))) |>
    tidyr::pivot_wider(names_from = SampleID, values_from = "detected",
                       values_fill = FALSE) |>
    dplyr::rename(Protein_Group = UniProt, Genes = Assay)

  feature_keys <- c("Protein_Group", "Genes", "OlinkID")
  sample_cols <- names(npx_wide)[-seq_len(4)]
  detection_wide <- dplyr::left_join(
    npx_wide[, feature_keys, drop = FALSE],
    detection_wide, by = feature_keys
  )
  detection <- as.matrix(detection_wide[, sample_cols, drop = FALSE])
  detection[is.na(detection)] <- FALSE
  stopifnot(nrow(detection) == nrow(npx_wide))

  number_samples <- ncol(npx_wide) - 4
  condition <- NULL
  return(list(data = npx_wide, condition = condition,
              number_samples = number_samples, detection = detection,
              excluded_samples = excluded_samples))
}

filter_olink_qc <- function(my_npx) {
  dat <- as.data.frame(my_npx)

  # QC_Warning is sample-level in standard NPX exports. Exclude an entire
  # sample if any row is not marked Pass so it cannot re-enter by imputation.
  if (all(c("SampleID", "QC_Warning") %in% names(dat))) {
    qc <- toupper(trimws(as.character(dat$QC_Warning)))
    bad_samples <- unique(as.character(dat$SampleID)[is.na(qc) | qc != "PASS"])
    if (length(bad_samples)) {
      message("Excluded ", length(bad_samples), " Olink sample(s) with QC warnings.")
      dat <- dat[!as.character(dat$SampleID) %in% bad_samples, , drop = FALSE]
    }
  }

  dat
}

olink_sample_out <- function(my_npx, filter = TRUE){
  protpipe_require_packages("tidyr", feature = "olink_sample_out()")

  out <- olink_all_output(my_npx, filter = filter)
  out$data[, names(out$data) != "LOD", drop = FALSE]
}
