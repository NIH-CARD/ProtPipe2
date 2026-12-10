#' Create a SummarizedExperiment Object from SomaScan Data
#'
#' @description
#' Processes SomaScan data from an ADAT object and formats it as a
#' SummarizedExperiment. Reported RFU values are preserved. Buffer-referenced
#' detection is stored separately for quality control and optional detection-rate
#' filtering.
#'
#' @param adat A SomaScan ADAT object, typically loaded using the SomaDataIO package.
#' @param condition An optional data frame containing sample metadata. This is passed to
#'   the downstream create_protdata function for integration.
#' @param filter Retained for backward compatibility. Buffer-based detection is
#'   stored in a separate logical assay and the reported RFU values are
#'   preserved. Use `filter_by_detection_rate()` to apply user-defined feature
#'   and sample thresholds.
#'
#' @return A SummarizedExperiment object formatted for use with other package functions.
#'
#' @export
#'
#' @importFrom dplyr rename
#' @importFrom magrittr %>%
#'
#' @examples
#' if (requireNamespace("SomaDataIO", quietly = TRUE)) {
#'   create_se_from_soma(SomaDataIO::example_data)
#' }
create_se_from_soma <- function(adat, condition = NULL, filter = FALSE) {
  protpipe_require_packages("SomaDataIO", feature = "create_se_from_soma()")

  soma_out <- soma_all_output(adat)
  dat <- soma_out$data
  soma_condition <- soma_out$condition
  number_samples <- soma_out$number_samples

  # combine condition with soma sample metadata
  if (!is.null(condition)) {
    if (!"SampleID" %in% names(condition)) {
      stop("SomaScan metadata must contain a 'SampleID' column.", call. = FALSE)
    }
    condition$SampleID <- as.character(condition$SampleID)
    if (anyNA(condition$SampleID) || any(!nzchar(trimws(condition$SampleID)))) {
      stop("SomaScan metadata contains missing or empty SampleID values.", call. = FALSE)
    }
    if (anyDuplicated(condition$SampleID)) {
      stop("SomaScan metadata contains duplicate SampleID values.", call. = FALSE)
    }
    soma_condition <- soma_condition %>%
      dplyr::left_join(condition, by = "SampleID")
  }

  # get intensity cols
  num_rows <- length(names(dat))
  intensity_cols <- c((num_rows-number_samples+1):num_rows)

  se <- create_se(data = dat, sample_metadata = soma_condition,
                  intensity_cols = intensity_cols, creation_method = "SomaScan")
  colnames(soma_out$detection) <- trim_names(colnames(soma_out$detection))
  attach_detection_assay(
    se, soma_out$detection,
    "A measurement is detected when its RFU is greater than or equal to the feature-specific mean buffer RFU."
  )
}

#' format soma adat into data and condition dataframes
#'
#' @param DT A SomaScan ADAT object or data frame containing SomaScan measurements.
#'
#' @return A list containing formatted `data` and `condition` data frames,
#'   `number_samples`, and a logical buffer-based `detection` matrix.
#' @export
#' @examples
#' if (requireNamespace("SomaDataIO", quietly = TRUE)) {
#'   soma_all_output(SomaDataIO::example_data)
#' }
soma_all_output <- function(DT){
  protpipe_require_packages("SomaDataIO", feature = "soma_all_output()")

  anno <- SomaDataIO::getAnalyteInfo(DT)
  DT <- data.frame(DT)
  DT_dat <- data.frame(DT)%>%
    dplyr::filter(grepl("Sample", SampleType, ignore.case = TRUE))


  #check for duplicated SampleID
  duplicate_ids <- DT_dat$SampleId[duplicated(DT_dat$SampleId) | duplicated(DT_dat$SampleId, fromLast = TRUE)]
  if(length(duplicate_ids) > 0){
    message("Removing duplicated SomaScan SampleId values: ", paste(unique(duplicate_ids), collapse = ", "))
    DT_dat <- DT_dat[!DT_dat$SampleId %in% duplicate_ids, ]
  }

  if (!nrow(DT_dat)) {
    stop("No SomaScan study samples remain after sample filtering.", call. = FALSE)
  }
  if (anyNA(DT_dat$SampleId) || any(!nzchar(trimws(as.character(DT_dat$SampleId))))) {
    stop("SomaScan SampleId contains missing or empty values.", call. = FALSE)
  }
  rownames(DT_dat) <- DT_dat$SampleId
  condition <- DT_dat %>%
    dplyr::select(-matches("seq\\.", ignore.case = TRUE))%>%
    dplyr::rename(SampleID = SampleId)
  condition$SampleID <- as.character(condition$SampleID)
  
  aptamer_cols <- grep("seq\\.", names(DT_dat), ignore.case = TRUE)
  if (!length(aptamer_cols)) {
    stop("No SomaScan aptamer columns were found.", call. = FALSE)
  }
  DT_dat <- DT_dat[, aptamer_cols, drop = FALSE] %>%
    t() %>%
    as.data.frame()

  number_samples <- length(names(DT_dat))

  if (!any(DT$SampleType == "Buffer", na.rm = TRUE)) {
    stop("No Buffer samples were found; buffer-referenced detection cannot be calculated.",
         call. = FALSE)
  }

  Buffer_mean <- DT %>%
    dplyr::filter(SampleType == "Buffer") %>%
    dplyr::select(matches("seq\\.", ignore.case = TRUE)) %>%
    dplyr::summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) %>%
    t() %>%
    as.data.frame()%>%
    {colnames(.) <- 'Buffer'; .}

  Calibrator_mean <- DT %>%
    dplyr::filter(SampleType == "Calibrator") %>%
    dplyr::select(matches("seq\\.", ignore.case = TRUE)) %>%
    dplyr::summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) %>%
    t() %>%
    as.data.frame()%>%
    {colnames(.) <- 'Calibrator'; .}

  DT_combined <- cbind(Buffer_mean, Calibrator_mean, DT_dat)
  DT_out <- merge(anno[,grep('AptName|UniProt|EntrezGeneSymbol|TargetFullName|Organism|Type',colnames(anno))], DT_combined,by.x='AptName',by.y=0)
  DT_out <- DT_out%>%
    dplyr::rename(Protein_Group= UniProt)%>%
    dplyr::rename(Genes= EntrezGeneSymbol)
  detection <- sweep(
    as.matrix(DT_out[, seq.int(ncol(DT_out) - number_samples + 1, ncol(DT_out)), drop = FALSE]),
    1, DT_out$Buffer, FUN = ">="
  )
  detection[is.na(detection)] <- FALSE
  return(list(data = DT_out, condition = condition,
              number_samples = number_samples, detection = detection))
}

Buffer_filter <- function(DT){
  DT <- as.data.frame(DT)
  DT_filter <- DT %>%
    dplyr::mutate(across(
      .cols = -c(Protein_Group, Genes, Buffer,Calibrator),  # Exclude PG_group, genes, and Buffer
      .fns = ~ ifelse(. < Buffer, NA, .)  # Apply the condition
    ))
  return(DT_filter)
}
