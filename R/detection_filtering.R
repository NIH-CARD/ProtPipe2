#' Calculate Feature- and Sample-Level Detection Rates
#'
#' Calculates detection rates from a logical assay stored in a
#' `SummarizedExperiment`. Features are evaluated across all samples first.
#' Sample rates are then calculated using only features that meet the requested
#' feature threshold. This order prevents consistently undetected features from
#' making every sample appear to have poor detection.
#'
#' @param object A `SummarizedExperiment` containing a logical detection assay.
#' @param feature_percent Minimum percentage of samples in which a feature must
#'   be detected before it is used to calculate sample detection rates.
#' @param detection_assay Name of the logical assay. Defaults to `"detected"`.
#'
#' @return A data frame with the level, identifier, and detection rate in percent.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::assays(se)$detected <-
#'   SummarizedExperiment::assay(se) > 15
#' get_detection_rates(se)
get_detection_rates <- function(object, feature_percent = 0,
                                detection_assay = "detected") {
  if (!methods::is(object, "SummarizedExperiment")) {
    stop("'object' must be a SummarizedExperiment.", call. = FALSE)
  }
  if (length(feature_percent) != 1 || !is.numeric(feature_percent) ||
      is.na(feature_percent) || feature_percent < 0 || feature_percent > 100) {
    stop("'feature_percent' must be a number between 0 and 100.", call. = FALSE)
  }
  if (nrow(object) == 0L || ncol(object) == 0L) {
    stop("Detection rates require at least one feature and sample.", call. = FALSE)
  }
  if (detection_assay %in% SummarizedExperiment::assayNames(object)) {
    detected <- as.matrix(SummarizedExperiment::assays(object)[[detection_assay]])
  } else if (identical(detection_assay, "detected")) {
    # Generic processed MS matrices do not have a platform reference. For these
    # inputs, a finite, non-missing abundance is the detection definition.
    measured <- as.matrix(SummarizedExperiment::assay(object))
    detected <- !is.na(measured) & is.finite(measured)
  } else {
    stop("Detection assay '", detection_assay, "' was not found.", call. = FALSE)
  }
  if (!is.logical(detected)) detected <- detected != 0
  detected[is.na(detected)] <- FALSE

  feature_rate <- 100 * rowMeans(detected)
  keep_features <- feature_rate >= feature_percent
  if (!any(keep_features)) {
    stop("No features meet the requested detection threshold.", call. = FALSE)
  }
  sample_rate <- 100 * colMeans(detected[keep_features, , drop = FALSE])

  feature_id <- rownames(object)
  if (is.null(feature_id)) feature_id <- as.character(seq_len(nrow(object)))
  sample_id <- colnames(object)
  if (is.null(sample_id)) sample_id <- as.character(seq_len(ncol(object)))

  rbind(
    data.frame(
      level = "Feature",
      id = feature_id,
      detection_rate = feature_rate,
      stringsAsFactors = FALSE
    ),
    data.frame(
      level = "Sample",
      id = sample_id,
      detection_rate = sample_rate,
      stringsAsFactors = FALSE
    )
  )
}

#' Filter Features and Samples by Detection Rate
#'
#' Retains features meeting a user-defined detection rate and then retains
#' samples meeting a second detection rate among those features. The primary
#' abundance assay is subset without replacing values below the platform
#' reference or imputing new values.
#'
#' @inheritParams get_detection_rates
#' @param sample_percent Minimum percentage of retained features that must be
#'   detected in a sample.
#'
#' @return A filtered `SummarizedExperiment` with its original measured values.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::assays(se)$detected <-
#'   SummarizedExperiment::assay(se) > 15
#' filter_by_detection_rate(se)
filter_by_detection_rate <- function(object, feature_percent = 10,
                                     sample_percent = 10,
                                     detection_assay = "detected") {
  if (length(sample_percent) != 1 || !is.numeric(sample_percent) ||
      is.na(sample_percent) || sample_percent < 0 || sample_percent > 100) {
    stop("'sample_percent' must be a number between 0 and 100.", call. = FALSE)
  }

  rates <- get_detection_rates(object, feature_percent, detection_assay)
  feature_rates <- rates[rates$level == "Feature", , drop = FALSE]
  sample_rates <- rates[rates$level == "Sample", , drop = FALSE]
  keep_features <- feature_rates$detection_rate >= feature_percent
  keep_samples <- sample_rates$detection_rate >= sample_percent

  if (!any(keep_samples)) stop("No samples meet the requested detection threshold.", call. = FALSE)
  filtered <- object[keep_features, keep_samples]
  filtered <- add_processing_step(filtered, list(
    name = "filter_by_detection_rate",
    parameters = list(
      feature_percent = feature_percent,
      sample_percent = sample_percent,
      detection_assay = detection_assay,
      order = "features_then_samples"
    ),
    details = c(
      paste(sum(!keep_features), "features removed;", sum(keep_features), "retained."),
      paste(sum(!keep_samples), "samples removed;", sum(keep_samples), "retained."),
      "Measured abundance values were preserved; no below-reference values were replaced or imputed."
    )
  ))
  filtered
}

#' Plot Feature- and Sample-Level Detection Rates
#'
#' @inheritParams filter_by_detection_rate
#'
#' @return A vertically arranged `ggplot` containing independent protein- and
#'   sample-level detection-rate histograms using one-percentage-point bins and
#'   the selected thresholds.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' SummarizedExperiment::assays(se)$detected <-
#'   SummarizedExperiment::assay(se) > 15
#' plot_detection_rates(se)
plot_detection_rates <- function(object, feature_percent = 10,
                                 sample_percent = 10,
                                 detection_assay = "detected") {
  rates <- get_detection_rates(object, feature_percent, detection_assay)
  feature_rates <- rates[rates$level == "Feature", , drop = FALSE]
  sample_rates <- rates[rates$level == "Sample", , drop = FALSE]

  make_histogram <- function(data, threshold, title, x_label, y_label) {
    retained <- sum(data$detection_rate >= threshold)
    removed <- sum(data$detection_rate < threshold)

    ggplot2::ggplot(data, ggplot2::aes(x = .data$detection_rate)) +
      ggplot2::geom_histogram(
        binwidth = 1, boundary = 0,
        fill = "#2e86ab", colour = "white"
      ) +
      ggplot2::geom_vline(
        xintercept = threshold,
        linetype = "dashed", colour = "#d1495b", linewidth = 0.8
      ) +
      ggplot2::scale_x_continuous(
        limits = c(0, 100), breaks = seq(0, 100, by = 20)
      ) +
      ggplot2::labs(
        title = title,
        subtitle = paste(retained, "retained;", removed, "removed"),
        x = x_label,
        y = y_label
      ) +
      ggplot2::theme_bw()
  }

  protein_plot <- make_histogram(
    feature_rates, feature_percent,
    "Protein Detection-Rate Distribution",
    "Protein detection rate (%)", "Number of proteins"
  )
  sample_plot <- make_histogram(
    sample_rates, sample_percent,
    "Sample Detection-Rate Distribution",
    "Sample detection rate (%)", "Number of samples"
  )

  combined <- ggpubr::ggarrange(
    protein_plot, sample_plot, ncol = 1, nrow = 2, align = "v"
  )
  attr(combined, "protpipe_detection_plots") <- list(
    protein = protein_plot,
    sample = sample_plot
  )
  combined
}

# Attach an aligned logical detection assay to an imported object.
attach_detection_assay <- function(object, detected, definition) {
  detected <- as.matrix(detected)
  storage.mode(detected) <- "logical"
  colnames(detected) <- make.names(colnames(detected), unique = TRUE)
  if (!identical(dim(detected), dim(object))) {
    stop("The detection matrix is not aligned with the abundance matrix.", call. = FALSE)
  }
  if (!identical(colnames(detected), colnames(object))) {
    detected <- detected[, colnames(object), drop = FALSE]
  }
  SummarizedExperiment::assays(object)[["detected"]] <- detected
  S4Vectors::metadata(object)$detection_definition <- definition
  object
}
