#' Add a Processing Step to an Object's History
#'
#' Appends a formatted log entry to the `processing` slot of an S4 object.
#' This function is intended to be used internally by preprocessing functions
#' (e.g., `log2_transform`, `impute_data`) to record their actions.
#'
#' @param object A \code{SummarizedExperiment} object with a processing_log entry in the metadata slot.
#' @param log_entry A named list containing metadata about the processing step.
#'   This list should ideally contain elements like `name`, `description`, and
#'   `parameters`.
#'
#' @return The modified object with the `log_entry` appended to its
#'   `processing_log` history.
#'
#' @keywords internal
add_processing_step <- function(object, log_entry) {
  S4Vectors::metadata(object)$processing_log <- append(
    S4Vectors::metadata(object)$processing_log,
    list(log_entry)
  )
  return(object)
}

#' Generate Markdown Report of Preprocessing Steps
#'
#' @description
#' Takes a SummarizedExperiment object with a populated `processing_log`
#' in its metadata and writes a Markdown file summarizing the preprocessing
#' steps in order.
#'
#' @param object A SummarizedExperiment object.
#' @param output_file A character string giving the name of the output Markdown file.
#'
#' @return Invisibly returns the file path to the Markdown report.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' path <- tempfile(fileext = ".md")
#' generate_preprocessing_report(se, output_file = path)
#' unlink(path)
generate_preprocessing_report <- function(object, output_file = "preprocessing_report.md") {
  if (!"SummarizedExperiment" %in% class(object)) {
    stop("Input must be a SummarizedExperiment object.")
  }

  log <- S4Vectors::metadata(object)$processing_log

  if (is.null(log) || length(log) == 0) {
    warning("No processing log found in metadata(object)$processing_log.")
    cat("# Preprocessing Report\n\nNo preprocessing steps recorded.\n", file = output_file)
    return(invisible(output_file))
  }

  # --- Build Markdown content ---
  lines <- c("# Preprocessing Report\n")
  lines <- c(lines, paste0("_Generated on ", Sys.Date(), "_\n\n"))

  for (i in seq_along(log)) {
    step <- log[[i]]

    # Step title
    step_title <- paste0("### Step ", i, ": ", step$name, "\n\n")

    # Parameters (formatted as list)
    if (!is.null(step$parameters) && length(step$parameters) > 0) {
      param_lines <- paste(
        names(step$parameters),
        ": ",
        unlist(step$parameters),
        collapse = "\n\n- "
      )
      param_lines <- paste0("- ", param_lines)
      param_lines <- c("**Parameters:\n\n", param_lines)
    } else {
      param_lines <- ""
    }

    if (!is.null(step$details) && length(step$details) > 0) {
      detail_lines <- paste(
        unlist(step$details),
        collapse = "\n\n- "
      )
      detail_lines <- paste0("- ", detail_lines)
      detail_lines <- c("**Details:\n\n", detail_lines)
    } else {
      detail_lines <- ""
    }

    # Details
    #details <- if (!is.null(step$details)) paste0( "**Details:\n\n", step$details) else ""

    lines <- c(lines,
               step_title,
               param_lines,
               detail_lines)
  }

  # --- Write Markdown file ---
  cat(paste(lines, collapse = "\n\n"), file = output_file)

  message("Preprocessing report written to: ", output_file)
  invisible(output_file)
}

### minimum intensity filtering #################################################################

#' @rdname lod_filter
#' @export
setMethod("lod_filter", signature(se = "SummarizedExperiment"),
          function(se, lod_col = "Buffer") {

            # 1. Input Validation
            # (Note: The S4 signature handles class checking, but we keep your logic as requested)
            if (!is(se, "SummarizedExperiment")) {
              stop("Input 'se' must be a SummarizedExperiment object.")
            }

            lod_values <- NULL
            source_found <- "none"

            # 2. Search in rowData (metadata for rows/proteins)
            if (lod_col %in% colnames(rowData(se))) {
              lod_values <- rowData(se)[[lod_col]]
              source_found <- "rowData"
            }
            # 3. Search in Assay Columns (specific sample acting as LOD, e.g., Buffer)
            else if (lod_col %in% colnames(se)) {
              lod_values <- assay(se, 1)[, lod_col]
              source_found <- "assay"
            }
            else {
              stop("Could not find ", lod_col,
                   " in rowData or assay columns of the SummarizedExperiment.")
            }

            # Check if lod_values is numeric
            if (!is.numeric(lod_values)) {
              stop("The values in ", lod_col,
                   " are not numeric and cannot be used for filtering.")
            }

            # 4. Apply Filter to all assays
            # We iterate through all assays in the object (e.g., counts, log-intensities)
            assay_names <- assayNames(se)
            if (is.null(assay_names)) assay_names <- paste0("assay_", seq_along(assays(se)))

            mat <- assay(se)
            mask <- mat < lod_values
            num_low <- sum(mask, na.rm = TRUE)
            mask[is.na(mask)] <- FALSE
            mat[mask] <- NA
            assay(se) <- mat

            # Log the Operation ---
            log_entry <- list(
              name = "lod_filter",
              details = paste(num_low, "proteins removed.")
            )

            object <- add_processing_step(se, log_entry)
            return(object)
          }
)

#' @rdname apply_min_intensity
#' @export
setMethod("apply_min_intensity", signature(object = "SummarizedExperiment"),
          function(object, lod) {

            if (!is.numeric(lod) || length(lod) != 1L || !is.finite(lod)) {
              stop("lod must be a finite numeric scalar.", call. = FALSE)
            }
            mat <- assay(object)
            num_low <- sum(mat < lod, na.rm = TRUE)
            mat[mat < lod] <- NA
            assay(object) <- mat

            # Log the Operation ---
            log_entry <- list(
              name = "apply_min_intensity",
              parameters = list(LOD = lod),
              details = paste(num_low, "proteins removed.")
            )

            object <- add_processing_step(object, log_entry)
            return(object)
          }
)

#' Exclude Selected Samples
#'
#' Removes explicitly selected samples while preserving all remaining assays
#' and metadata. The exclusion is recorded in the processing log.
#'
#' @param object A `SummarizedExperiment` object.
#' @param samples Character vector of sample names to exclude.
#'
#' @return A `SummarizedExperiment` without the selected samples.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' exclude_samples(se, samples = "A_1")
exclude_samples <- function(object, samples) {
  if (!methods::is(object, "SummarizedExperiment")) {
    stop("'object' must be a SummarizedExperiment.", call. = FALSE)
  }
  if (is.null(samples) || !length(samples)) return(object)
  if (!is.character(samples) || anyNA(samples)) {
    stop("'samples' must be a character vector without missing values.", call. = FALSE)
  }
  samples <- unique(samples)
  unknown <- setdiff(samples, colnames(object))
  if (length(unknown)) {
    stop("Unknown sample(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  if (length(samples) >= ncol(object)) {
    stop("At least one sample must remain after exclusion.", call. = FALSE)
  }

  filtered <- object[, !colnames(object) %in% samples, drop = FALSE]
  add_processing_step(filtered, list(
    name = "exclude_samples",
    parameters = list(samples = samples),
    details = paste(length(samples), "user-selected sample(s) removed.")
  ))
}

### outlier removal #################################################################

#' @rdname filter_proteins_by_percent
#' @export
setMethod("filter_proteins_by_percent",
          signature(object = "SummarizedExperiment", percent = "numeric"),
          function(object, percent, condition_name = NULL, mode = "global") {

            # --- 1. Input Validation ---
            if (length(percent) != 1 || !is.numeric(percent) || !is.finite(percent) || percent < 0 || percent > 100) {
              stop("'percent' must be a single numeric value between 0 and 100.", call. = FALSE)
            }

            initial_protein_count <- nrow(assay(object))
            if (initial_protein_count == 0) {
              warning("The data slot has no proteins to filter.", call. = FALSE)
              return(object)
            }

            # --- 2. Core Filtering Logic ---
            num_samples <- ncol(assay(object))
            if (num_samples == 0L) stop("No samples to filter.", call. = FALSE)

            if (!is.character(mode) || length(mode) != 1L || is.na(mode) ||
                !mode %in% c("global", "any", "all")) {
              stop("mode must be global, any, or all.", call. = FALSE)
            }
            valid <- is.finite(assay(object))
            if (mode == "global") {
              if (!is.null(condition_name)) stop("Use mode any or all with condition_name.", call. = FALSE)
              proteins_to_keep <- rowSums(valid) >= ceiling(percent / 100 * num_samples)
            } else {
              if (!is.character(condition_name) || length(condition_name) != 1L ||
                  is.na(condition_name) || !condition_name %in% names(colData(object))) {
                stop("condition_name must identify a colData column.", call. = FALSE)
              }
              groups <- as.character(colData(object)[[condition_name]])
              if (anyNA(groups) || any(!nzchar(trimws(groups)))) {
                stop("Condition contains missing or empty values.", call. = FALSE)
              }
              indices <- split(seq_len(num_samples), groups)
              meets <- lapply(indices, function(i) {
                rowSums(valid[, i, drop = FALSE]) >= ceiling(percent / 100 * length(i))
              })
              proteins_to_keep <- Reduce(if (mode == "any") `|` else `&`, meets)
            }
            message("Filtering proteins: ", mode, " mode, ", percent, "% threshold.")
            num_removed <- initial_protein_count - sum(proteins_to_keep)

            if (num_removed == 0) {
              message("All ", initial_protein_count,
                      " proteins met the criterion. No proteins were removed.")
            } else {
              message(num_removed, " out of ", initial_protein_count,
                      " proteins were removed.")
            }

            # --- 3. Subset the data and metadata slots ---
            object <- object[proteins_to_keep, ]

            # --- 4. Log the Operation ---
            log_entry <- list(
              name = "filter_proteins_by_percent",
              parameters = list(percent_threshold = percent, mode = mode, condition_name = condition_name),
              details = paste(num_removed, "proteins removed.")
            )

            object <- add_processing_step(object, log_entry)

            # --- 5. Return the modified object ---
            return(object)
          }
)

#' @rdname filter_unique_proteins
#' @export
setMethod("filter_unique_proteins",
          signature(object = "SummarizedExperiment", col = "character"),
          function(object, col = NULL) {

  # --- Input Validation ---
  if (length(col) != 1) {
    stop("'col' must be a single character string.")
  }
  if (ncol(rowData(object))==0) {
    stop("The rowData slot is empty, there is no way to find duplicates")
  }
  if (!(col %in% names(rowData(object)))) {
    stop("'", col, "' is not a valid column in the 'rowData' slot.")
  }

  if (is.null(col)) {
    col <- colnames(object@prot_meta)[1]
  }

  assay_data <- assay(object)
  missing_values <- rowSums(is.na(assay_data))
  median_intensities <- matrixStats::rowMedians(as.matrix(assay_data), na.rm = TRUE)

  # --- 2. Add Metrics to a Temporary rowData Copy ---
  # This avoids modifying the original object until the final step
  temp_rd <- rowData(object)
  temp_rd$missing_value <- missing_values
  temp_rd$median_intensity <- replace(median_intensities, is.na(median_intensities), -Inf)
  temp_rd$original_index <- seq_len(nrow(temp_rd)) # Keep track of original position

  # --- 3. Determine Indices of Rows to Keep ---
  # Use dplyr on the rowData to perform the filtering logic
  rows_to_keep_df <- as.data.frame(temp_rd) %>%
    dplyr::group_by(!!as.name(col)) %>%
    # First, filter for the minimum number of missing values within the group
    dplyr::filter(missing_value == min(missing_value)) %>%
    # Then, as a tie-breaker, filter for the highest median intensity
    dplyr::filter(median_intensity == max(median_intensity)) %>%
    # In case of a perfect tie, just take the first one
    dplyr::slice(1) %>%
    dplyr::ungroup()

  indices_to_keep <- rows_to_keep_df$original_index

  filtered_object <- object[indices_to_keep, ]

  duplicates <- nrow(object) - length(indices_to_keep)
  log_entry <- list(
    name = "filter_unique_proteins",
    parameters = list(condition = col),
    details = paste(duplicates, "proteins removed.")
  )

  filtered_object <- add_processing_step(filtered_object, log_entry)
  return(filtered_object)
})

#' @rdname filter_outlier_samples
#' @export
setMethod("filter_outlier_samples",
          signature(object = "SummarizedExperiment"),
          function(object, sds = 3){
            if (!is.numeric(sds) || length(sds) != 1L || !is.finite(sds) || sds < 0) {
              stop("sds must be a finite non-negative scalar.", call. = FALSE)
            }
            if (ncol(object) == 0L) stop("No samples to filter.", call. = FALSE)
            N_values <- colSums(is.finite(assay(object)))
            pgcounts <- data.frame(Sample = names(N_values), N = N_values)

            dat <- assay(object)
            cond <- colData(object)

            stdev <- if (length(N_values) == 1L) 0 else sd(pgcounts[,'N'])
            mean_count <- mean(pgcounts[,'N'])
            min_protein_groups <- floor(mean_count - (sds * stdev))
            max_protein_groups <- ceiling(mean_count + (sds * stdev))
            cat(paste0('INFO: Tolerating protein group counts in the range [', min_protein_groups,',',max_protein_groups,']\n'))
            low_count_samples <- as.character(pgcounts[pgcounts$N < min_protein_groups, 'Sample'])
            if(length(low_count_samples)>0){
              print("removing the following samples with low protein counts:")
              print(low_count_samples)
            }
            high_count_samples <- as.character(pgcounts[pgcounts$N > max_protein_groups, 'Sample'])
            if(length(high_count_samples)>0){
              print("removing the following samples with high protein counts:")
              print(high_count_samples)
            }

            outliers <- c(low_count_samples, high_count_samples)
            if (length(outliers) >= ncol(object)) stop("At least one sample must remain.", call. = FALSE)
            if (length(outliers) >0){
              object <- object[, !(colnames(dat) %in% outliers)]
            }
            log_entry <- list(
              name = "filter_outlier_samples",
              parameters = list(standard_deviations = sds),
              details = paste(length(outliers), "samples removed.")
            )

            object <- add_processing_step(object, log_entry)

            # --- 5. Return the modified object ---
            return(object)
          }
)

#' @rdname filter_overlap
#' @export
setMethod("filter_overlap",
          signature(object = "SummarizedExperiment", condition_name = "character"),
          function(object, condition_name) {

            # --- Input Validation ---
            if (length(condition_name) != 1) {
              stop("'condition_name' must be a single character string.")
            }
            if (!(condition_name %in% names(colData(object)))) {
              stop("'", condition_name, "' is not a valid column in the 'condition' slot.")
            }

            cat("Starting overlap analysis for condition: '", condition_name, "'\n", sep = "")

            # --- Extract data from slots ---
            cond_df <- colData(object)
            data_df <- assay(object)
            original_prots <- nrow(object)

            # Get the unique groups from the specified condition column
            if (anyNA(cond_df[[condition_name]]) ||
                any(!nzchar(trimws(as.character(cond_df[[condition_name]]))))) {
              stop("Condition contains missing or empty values.", call. = FALSE)
            }
            groups <- unique(cond_df[[condition_name]])

            # A list to store the names of present proteins for each group
            present_proteins_per_group <- list()

            # --- Logic to find present proteins for each group ---
            for (group in groups) {
              # Get the sample names belonging to the current group
              samples_in_group <- rownames(cond_df)[cond_df[[condition_name]] == group]

              # Subset the data to include only these samples
              # Use drop=FALSE to ensure it remains a data.frame even with one sample
              data_subset <- data_df[, samples_in_group, drop = FALSE]

              # Presence requires at least one finite measurement in each group.
              is_present <- rowSums(is.finite(data_subset)) > 0

              # # Get the names of the proteins that are present
              # present_protein_names <- rownames(data_subset)[is_present]

              present_proteins_per_group[[as.character(group)]] <- is_present#present_protein_names

              cat("  - Group '", group, "': Found ", sum(is_present), " present proteins.\n", sep = "")
            }

            # --- Find the intersection of all sets of proteins ---
            if (length(present_proteins_per_group) == 0) {
              stop("No groups found for the specified condition.")
            }

            # Use Reduce with intersect to find common proteins across all lists
            overlapping_proteins <- Reduce(`&`, present_proteins_per_group)

            cat("Found", sum(overlapping_proteins), "proteins present across all groups.\n")

            if (sum(overlapping_proteins) == 0) {
              warning("No overlapping proteins found. Returning an empty object.")
            }

            # --- Modify the object slots based on the overlap ---
            # Note: In R, we return a modified copy rather than modifying in-place.
            # The user will typically assign the result back to the original variable.
            object <- object[overlapping_proteins,]

            log_entry <- list(
              name = "filter_overlap",
              parameters = list(condition = condition_name),
              details = paste(original_prots - sum(overlapping_proteins), "proteins removed.")
            )

            object <- add_processing_step(object, log_entry)

            # --- 5. Return the modified object ---
            return(object)
          }
)
### Normalization #################################################################

#' @rdname z_score
#' @export
setMethod("z_score",
          signature(object = "SummarizedExperiment"),
          function(object) {
  # Transpose, scale columns (which are now proteins), and transpose back
  values <- assay(object)
  if (any(is.infinite(values))) stop("Infinite intensities are not supported.", call. = FALSE)
  scaled <- t(base::scale(t(values)))
  scaled[is.nan(scaled)] <- NA_real_
  assay(object) <- scaled
  log_entry <- list(
    name = "z_score"
  )

  object <- add_processing_step(object, log_entry)

  # --- 5. Return the modified object ---
  return(object)
})

# normalization methods

validate_normalization_centers <- function(object, centers) {
  if (!length(centers) || any(!is.finite(centers)) || any(is.infinite(assay(object)))) {
    stop("Normalization requires finite sample centers and no infinite intensities.", call. = FALSE)
  }
  if (!has_step(object, "log2_transform") && any(centers <= 0)) {
    stop("Linear-scale normalization requires positive sample centers.", call. = FALSE)
  }
}


#' @rdname median_normalize
#' @export
setMethod("median_normalize",
          signature(object = "SummarizedExperiment"),
          function(object) {
  medians <- apply(assay(object), 2, median, na.rm = TRUE) # per-sample medians
  validate_normalization_centers(object, medians)
  global_median <- median(medians, na.rm = TRUE)
  if (has_step(object, "log2_transform")) {
    assay(object) <- sweep(
      assay(object), 2, medians, function(x, m) x - m + global_median
    )
    scale_note <- "additive centering on log2 scale"
  } else {
    assay(object) <- sweep(
      assay(object), 2, medians, function(x, m) x * (global_median / m)
    )
    scale_note <- "multiplicative scaling on linear scale"
  }

  log_entry <- list(
    name = "median_normalize",
    details = paste("global median:", global_median, "-", scale_note)
  )

  object <- add_processing_step(object, log_entry)

  # --- 5. Return the modified object ---
  return(object)
})


#' @rdname mean_normalize
#' @export
setMethod("mean_normalize",
          signature(object = "SummarizedExperiment"),
          function(object) {
  means <- apply(assay(object), 2, mean, na.rm = TRUE)  # per-sample means
  validate_normalization_centers(object, means)
  global_mean <- mean(means, na.rm = TRUE)            # global mean
  if (has_step(object, "log2_transform")) {
    assay(object) <- sweep(
      assay(object), 2, means, function(x, m) x - m + global_mean
    )
    scale_note <- "additive centering on log2 scale"
  } else {
    assay(object) <- sweep(
      assay(object), 2, means, function(x, m) x * (global_mean / m)
    )
    scale_note <- "multiplicative scaling on linear scale"
  }
  log_entry <- list(
    name = "mean_normalize",
    details = paste("global mean:", global_mean, "-", scale_note)
  )

  object <- add_processing_step(object, log_entry)

  # --- 5. Return the modified object ---
  return(object)
})

### Transformation #################################################################

#' @rdname log2_transform
#' @export
setMethod(
  "log2_transform",
  signature(object = "SummarizedExperiment"),
  function(object) {
    
    # Prevent repeated log2 transformation
    if (has_step(object, "log2_transform")) {
      message(
        "The assay is already on the log2 scale. ",
        "No transformation applied."
      )
      return(object)
    }
    
    values <- assay(object)
    
    # Validate the input scale
    if (!is.numeric(values)) {
      stop(
        "Log2 transformation requires numeric intensities.",
        call. = FALSE
      )
    }
    
    if (any(is.infinite(values))) {
      stop(
        "Log2 transformation does not support infinite intensities.",
        call. = FALSE
      )
    }
    
    if (any(values < 0, na.rm = TRUE)) {
      stop(
        "Log2 transformation requires non-negative intensities on the linear scale.",
        call. = FALSE
      )
    }
    
    # Preserve the existing transformation formula
    assay(object) <- log2(values + 1)
    
    log_entry <- list(
      name = "log2_transform"
    )
    
    object <- add_processing_step(
      object,
      log_entry
    )
    
    return(object)
  }
)


### Imputation #################################################################

validate_imputation_object <- function(object) {
  if (!methods::is(object, "SummarizedExperiment")) {
    stop("'object' must be a SummarizedExperiment.", call. = FALSE)
  }
  m <- SummarizedExperiment::assay(object)
  if (!is.numeric(m)) {
    stop("The primary assay must be numeric for imputation.", call. = FALSE)
  }
  if (!nrow(m) || !ncol(m) || any(is.infinite(m))) {
    stop("Imputation requires a nonempty assay without infinite values.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_seed <- function(seed) {
  if (length(seed) != 1 || !is.numeric(seed) || is.na(seed) ||
      !is.finite(seed) || seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("'seed' must be one finite, non-negative integer.", call. = FALSE)
  }
  as.integer(seed)
}

with_protpipe_seed <- function(seed, code) {
  seed <- validate_seed(seed)
  withr::with_seed(seed, code)
}

# Preserve missingness at first imputation; aligned through SE subsetting.
record_imputation_mask <- function(object) {
  a <- SummarizedExperiment::assays(object)
  if (!"protpipe_missing_mask" %in% names(a)) {
    a[["protpipe_missing_mask"]] <- is.na(SummarizedExperiment::assay(object))
    SummarizedExperiment::assays(object) <- a
  } else if (!is.logical(a[["protpipe_missing_mask"]]) || anyNA(a[["protpipe_missing_mask"]])) {
    stop("Invalid reserved protpipe_missing_mask assay.", call. = FALSE)
  }
  object
}

impute_by_feature <- function(object, summary_function, step_name) {
  validate_imputation_object(object)
    object <- record_imputation_mask(object)
  m <- as.matrix(SummarizedExperiment::assay(object))
  total_missing <- sum(is.na(m))
  values <- apply(m, 1, function(x) {
    observed <- x[!is.na(x)]
    if (!length(observed)) NA_real_ else summary_function(observed)
  })
  missing_index <- which(is.na(m), arr.ind = TRUE)
  if (nrow(missing_index)) {
    m[missing_index] <- values[missing_index[, "row"]]
  }
  SummarizedExperiment::assay(object) <- m
  add_processing_step(object, list(
    name = step_name,
    parameters = list(replacement = sub("^impute_", "feature_", step_name)),
    details = paste(total_missing - sum(is.na(SummarizedExperiment::assay(object))), "values imputed; observed values were preserved.")
  ))
}


#' @rdname impute
#' @export
setMethod(
  "impute",
  signature(object = "SummarizedExperiment", value = "numeric"),
  function(object, value) {
    validate_imputation_object(object)
    object <- record_imputation_mask(object)
    stopifnot(length(value) == 1, is.numeric(value), is.finite(value))
    m <- assay(object)

    # NA *and* NaN are TRUE for is.na()
    total_missing <- sum(is.na(m))

    if (methods::is(m, "sparseMatrix")) {
      # Only stored entries are in @x; structural zeros stay zero
      m@x[is.na(m@x)] <- value
    } else {
      m[is.na(m)] <- value
    }

    assay(object) <- m

    log_entry <- list(
      name = "impute",
      parameters = list(fixed_value = value),
      details = paste(total_missing - sum(is.na(m)), "values imputed;", sum(is.na(m)), "remain missing.")
    )
    object <- add_processing_step(object, log_entry)

    object
  }
)

#' @rdname impute_min
#' @export
## Optional: use these if you have DelayedArray/DelayedMatrixStats installed
## library(DelayedArray)
## library(DelayedMatrixStats)
## library(matrixStats)

setMethod(
  "impute_min","SummarizedExperiment",
  function(object, alpha = 1) {
    validate_imputation_object(object)
    object <- record_imputation_mask(object)
    stopifnot(length(alpha) == 1, is.numeric(alpha), is.finite(alpha), alpha >= 0)

    m <- assay(object)

    # total NA/NaN count (is.na() treats NaN as TRUE)
    total_missing <- sum(is.na(m))

    # Row minima excluding NAs
    row_mins <- if (methods::is(m, "DelayedMatrix")) {
      protpipe_require_packages("DelayedMatrixStats", feature = "impute_min() for DelayedMatrix assays")
      # Efficient for HDF5-backed/DelayedArray
      DelayedMatrixStats::rowMins(m, na.rm = TRUE)
    } else if (is.matrix(m)) {
      # Fast for in-memory matrices
      matrixStats::rowMins(m, na.rm = TRUE)
    } else {
      # Fallback
      apply(m, 1, function(x) min(x, na.rm = TRUE))
    }

    # Scale by alpha; rows that were all-NA have +Inf — don't impute those
    impute_vals <- alpha * row_mins
    bad_rows <- !is.finite(impute_vals)  # Inf (all-NA rows) or NA
    if (any(bad_rows)) impute_vals[bad_rows] <- NA_real_

    # Replace NA/NaN per row without changing dimnames
    miss_idx <- which(is.na(m), arr.ind = TRUE)
    if (nrow(miss_idx) > 0) {
      m[miss_idx] <- impute_vals[miss_idx[,"row"]]
    }

    assay(object) <- m

    log_entry <- list(
      name = "impute_min",
      parameters = list(alpha = alpha),
      details = paste(total_missing - sum(is.na(m)), "values imputed;", sum(is.na(m)), "remain missing.")
    )
    object <- add_processing_step(object, log_entry)

    object
  }
)

#' @rdname impute_left_dist
#' @export
setMethod(
  "impute_left_dist","SummarizedExperiment",
  function(object, shift = 1.8, scale = 0.3, seed = 666, method = "sample") {
    method <- match.arg(method, c("sample", "protein"))
    validate_imputation_object(object)
    object <- record_imputation_mask(object)
    stopifnot(length(shift) == 1, length(scale) == 1,
              is.numeric(shift), is.numeric(scale), is.finite(shift), is.finite(scale))
    if (shift < 0 || scale < 0) {
      stop("'shift' and 'scale' must be non-negative.", call. = FALSE)
    }
    seed <- validate_seed(seed)

    if (!has_step(object, "log2_transform")) {
      message("No log2 scale recorded; assuming linear intensities and ",
              "applying log2(x + 1) before left-shift imputation. ",
              "Already log2-transformed inputs must be marked as such.")
      object <- log2_transform(object)
    }
    m <- assay(object)
    total_missing <- sum(is.na(m))  # counts NA and NaN

    # Fit each distribution only to the original observed values.
    eligible <- rowSums(!is.na(m)) > 0L
    m <- with_protpipe_seed(seed, {
      if (method == "protein") {
        for (i in seq_len(nrow(m))) {
          x <- m[i, ]; miss <- is.na(x)
          if (!any(miss) || sum(!miss) < 2L) next
          imp <- stats::rnorm(sum(miss), mean(x, na.rm = TRUE) - shift * stats::sd(x, na.rm = TRUE),
                              stats::sd(x, na.rm = TRUE) * scale)
          m[i, miss] <- imp
        }
      } else {
        for (j in seq_len(ncol(m))) {
          x <- m[, j]; miss <- is.na(x) & eligible
          obs <- x[!is.na(x)]
          if (!any(miss) || length(obs) < 2L || stats::sd(obs) == 0) next
          m[miss, j] <- stats::rnorm(sum(miss), mean(obs) - shift * stats::sd(obs),
                                    scale * stats::sd(obs))
        }
      }
      m
    })

    assay(object) <- m

    log_entry <- list(
      name = "impute_left_dist",
      parameters = list(shift = shift, scale = scale, seed = seed, method = method),
      details = paste(total_missing - sum(is.na(m)), "values imputed;", sum(is.na(m)), "remain missing.")
    )
    object <- add_processing_step(object, log_entry)

    object
  }
)

#' Impute Missing Values with Feature Summaries
#'
#' Replaces genuinely missing values with the mean or median of the observed
#' values for the same protein or feature. Observed values, including valid
#' negative values on log2 scales, are preserved. All-missing features remain NA. Mean and median imputation can attenuate condition-specific differences.
#'
#' @param object A `SummarizedExperiment` with a numeric primary assay.
#' @return A `SummarizedExperiment` with missing values imputed.
#' @export
#' @examples
#' dat <- data.frame(Protein = c("P1", "P2", "P3"),
#'                   A_1 = c(10, 20, 35), A_2 = c(12, NA_real_, 30),
#'                   B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
#' se <- create_se(dat, intensity_cols = 2:5)
#' impute_mean(se)
#' impute_median(se)
impute_mean <- function(object) {
  impute_by_feature(object, base::mean, "impute_mean")
}

#' @rdname impute_mean
#' @export
impute_median <- function(object) {
  impute_by_feature(object, stats::median, "impute_median")
}

#' Impute Missing Values with K Nearest Neighbors
#'
#' Uses `impute::impute.knn()` to estimate genuinely missing values from similar
#' feature profiles. The input assay is arranged as features by samples.
#'
#' @param object A `SummarizedExperiment` with a numeric primary assay.
#' @param k Number of neighboring feature profiles. Defaults to 10.
#' @param rowmax Maximum proportion of missing values allowed in a feature.
#' @param colmax Maximum proportion of missing values allowed in a sample.
#' @param maxp Maximum number of features in a recursive block.
#' @param seed Random seed recorded in the processing history. Defaults to 666.
#' @return A `SummarizedExperiment` with missing values imputed.
#' @export
#' @examples
#' if (requireNamespace("impute", quietly = TRUE)) {
#'   m <- matrix(as.numeric(seq_len(60)), nrow = 10)
#'   m[cbind(seq_len(3), seq_len(3))] <- NA_real_
#'   dat <- data.frame(Protein = paste0("P", seq_len(nrow(m))), m)
#'   names(dat)[-1] <- paste0("S", seq_len(ncol(m)))
#'   se <- create_se(dat, intensity_cols = seq.int(2, 7))
#'   impute_knn(se, k = 3, rowmax = 1, colmax = 1, seed = 17)
#' }
impute_knn <- function(object, k = 10, rowmax = 0.5, colmax = 0.8,
                       maxp = 1500, seed = 666) {
  validate_imputation_object(object)
    object <- record_imputation_mask(object)
  protpipe_require_packages("impute", feature = "impute_knn()")
  if (length(k) != 1 || !is.numeric(k) || !is.finite(k) || k < 1 || k != floor(k) || k > .Machine$integer.max) {
    stop("'k' must be one positive integer.", call. = FALSE)
  }
  for (item in list(rowmax = rowmax, colmax = colmax)) {
    if (length(item) != 1 || !is.numeric(item) || is.na(item) || item <= 0 || item > 1) {
      stop("'rowmax' and 'colmax' must be numbers in (0, 1].", call. = FALSE)
    }
  }
  if (length(maxp) != 1 || !is.numeric(maxp) || !is.finite(maxp) || maxp < 1 || maxp != floor(maxp) || maxp > .Machine$integer.max) {
    stop("'maxp' must be one positive integer.", call. = FALSE)
  }
  seed <- validate_seed(seed)
  m <- as.matrix(SummarizedExperiment::assay(object))
  total_missing <- sum(is.na(m))
  if (any(rowSums(!is.na(m)) == 0L) || any(colSums(!is.na(m)) == 0L)) {
    stop("Remove entirely missing features or samples before this imputation method.", call. = FALSE)
  }
  result <- with_protpipe_seed(seed, impute::impute.knn(
    m, k = as.integer(k), rowmax = rowmax, colmax = colmax,
    maxp = as.integer(maxp), rng.seed = seed
  )$data)
  SummarizedExperiment::assay(object) <- result
  add_processing_step(object, list(
    name = "impute_knn",
    parameters = list(k = as.integer(k), rowmax = rowmax, colmax = colmax,
                      maxp = as.integer(maxp), seed = seed),
    details = paste(total_missing - sum(is.na(SummarizedExperiment::assay(object))), "values imputed; observed values were preserved.")
  ))
}

#' Impute Missing Values with Random Forests
#'
#' Uses `missForest::missForest()` on the sample-by-feature transpose of the
#' assay. This method can be computationally intensive for large matrices.
#'
#' @param object A `SummarizedExperiment` with a numeric primary assay.
#' @param ntree Number of trees per forest. Defaults to 100.
#' @param maxiter Maximum number of imputation iterations. Defaults to 10.
#' @param seed Random seed recorded in the processing history. Defaults to 666.
#' @return A `SummarizedExperiment` with missing values imputed.
#' @export
#' @examples
#' if (requireNamespace("missForest", quietly = TRUE)) {
#'   m <- matrix(as.numeric(seq_len(60)), nrow = 10)
#'   m[cbind(seq_len(3), seq_len(3))] <- NA_real_
#'   dat <- data.frame(Protein = paste0("P", seq_len(nrow(m))), m)
#'   names(dat)[-1] <- paste0("S", seq_len(ncol(m)))
#'   se <- create_se(dat, intensity_cols = seq.int(2, 7))
#'   impute_random_forest(se, ntree = 5, maxiter = 2, seed = 17)
#' }
impute_random_forest <- function(object, ntree = 100, maxiter = 10, seed = 666) {
  validate_imputation_object(object)
    object <- record_imputation_mask(object)
  protpipe_require_packages("missForest", feature = "impute_random_forest()")
  if (length(ntree) != 1 || !is.numeric(ntree) || !is.finite(ntree) || ntree < 1 || ntree != floor(ntree) || ntree > .Machine$integer.max ||
      length(maxiter) != 1 || !is.numeric(maxiter) || !is.finite(maxiter) || maxiter < 1 || maxiter != floor(maxiter) || maxiter > .Machine$integer.max) {
    stop("'ntree' and 'maxiter' must be positive integers.", call. = FALSE)
  }
  seed <- validate_seed(seed)
  m <- as.matrix(SummarizedExperiment::assay(object))
  total_missing <- sum(is.na(m))
  if (any(rowSums(!is.na(m)) == 0L) || any(colSums(!is.na(m)) == 0L)) {
    stop("Remove entirely missing features or samples before this imputation method.", call. = FALSE)
  }
  imputed <- with_protpipe_seed(seed, {
    missForest::missForest(
      xmis = as.data.frame(t(m)),
      ntree = as.integer(ntree),
      maxiter = as.integer(maxiter),
      verbose = FALSE
    )$ximp
  })
  result <- t(as.matrix(imputed))
  dimnames(result) <- dimnames(m)
  SummarizedExperiment::assay(object) <- result
  add_processing_step(object, list(
    name = "impute_random_forest",
    parameters = list(ntree = as.integer(ntree), maxiter = as.integer(maxiter), seed = seed),
    details = paste(total_missing - sum(is.na(SummarizedExperiment::assay(object))), "values imputed; observed values were preserved.")
  ))
}

### Correction #################################################################

#' @rdname batch_correct
#' @export
setMethod("batch_correct",
          signature(object = "SummarizedExperiment", batch_variable = "character", bio_variables = "ANY"),
          function(object, batch_variable, bio_variables) {
            # --- 1. Input Validation ---
            if (!requireNamespace("limma", quietly = TRUE)) {
              stop("Please install the 'limma' package from Bioconductor.")
            }
            if (length(batch_variable) != 1) {
              stop("'batch_variable' must be a single column name.")
            }

            col_data <- colData(object)
            assay_data <- assay(object) # Use the first assay by default

            if (!batch_variable %in% colnames(col_data)) {
              stop("'", batch_variable, "' not found in colData.")
            }
            if (!is.numeric(assay_data)) {
              stop("The assay data must be numeric for batch correction.")
            }

            batch_vector <- col_data[[batch_variable]]

            if (any(is.na(batch_vector))) {
              na_samples <- colnames(object)[is.na(batch_vector)]
              stop(
                "The batch variable '", batch_variable, "' contains NA values for ",
                length(na_samples), " sample(s): ",
                paste(head(na_samples, 5), collapse = ", "),
                if (length(na_samples) > 5) paste0(" ... and ", length(na_samples) - 5, " more.") else ".",
                "\nEnsure all samples have a batch assignment before running batch correction."
              )
            }

            if (any(!nzchar(trimws(as.character(batch_vector))))) {
              stop("Batch assignments must not be blank.", call. = FALSE)
            }
            batch_vector <- factor(batch_vector)
            if (nlevels(batch_vector) < 2L) {
              stop("Batch correction requires at least two batches.", call. = FALSE)
            }
            if (any(is.infinite(assay_data)) || !nrow(assay_data)) {
              stop("Batch correction requires a nonempty assay without infinite values.", call. = FALSE)
            }
            # --- 2. Perform Batch Correction (using limma) ---

            # CASE 1: Biological variables WERE provided.
            if (!is.null(bio_variables)) {
              if (!is.character(bio_variables)) stop("'bio_variables' must be a character vector of column names.")
              if (!all(bio_variables %in% colnames(col_data))) {
                stop("One or more 'bio_variables' not found in colData.")
              }

              message("Starting batch correction...")
              message("  - Preserving biological variables: ", paste(bio_variables, collapse=", "))

              # Coerce to data.frame for model.matrix compatibility
              design_df <- as.data.frame(col_data)
              if (!length(bio_variables) || anyDuplicated(bio_variables) ||
                  batch_variable %in% bio_variables ||
                  anyNA(design_df[, bio_variables, drop = FALSE])) {
                stop("Biological variables must be distinct, complete and exclude the batch variable.", call. = FALSE)
              }
              bio_df <- design_df[, bio_variables, drop = FALSE]
              design_matrix <- stats::model.matrix(~ ., data = bio_df)
              batch_design <- stats::model.matrix(~ batch_vector)[, -1L, drop = FALSE]
              combined <- cbind(design_matrix, batch_design)
              if (qr(combined)$rank < ncol(combined)) {
                stop("Batch and biological variables are confounded or the design is rank deficient.", call. = FALSE)
              }

              corrected_data <- limma::removeBatchEffect(
                x = assay_data,
                batch = batch_vector,
                design = design_matrix
              )

              # CASE 2: Biological variables were NOT provided.
            } else {
              message("Starting batch correction...")
              message("  - No biological variables provided; protecting the intercept. Biological confounding cannot be assessed.")

              corrected_data <- limma::removeBatchEffect(
                x = assay_data,
                batch = batch_vector
              )
            }

            # --- 3. Update and Return the Object ---

            # Replace the primary assay, preserving the existing API.
            dimnames(corrected_data) <- dimnames(assay_data)
            assay(object) <- corrected_data

            # Log the operation
            log_entry <- list(
              name = "batch_corrected",
              parameters = list(batch_variable = batch_variable, bio_variables = bio_variables)
            )

            # Assuming 'add_processing_step' is your helper that works with metadata()
            object <- add_processing_step(object, log_entry)

            return(object)
          }
)
