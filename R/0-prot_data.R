#' Create a SummarizedExperiment from Proteomics Data
#'
#' This function takes a data frame of proteomics data and its corresponding
#' sample metadata to construct a SummarizedExperiment object. It handles
#' detection of intensity columns, validation, and synchronization of metadata.
#'
#' @param data A data frame containing both protein metadata and intensity values.
#' @param sample_metadata A data frame for sample metadata. It must contain a
#'   'SampleID' column that matches the intensity column headers in 'data'. If
#'   NULL (the default), a basic metadata table is generated from the column names.
#' @param intensity_cols An optional character or numeric vector specifying which
#'   columns in 'data' are the intensity/abundance columns. If NULL, the function
#'   will attempt to autodetect them as all numeric columns.
#' @param creation_method A character string to log how the data was created
#'   (e.g., "MaxQuant_LFQ"). Stored in the object's metadata.
#'
#' @details Sample identifiers are converted to unique, syntactically valid R
#'   names. Consequently, an identifier beginning with a number receives an
#'   `X` prefix (for example, `58` becomes `X58`).
#'
#' @return A \code{SummarizedExperiment} object.
#' @export
#'
#' @examples
#' # --- Sample Data ---
#' test_data <- data.frame(
#'   ProteinID = c("P02768", "P01023", "P10636"),
#'   Gene = c("ALB", "A2M", "CALM1"),
#'   Sample_A_1 = c(10.1, 12.5, 13.2),
#'   Sample_A_2 = c(10.5, 12.8, 13.9),
#'   Sample_B_1 = c(15.2, 18.1, 19.0),
#'   Sample_B_2 = c(15.8, 18.5, 19.9)
#' )
#'
#' sample_info <- data.frame(
#'   SampleID = c("Sample_A_1", "Sample_A_2", "Sample_B_1", "Sample_B_2"),
#'   Condition = c("A", "A", "B", "B")
#' )
#'
#' # --- Function Call ---
#' se <- create_se(
#'   data = test_data,
#'   sample_metadata = sample_info
#' )
#'
#' # --- Inspect the new object ---
#' print(se)
#' SummarizedExperiment::assayNames(se)
#' head(SummarizedExperiment::rowData(se))
#' SummarizedExperiment::colData(se)
#' S4Vectors::metadata(se)
#'
create_se <- function(data, sample_metadata = NULL, intensity_cols = NULL, creation_method = "Unknown") {

  # --- 1. Initial Checks and Setup ---
  if (!is.data.frame(data)) {
    stop("The 'data' argument must be a data frame.")
  }

  # Validate input dimensions
  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("'data' must contain at least one row and one column.",
         call. = FALSE)
  }
  
  data <- as.data.frame(data)
  
  original_names <- colnames(data)
  
  data <- convert_numeric_cols(data)
  colnames(data) <- trim_names(original_names)
  
  # Reject ambiguous column identifiers
  if (anyNA(colnames(data)) ||
      any(!nzchar(trimws(colnames(data)))) ||
      anyDuplicated(colnames(data)) > 0L) {
    stop(
      "Column names must be non-empty and unique after name trimming.",
      call. = FALSE
    )
  }
  
  # Detect intensity columns when not explicitly supplied
  if (is.null(intensity_cols)) {
    message(
      "`intensity_cols` not provided. ",
      "Detecting numeric columns as intensity data."
    )
    
    intensity_cols <- which(
      vapply(data, is.numeric, logical(1))
    )
    
  } else if (is.character(intensity_cols)) {
    
    requested_cols <- intensity_cols
    
    intensity_cols <- match(
      requested_cols,
      original_names
    )
    
    unmatched <- is.na(intensity_cols)
    
    intensity_cols[unmatched] <- match(
      requested_cols[unmatched],
      colnames(data)
    )
    
    if (anyNA(intensity_cols)) {
      stop(
        "Unknown intensity columns: ",
        paste(requested_cols[is.na(intensity_cols)],
              collapse = ", "),
        call. = FALSE
      )
    }
    
  } else if (is.numeric(intensity_cols)) {
    
    if (anyNA(intensity_cols) ||
        any(!is.finite(intensity_cols)) ||
        any(intensity_cols != trunc(intensity_cols)) ||
        any(intensity_cols < 1L) ||
        any(intensity_cols > ncol(data))) {
      stop("Invalid intensity column indices.",
           call. = FALSE)
    }
    
    intensity_cols <- as.integer(intensity_cols)
    
  } else {
    
    stop(
      "'intensity_cols' must contain column names or numeric indices.",
      call. = FALSE
    )
    
  }
  
  if (length(intensity_cols) == 0L) {
    stop("No intensity columns were selected.",
         call. = FALSE)
  }
  
  if (anyDuplicated(intensity_cols) > 0L) {
    stop("Duplicate intensity columns were selected.",
         call. = FALSE)
  }
  
  # Ensure every selected intensity column is numeric
  numeric_cols <- vapply(
    data[, intensity_cols, drop = FALSE],
    is.numeric,
    logical(1)
  )
  
  if (!all(numeric_cols)) {
    stop(
      "Non-numeric intensity columns: ",
      paste(names(numeric_cols)[!numeric_cols],
            collapse = ", "),
      call. = FALSE
    )
  }
  
  # Preserve matrix dimensions for single-sample datasets
  assay_data <- as.matrix(
    data[, intensity_cols, drop = FALSE]
  )
  
  # Preserve non-intensity columns as protein metadata
  metadata_cols <- setdiff(
    seq_len(ncol(data)),
    intensity_cols
  )
  
  row_data <- S4Vectors::DataFrame(
    data[, metadata_cols, drop = FALSE]
  )

  # --- 3. Process and Synchronize Sample Metadata (colData) ---
  if (!is.null(sample_metadata)) {
    col_data <- as.data.frame(sample_metadata)

    if (!"SampleID" %in% colnames(col_data)) {
      stop("The sample_metadata file is missing the required 'SampleID' column.")
    }
    sample_ids <- trim_names(
      as.character(col_data$SampleID)
    )
    
    if (anyNA(sample_ids) ||
        any(!nzchar(trimws(sample_ids)))) {
      stop(
        "The 'SampleID' column contains missing or empty values.",
        call. = FALSE
      )
    }
    
    if (anyDuplicated(sample_ids) > 0L) {
      stop(
        "The 'SampleID' column contains duplicate values after name trimming.",
        call. = FALSE
      )
    }

    # Set rownames from the SampleID column
    rownames(col_data) <- trim_names(as.character(col_data$SampleID))
    col_data$SampleID <- NULL

    # Synchronize rownames of col_data with colnames of assay_data
    assay_colnames <- colnames(assay_data)

    # Check for mismatches
    if (!setequal(rownames(col_data), assay_colnames)) {
      warning("SampleIDs in metadata do not perfectly match intensity column names.")

      # Drop rows of col_data that are not in data
      matching_rows <- intersect(rownames(col_data), colnames(assay_data))
      dropped_rows <- setdiff(rownames(col_data), matching_rows)
      col_data <- col_data[matching_rows, , drop = FALSE]

      if (length(dropped_rows) > 0) {
        warning(
          paste(
            "Dropped metadata rows:",
            paste(dropped_rows, collapse = ", ")
          )
        )
      }
    }
    # add additional rows to col_data if they exist in data
    if (ncol(assay_data) > nrow(col_data)) {
      # Find missing columns
      missing_cols <- setdiff(colnames(assay_data), rownames(col_data))

      # Create rows with NA for the missing columns and add them to 'col_data'
      missing_rows <- data.frame(matrix(NA, nrow = length(missing_cols), ncol = ncol(col_data)))
      colnames(missing_rows) <- names(col_data)
      rownames(missing_rows) <- missing_cols

      # Add missing rows to 'col_data'
      col_data <- rbind(col_data, missing_rows)
    }

      #assay_data <- assay_data[, shared_samples, drop = FALSE]
      #col_data <- col_data[shared_samples, , drop = FALSE]

    # Reorder col_data to perfectly match the order of assay_data
    col_data <- col_data[colnames(assay_data), , drop = FALSE]

  } else {
    # If no sample_metadata is provided, create a default one
    message(
      "`sample_metadata` not provided. ",
      "Generating a basic version from column names."
    )
    col_data <- data.frame(
      row.names = colnames(assay_data),
      base_condition = gsub("_\\d+$", "", colnames(assay_data))
    )
  }

  # Always provide the sample-name grouping used by replicate-based QC. This
  # keeps the default CV grouping available even when richer sample metadata
  # was uploaded. For example, Control_1 and Control_2 both become Control.
  if (!"base_condition" %in% colnames(col_data)) {
    col_data$base_condition <- gsub("_\\d+$", "", colnames(assay_data))
  }

  # Use syntactically valid, unique R identifiers consistently in the assay and
  # sample metadata. For example, a numeric SampleID such as "58" becomes
  # "X58"; the original ID remains available in the source metadata/report.
  normalized_ids <- make.names(
    colnames(assay_data),
    unique = FALSE
  )
  
  if (anyDuplicated(normalized_ids) > 0L) {
    stop(
      "Sample IDs become duplicated after R name conversion.",
      call. = FALSE
    )
  }
  colnames(assay_data) <- make.names(colnames(assay_data), unique = TRUE)
  colnames(col_data) <- make.names(colnames(col_data), unique = TRUE)
  rownames(col_data) <- make.names(rownames(col_data), unique = TRUE)

  # --- 4. Construct the SummarizedExperiment Object ---

  # IMPORTANT: The commented-out dplyr block from your original function for
  # filtering proteins should NOT be in a constructor. That is a downstream
  # *processing step*. This function should only build the object.

  se <- SummarizedExperiment::SummarizedExperiment(
    # Assays must be in a named list. We'll call the primary data "intensities".
    assays = list(intensities = assay_data),

    # Protein metadata
    rowData = row_data,

    # Sample metadata
    colData = col_data,

    # Experiment-level metadata, a perfect place for your processing log
    metadata = list(
      creation_method = creation_method,
      processing_log = list() # Initialize the log
    )
  )

  # Some platforms report intensities that are already on the log2 scale. Olink
  # NPX is one: it is a relative log2 measure and routinely negative, so a
  # further log2() would both distort the values and produce NaN wherever
  # NPX <= -1. Recording the step here means every downstream function that
  # gates on has_step(object, "log2_transform") leaves the data alone, no
  # matter which import path built the object.
  if (isTRUE(creation_method %in% log2_scale_platforms())) {
    se <- add_processing_step(se, list(
      name = "log2_transform",
      details = paste0(
        creation_method,
        " intensities are already on the log2 scale; no transform applied."
      )
    ))
  }

  return(se)
}

#' Platforms whose intensities are already log2 scaled
#'
#' @return A character vector of `creation_method` values that must not be
#'   log2 transformed again.
#'
#' @keywords internal
#' @noRd
log2_scale_platforms <- function() {
  "Olink"
}

#' Identify Numeric Columns by Index
#'
#' @description
#' A helper function that scans a data frame and returns the integer indices
#' of the columns that contain numeric data.
#'
#' This is primarily used internally by data loading functions to automatically
#' distinguish quantitative intensity columns from metadata columns.
#'
#' @param df A `data.frame` to be scanned.
#'
#' @return An integer vector containing the column indices of all numeric
#'   columns found in the input `data.frame`.
#'
#' @keywords internal
#'
#' @export
#' @examples
#' detect_intensity_cols(data.frame(Protein = "P1", A_1 = 10))
detect_intensity_cols <- function(df) {
  which(vapply(df, is.numeric, logical(1)))
}

#' Check if a Processing Step has been Applied
#'
#' Scans an object's processing history to determine if a step with a specific
#' name has already been performed. This is useful for preventing redundant
#' operations or for enforcing a required order of preprocessing steps.
#'
#' @param object An S4 object containing a `processing` slot (list).
#' @param step_name A character string specifying the unique name of the step to
#'   check for (e.g., `"log2_transform"`).
#'
#' @return A logical value: `TRUE` if a log entry with the given `step_name`
#'   exists in the object's history, `FALSE` otherwise.
#'
#' @export
#' @examples
#' dat <- data.frame(Protein = "P1", A_1 = 10, A_2 = 12)
#' se <- create_se(dat, intensity_cols = 2:3)
#' has_step(log2_transform(se), "log2_transform")
has_step <- function(object, step_name) {
  if (length(S4Vectors::metadata(object)$processing_log) == 0) return(FALSE)

  # Get the names of all steps performed so far
  executed_steps <- vapply(S4Vectors::metadata(object)$processing_log,
                           function(x) x$name, character(1))

  return(step_name %in% executed_steps)
}

######## HELPER FUNCTIONS ####################################################################

#total proteomics############
standardize_format <- function(DT.original) {
  # Accepts an input protein group intensity data.table, whether spectronaut or DIA-NN format,
  # and restructures into one consistent style for downstream processing
  DT <- DT.original
  if("Protein.Ids" %in% colnames(DT) | "Protein.Group" %in% colnames(DT)) {
    # print("DIAnn input")
    # DT[, 'Protein.Ids' := NULL]
    # DT[, 'Protein.Names' := NULL]
    # DT[, 'First.Protein.Description' := NULL]
    data.table::setnames(DT, 'Protein.Group', 'Protein_Group')
  }
  else if('EG.PrecursorId' %in% colnames(DT)) {
    message("Spectronaut input")
    data.table::setnames(DT, 'EG.PrecursorId', 'Peptide_Sequence')
    data.table::setnames(DT, 'PG.Genes', 'Genes')
    DT <- as.data.frame(DT)
    # Use only Protein_Group and Genes
    selected_cols <- c('Peptide_Sequence','Genes',grep('raw',colnames(DT),value = TRUE))
    DT <- DT[, selected_cols]
    #as number
    DT[,grep('raw',colnames(DT))] <- as.data.frame(apply(DT[,grep('raw',colnames(DT))],2,as.numeric))
    DT <- data.table::data.table(DT)
  }
  else if('PG.ProteinGroups' %in% colnames(DT)) {
    message("Spectronaut input")
    data.table::setnames(DT, 'PG.ProteinGroups', 'Protein_Group')
    data.table::setnames(DT, 'PG.Genes', 'Genes')
    DT <- as.data.frame(DT)
    # Use only Protein_Group and Genes
    selected_cols <- c('Protein_Group','Genes',grep('PG.Quantity',colnames(DT),value = TRUE))
    DT <- DT[, selected_cols]
    #as number
    DT[,grep('PG.Quantity',colnames(DT))] <- as.data.frame(apply(DT[,grep('PG.Quantity',colnames(DT))],2,as.numeric))
    DT <- data.table::data.table(DT)
  }
  else if('Peptide Sequence' %in% colnames(DT)) {
    message("FragPipe input")
    data.table::setnames(DT, 'Gene', 'Genes')
    colnames(DT) <- gsub("\\s", "_",colnames(DT))
    # Use only Protein_Group and Genes
    DT <- as.data.frame(DT)
    selected_cols <- c('Peptide_Sequence','Genes',grep('[0-9]_Intensity',colnames(DT),value = TRUE))
    DT <- DT[, selected_cols]
    DT <- data.table::data.table(DT)
  }

  # Remove leading directories for sample names
  # e.g. /path/to/sample1.mzML -> sample1.mzML
  data.table::setnames(DT, basename(colnames(DT)))

  # Remove trailing file extensions
  extensions <- '.mzML$|.mzml$|.RAW$|.raw$|.dia$|.DIA$|_Intensity'
  extension_samplenames <-  colnames(DT)[data.table::`%like%`(colnames(DT), extensions)]
  trimmed_samplenames <- gsub(extensions, '', extension_samplenames)
  data.table::setnames(DT, extension_samplenames, trimmed_samplenames)
  return(DT[])
}

trim_names <- function(names) {
  colnames_out <- gsub(pattern="\\[.*\\] ", replacement='', x=names)   # trim leading [N]
  colnames_out <- gsub(pattern="\\..*\\.PG\\.Quantity|\\.PG\\.Quantity|\\..*Quantity.*", replacement='', x=colnames_out)   # remove suffix
  # Remove everything before the last "/" and remove extensions like .raw or .mzml
  colnames_out <- gsub(pattern=".*/", replacement='', x=colnames_out)
  colnames_out <- gsub(pattern="\\.(raw|mzML)$", replacement='', x=colnames_out)
  return(colnames_out)
}

#' Safely Convert Character Columns to Numeric Type
#'
#' @description
#' This function inspects each column of a data frame. If a character column
#' contains only values that can be interpreted as numbers (including integers,
#' decimals, scientific notation, and the strings "NA" or "NaN"), it converts
#' that entire column to the numeric type. Columns containing non-numeric
#' text are left unchanged.
#'
#' @param df A data frame whose character columns will be checked for potential
#'   conversion to numeric.
#'
#' @return The input data frame, with any eligible character columns converted
#'   to the numeric class.
#'
#' @export
#'
#' @examples
#' convert_numeric_cols(data.frame(Protein = "P1", A_1 = "10"))
convert_numeric_cols <- function(df) {

  # Regex for a valid number string (handles integers, decimals, scientific notation)
  numeric_regex <- "^[-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?$"

  df[] <- lapply(df, function(col) {
    # Only consider non-numeric (character) columns for conversion
    if (is.character(col)) {

      # Remove true R NA values and empty strings for the check.
      # We want to evaluate the actual character strings present.
      values_to_check <- col[!is.na(col) & col != ""]

      # If there are no actual strings to check, no need to convert
      if (length(values_to_check) == 0) {
        return(col)
      }

      # THE CRUCIAL CHECK:
      # Every string must either match the numeric regex OR be "NA" or "NaN".
      # We use toupper() to make the NA/NaN check case-insensitive.
      is_valid_entry <- grepl(numeric_regex, values_to_check) | toupper(values_to_check) %in% c("NA", "NAN")

      if (all(is_valid_entry)) {
        # If all entries are valid, it's safe to convert the entire column.
        # as.numeric() correctly handles the strings "NA" and "NaN".
        return(as.numeric(col))
      }
    }

    # If the column is not character or fails the check, return it unmodified.
    return(col)
  })

  return(df)
}

#create long data table
melt_intensity_table <- function(DT) {
  # Converts intensity data.table to long format
  # info_cols <- c('Protein_Group', 'Genes', 'First_Protein_Description')
  DT.long <- reshape2::melt(DT,
                  measure.vars=names(DT)[vapply(DT, is.numeric, logical(1))],
                  variable.name='Sample',
                  value.name='Intensity')
  DT.long <- data.table::data.table(DT.long)
  DT.long <- DT.long[DT.long$Intensity>0,]
  return(DT.long)
}
