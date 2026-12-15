# Natural sorting without converting digit runs to floating-point numbers.
natural_display_order <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  if (!length(x)) return(x)
  keys <- vapply(x, function(value) {
    tokens <- regmatches(value, gregexpr("[0-9]+|[^0-9]+", value))[[1L]]
    paste(vapply(tokens, function(token) {
      if (!grepl("^[0-9]+$", token)) return(tolower(token))
      digits <- sub("^0+", "", token)
      if (!nzchar(digits)) digits <- "0"
      paste0("\001", sprintf("%010d", nchar(digits)), digits, "\001")
    }, character(1)), collapse = "")
  }, character(1), USE.NAMES = FALSE)
  x[order(keys, seq_along(x), method = "radix")]
}

# Internal plotting helpers; never modify analysis metadata.
plot_group_levels <- function(x) {
  observed <- unique(as.character(x[!is.na(x)]))
  if (is.factor(x)) intersect(levels(x), observed) else natural_display_order(observed)
}

plot_group_factor <- function(x) {
  factor(as.character(x), levels = plot_group_levels(x))
}

plot_protein_labels <- function(x, ids) {
  labels <- vapply(as.character(x), function(value) {
    if (is.na(value)) return("")
    parts <- trimws(strsplit(value, ";", fixed = TRUE)[[1L]])
    paste(unique(parts[nzchar(parts)]), collapse = ";")
  }, character(1), USE.NAMES = FALSE)
  labels[!nzchar(labels)] <- ids[!nzchar(labels)]
  make.unique(labels)
}

plot_sample_levels <- function(object) {
  ids <- colnames(object)
  specified <- S4Vectors::metadata(object)$protpipe_display_sample_order
  if (!is.null(specified)) return(unique(c(intersect(specified, ids), ids)))
  natural_display_order(ids)
}
