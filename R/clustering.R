#' @describeIn get_PCs Method for SummarizedExperiment objects.
#' @export
setMethod("get_PCs", "SummarizedExperiment",
          function(object, condition) {

            # --- 1. Data Preparation ---
            # Use the first assay by default
            data_for_pca <- assay(object)

            # Stop if data contains missing values
            if (ncol(data_for_pca) < 2L || nrow(data_for_pca) < 2L) stop("PCA requires at least two samples and two features.")
            if (any(is.infinite(data_for_pca))) stop("PCA requires finite values.")
            if (anyNA(data_for_pca)) {
              stop("Missing values (NA) found. Please impute before running PCA.")
            }

            # Transpose the data so that samples are rows and proteins are columns
            pca_data_transposed <- t(data_for_pca)

            # Filter out proteins (now columns) with zero variance
            variances <- apply(pca_data_transposed, 2, var)
            pca_data_filtered <- pca_data_transposed[, variances > 1e-9, drop = FALSE]

            if (ncol(pca_data_filtered) < 2) {
              stop("Not enough features with variance to perform PCA.")
            }

            # --- 2. PCA and Output Formatting ---
            pca <- stats::prcomp(pca_data_filtered, center = TRUE, scale. = TRUE)

            # Format the variance summary table
            pca_summary <- data.table::as.data.table(t(summary(pca)$importance), keep.rownames = TRUE)
            data.table::setnames(pca_summary, c('component','stdv','percent','cumulative'))
            pca_summary$percent <- round(pca_summary$percent * 100, digits = 2)

            # Format the principal components data frame
            # Keep every available component so callers can select any valid
            # pair (for example, PC3 versus PC7) rather than being limited to
            # the first five components.
            pca_df <- as.data.frame(pca$x)
            pca_df$Sample <- rownames(pca_df)

            # Add the condition information
            if (is.na(condition)) {
              pca_df$Condition <- gsub('_[0-9]+$', '', rownames(pca_df))
            } else {
              if (!condition %in% colnames(colData(object))) {
                stop("'", condition, "' not found in colData(object).")
              }
              # Match condition info to the PCA results
              pca_df$Condition <- colData(object)[pca_df$Sample, condition]
            }

            # --- 3. Return the List ---
            out <- list(
              summary = pca_summary,
              components = pca_df
            )

            # Note: Logging is omitted here as we are not returning the SE object
            return(out)
          }
)



#' @describeIn plot_PCs Method for SummarizedExperiment objects.
#' @export
setMethod("plot_PCs", "SummarizedExperiment",
          function(object, condition, pc_x, pc_y) {

            # Step 1: Call the calculation method to get PCA results
            pca_results <- get_PCs(object, condition = condition)

            pca_df <- pca_results$components
            pca_df$Condition <- plot_group_factor(pca_df$Condition)
            pca_summary <- pca_results$summary

            # Check if the requested PCs are available
            if (!pc_x %in% names(pca_df)) stop("X-axis component not found:", pc_x)
            if (!pc_y %in% names(pca_df)) stop("Y-axis component not found:", pc_y)

            # Step 2: Dynamically create axis labels with variance explained
            percent_x <- pca_summary[pca_summary$component == pc_x, ]$percent
            percent_y <- pca_summary[pca_summary$component == pc_y, ]$percent

            xlab_text <- paste0(pc_x, " (", percent_x, "%)")
            ylab_text <- paste0(pc_y, " (", percent_y, "%)")

            # Step 3: Create the plot
            # Use the .data pronoun for tidy evaluation of string variable names
            p <- ggplot2::ggplot(
              pca_df,
              ggplot2::aes(
                x = .data[[pc_x]], y = .data[[pc_y]],
                color = .data$Condition,
                text = paste0(
                  "Sample: ", .data$Sample,
                  "<br>Group: ", .data$Condition
                )
              )
            ) +
              ggplot2::geom_point(size = 4, alpha = 0.8) +
              ggplot2::xlab(xlab_text) +
              ggplot2::ylab(ylab_text) +
              ggplot2::theme_classic() +
              ggplot2::labs(
                title = "PCA of Samples",
                color = if(!is.na(condition)) condition else "Condition"
              )

            return(p)
          }
)

#' @describeIn plot_hierarchical_cluster Method for SummarizedExperiment objects.
#' @export
setMethod("plot_hierarchical_cluster", "SummarizedExperiment",
          function(object, dist_method, hclust_method) {

            # --- 1. Data Preparation ---
            cluster_data <- assay(object)

            # Check for missing values; this is critical.
            if (ncol(cluster_data) < 2L) stop("Clustering requires at least two samples.")
            if (any(is.infinite(cluster_data))) stop("Clustering requires finite values.")
            if (any(is.na(cluster_data))) {
              stop("Missing values (NA) found. Please impute data before clustering.")
            }

            # Filter rows that are all zero to avoid issues with distance calculations
            cluster_data <- cluster_data[rowSums(abs(cluster_data)) > 0, , drop = FALSE]
            if (!nrow(cluster_data)) stop("No nonzero features remain for clustering.")

            # --- 2. Perform Clustering ---

            # Calculate distance matrix on samples (columns need to be transposed)
            dist_mat <- stats::dist(t(cluster_data), method = dist_method)

            # Perform hierarchical clustering
            hc_cluster <- stats::hclust(dist_mat, method = hclust_method)

            # --- 3. Generate Plot ---
            p <- ggdendro::ggdendrogram(hc_cluster, rotate = TRUE) +
              ggplot2::labs(
                title = "Hierarchical Clustering of Samples",
                y = "Distance",
                x = "Sample"
              )

            return(p)
          }
)

#' @describeIn get_umap Method for SummarizedExperiment objects.
#' @export
setMethod("get_umap", "SummarizedExperiment",
          function(object, condition, neighbors, seed = NULL, ...) {
            # --- 1. Input Validation and Data Prep ---
            if (!requireNamespace("umap", quietly = TRUE)) stop("Please install the 'umap' package.")

            umap_data <- assay(object)

            if (length(neighbors) != 1L || !is.numeric(neighbors) || !is.finite(neighbors) ||
                neighbors != floor(neighbors) || neighbors < 2 || neighbors >= ncol(umap_data)) {
              stop("neighbors must be an integer from 2 to the number of samples minus one.")
            }
            if (any(is.infinite(umap_data))) stop("UMAP requires finite values.")
            if (any(is.na(umap_data))) {
              stop("Missing values (NA) found. Please impute data before running UMAP.")
            }

            umap_data <- umap_data[rowSums(abs(umap_data), na.rm = TRUE) > 0, , drop = FALSE]
            if (!nrow(umap_data)) stop("No nonzero features remain for UMAP.")

            # --- 2. Run UMAP ---
            dots <- list(...)
            if (length(dots)) stop("Additional UMAP arguments are not supported; use neighbors and seed.")
            run_umap <- function() umap::umap(t(umap_data), n_neighbors = neighbors)
            umap_result <- if (is.null(seed)) run_umap() else with_protpipe_seed(seed, run_umap())

            # --- 3. Format Output ---
            umap_df <- data.table::as.data.table(umap_result$layout, keep.rownames = TRUE)
            data.table::setnames(umap_df, c('Sample', 'UMAP1', 'UMAP2'))

            if (is.na(condition)) {
              umap_df$Condition <- gsub('_[0-9]+$', '', umap_df$Sample)
            } else {
              if (!condition %in% names(colData(object))) {
                stop("'", condition, "' not found in the condition slot.")
              }
              # Safely get condition data, ensuring row order matches
              umap_df$Condition <- colData(object)[[condition]]
            }

            return(umap_df)
          }
)

#' @describeIn plot_umap Method for SummarizedExperiment objects.
#' @export
setMethod("plot_umap", "SummarizedExperiment",
          function(object, condition, neighbors, seed = NULL, ...) {

            # Step 1: Call the calculation method to get UMAP coordinates.
            # Forward reserved arguments so get_umap can reject unsupported options.
            umap_df <- get_umap(
              object = object,
              condition = condition,
              neighbors = neighbors, seed = seed, ...
            )

            umap_df$Condition <- plot_group_factor(umap_df$Condition)
            # Step 2: Create the plot
            p <- ggplot2::ggplot(
              umap_df,
              ggplot2::aes(
                x = .data$UMAP1, y = .data$UMAP2,
                color = .data$Condition,
                text = paste0(
                  "Sample: ", .data$Sample,
                  "<br>Group: ", .data$Condition
                )
              )
            ) +
              ggplot2::geom_point(size = 4, alpha = 0.8) +
              ggplot2::theme_classic() +
              ggplot2::labs(
                title = "UMAP of Samples",
                color = if(!is.na(condition)) condition else "Condition"
              )

            return(p)
          }
)








