#' @rdname get_pg_counts
#' @export
setMethod("get_pg_counts", "SummarizedExperiment",
          function(object){
            # get the number of protein groups per sample
            n_values <- colSums(is.finite(assay(object)))
            pgcounts <- data.frame(Sample = names(n_values), Protein_Groups = n_values)

            return(pgcounts)
          }
)

#' @rdname plot_pg_counts
#' @export
setMethod("plot_pg_counts", "SummarizedExperiment",
          function(object, condition = NULL, flagged_samples = NULL) {

            pgcounts <- get_pg_counts(object)
            if (!is.null(flagged_samples) && !is.character(flagged_samples)) {
              stop("'flagged_samples' must be a character vector.", call. = FALSE)
            }
            pgcounts$Status <- ifelse(
              pgcounts$Sample %in% flagged_samples,
              "Selected for exclusion", "Included"
            )
            pgcounts$LabelY <- pgcounts$Protein_Groups +
              (0.05 * max(pgcounts$Protein_Groups))

            pgcounts$Sample <- factor(pgcounts$Sample, levels = plot_sample_levels(object))
            # Preserve sample order
            n_samples <- nrow(pgcounts)
            if (is.null(condition)){
              if (n_samples > 20) {
                p=ggplot2::ggplot(pgcounts, ggplot2::aes(x=.data$Sample, y=.data$Protein_Groups, fill=.data$Status)) +
                  ggplot2::geom_bar(stat="identity")+
                  ggplot2::theme_classic()+
                  ggplot2::scale_fill_manual(values = c("Included"="#67a9cf", "Selected for exclusion"="#d1495b"))+
                  ggplot2::labs(fill = "Sample status",x="",y='Number of Protein Groups')+
                  ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(angle = 90))
              }
              if (n_samples <= 20) {
                p=ggplot2::ggplot(pgcounts, ggplot2::aes(x=.data$Sample, y=.data$Protein_Groups, fill=.data$Status)) +
                  ggplot2::geom_bar(stat="identity")+
                  ggplot2::theme_classic()+
                  ggplot2::scale_fill_manual(values = c("Included"="#67a9cf", "Selected for exclusion"="#d1495b"))+
                  ggplot2::labs(fill = "Sample status",x="",y='Number of Protein Groups')+
                  ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(angle = 90))+
                  ggplot2::geom_text(ggplot2::aes(label=.data$Protein_Groups, y=.data$LabelY))
              }
            }else{
              # group by condition
              condition_file <- as.data.frame(colData(object))
              if (condition %in% colnames(condition_file)){
                condition_file <- condition_file %>%
                  dplyr::mutate(Sample = rownames(condition_file)) %>%
                  dplyr::select(c(!!rlang::sym(condition), Sample))
                pgcounts <- pgcounts %>%
                  dplyr::left_join(condition_file, by = "Sample") %>%
                  dplyr::rename(Condition = !!rlang::sym(condition))  # Rename the dynamic column to 'Condition'
                pgcounts$Condition <- plot_group_factor(pgcounts$Condition)
                summary_data <- pgcounts %>%
                  dplyr::group_by(Condition) %>%
                  dplyr::summarize(mean = mean(Protein_Groups), sd = sd(Protein_Groups)) %>%
                  dplyr::arrange(Condition)
                p=ggplot2::ggplot(summary_data, ggplot2::aes(x=Condition, y=mean)) +
                  ggplot2::geom_bar(stat="identity",fill="#67a9cf", position= ggplot2::position_dodge())+
                  ggplot2::theme_classic()+
                  ggplot2::geom_errorbar(ggplot2::aes(ymin=mean-sd, ymax=mean+sd), width=.2,
                                         position=ggplot2::position_dodge(.9))+
                  ggplot2::labs(fill = "",x="",y='Number of Protein Groups')
              }else{
                stop("the selected condition does not appear in the condition file")
              }
            }
            return(p)
          }
)

#' @rdname plot_pg_intensities
#' @export
setMethod("plot_pg_intensities", "SummarizedExperiment",
          function(object) {
            assay_matrix <- as.matrix(assay(object))
            dat_long <- reshape2::melt(
              as.data.frame(assay_matrix),
              measure.vars = colnames(assay_matrix),
              variable.name = "Sample",
              value.name = "Intensity"
            )
            dat_long <- dat_long[is.finite(dat_long$Intensity), , drop = FALSE]
            log2_scaled <- has_step(object, "log2_transform")

            if (log2_scaled) {
              dat_long$DisplayIntensity <- dat_long$Intensity
              y_label <- "Log2 Protein Intensity"
            } else {
              # The log10 scale is a QC display only. It does not alter the
              # abundance matrix stored in the SummarizedExperiment.
              dat_long <- dat_long[dat_long$Intensity > 0, , drop = FALSE]
              dat_long$DisplayIntensity <- log10(dat_long$Intensity)
              y_label <- "Log10 Protein Intensity"
            }

            if (!nrow(dat_long)) {
              stop("No finite intensities are available for plotting.", call. = FALSE)
            }

            dat_long$Sample <- factor(
              dat_long$Sample,
              levels = plot_sample_levels(object)
            )
            overall_median <- stats::quantile(
              dat_long$DisplayIntensity, 0.50, na.rm = TRUE
            )
            g <- ggplot2::ggplot(
              dat_long,
              ggplot2::aes(
                x = .data$Sample,
                y = .data$DisplayIntensity
              )
            ) +
              ggplot2::geom_boxplot(
                outlier.shape = NA, fill = "#67a9cf", na.rm = TRUE
              ) +
              ggplot2::theme_classic() +
              ggplot2::labs(x = "", y = y_label) +
              ggplot2::theme(
                axis.text.x = ggplot2::element_text(
                  angle = 90, hjust = 1, vjust = 0.5
                )
              ) +
              ggplot2::geom_boxplot(width = 0.1, na.rm = TRUE) +
              ggplot2::geom_hline(
                yintercept = overall_median,
                color = "#ef8a62", linetype = "dashed"
              )

            return(g)
          }
)

#' @rdname plot_pg_intensity_density
#' @export
setMethod("plot_pg_intensity_density", "SummarizedExperiment",
          function(object) {
            assay_matrix <- as.matrix(assay(object))
            dat_long <- reshape2::melt(
              as.data.frame(assay_matrix),
              measure.vars = colnames(assay_matrix),
              variable.name = "Sample", value.name = "Intensity"
            )
            dat_long <- dat_long[is.finite(dat_long$Intensity), , drop = FALSE]
            if (has_step(object, "log2_transform")) {
              dat_long$DisplayIntensity <- dat_long$Intensity
              x_label <- "Log2 Protein Intensity"
            } else {
              dat_long <- dat_long[dat_long$Intensity > 0, , drop = FALSE]
              dat_long$DisplayIntensity <- log10(dat_long$Intensity)
              x_label <- "Log10 Protein Intensity"
            }
            if (!nrow(dat_long)) {
              stop("No finite intensities are available for plotting.", call. = FALSE)
            }
            dat_long$Sample <- factor(dat_long$Sample, levels = plot_sample_levels(object))
            ggplot2::ggplot(
              dat_long,
              ggplot2::aes(x = .data$DisplayIntensity, colour = .data$Sample)
            ) +
              ggplot2::geom_density(na.rm = TRUE) +
              ggplot2::theme_classic() +
              ggplot2::labs(x = x_label, y = "Density", colour = "Sample")
          })

#' @rdname get_CVs
#' @export
setMethod("get_CVs", "SummarizedExperiment",
          function(object, condition, min_samples = 2) {
            condition_file <- as.data.frame(colData(object))
            if (!condition %in% names(condition_file)) {
              stop("The selected condition does not appear in the condition file.")
            }
            if (!is.numeric(min_samples) || length(min_samples) != 1L ||
                !is.finite(min_samples) || min_samples < 2 ||
                min_samples != floor(min_samples)) {
              stop("min_samples must be an integer of at least 2.")
            }
            if (has_step(object, "log2_transform")) {
              stop("CV requires linear-scale intensities before log2 transformation.")
            }
            intensities <- as.matrix(assay(object))
            if (!is.numeric(intensities)) {
              stop("The assay must contain only numeric values.")
            }
            if ("protpipe_missing_mask" %in% names(SummarizedExperiment::assays(object))) {
              mask <- SummarizedExperiment::assay(object, "protpipe_missing_mask")
              intensities[mask] <- NA_real_
            }
            intensities[!is.finite(intensities)] <- NA_real_
            if (any(intensities < 0, na.rm = TRUE)) {
              stop("CV requires nonnegative linear-scale intensities.")
            }
            conds <- as.character(condition_file[[condition]])
            groups <- unique(conds[!is.na(conds) & nzchar(trimws(conds))])
            protein <- if (ncol(rowData(object))) rowData(object)[[1L]] else rownames(object)
            if (is.null(protein)) protein <- seq_len(nrow(object))
            result <- lapply(groups, function(cond) {
              idx <- which(conds == cond)
              sub_data <- intensities[, idx, drop = FALSE]
              counts <- rowSums(!is.na(sub_data))
              cvs <- rep(NA_real_, nrow(object))
              eligible <- which(counts >= min_samples)
              if (length(eligible)) {
                x <- sub_data[eligible, , drop = FALSE]
                means <- matrixStats::rowMeans2(x, na.rm = TRUE)
                sds <- matrixStats::rowSds(x, na.rm = TRUE)
                valid <- is.finite(means) & means > 0 & is.finite(sds)
                cvs[eligible[valid]] <- 100 * sds[valid] / means[valid]
                cvs[!is.finite(cvs)] <- NA_real_
              }
              if (any(counts < min_samples)) {
                message("Insufficient observations in group ", cond, ": ",
                        sum(counts < min_samples), " protein(s); CV set to NA.")
              }
              data.frame(Protein = protein, CV = cvs,
                         Condition = rep(cond, nrow(object)), stringsAsFactors = FALSE)
            })
            if (!length(result)) {
              message("No nonmissing condition groups; returning an empty CV table.")
              return(data.frame(Protein = protein[FALSE], CV = numeric(), Condition = character()))
            }
            do.call(rbind, result)
          }
)

#' @rdname plot_CVs
#' @export
setMethod("plot_CVs", "SummarizedExperiment",
          function(object, condition, plot_type = "violin", min_samples = 2) {
            plot_type <- match.arg(plot_type, choices = c("violin", "jitter"))

            cv_df <- get_CVs(object, condition, min_samples = min_samples)
            groups <- plot_group_levels(colData(object)[[condition]])
            groups <- intersect(groups, cv_df$Condition)
            cv_df <- cv_df[is.finite(cv_df$CV), , drop = FALSE]
            cv_df$Condition <- factor(cv_df$Condition, levels = groups)
            p <- ggplot2::ggplot(cv_df, ggplot2::aes(x = Condition, y = CV)) +
              ggplot2::theme_classic() +
              ggplot2::labs(x = "", y = "Coefficient of Variation (%)") +
              ggplot2::scale_x_discrete(drop = FALSE) +
              ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
            if (!nrow(cv_df)) {
              return(p + ggplot2::labs(subtitle = "No valid CV values"))
            }
            p <- p + ggplot2::geom_hline(
              yintercept = stats::median(cv_df$CV),
              color = "#ef8a62", linetype = "dashed")

            if (plot_type == "violin") {
              p <- p +
                ggplot2::geom_violin(data = cv_df[stats::ave(cv_df$CV, cv_df$Condition, FUN = length) >= 2, , drop = FALSE], fill = "#67a9cf", color = "black", trim = FALSE) +
                ggplot2::geom_boxplot(width = 0.1, outlier.shape = NA)
            } else if (plot_type == "jitter") {
              p <- p +
                ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 0.7)
            }

            return(p)
          }
)

#' @rdname get_sample_correlation
#' @export
setMethod("get_sample_correlation", "SummarizedExperiment",
          function(object, method = 'spearman', num_features = NULL) {
            dt.samples <- as.matrix(assay(object))

            if (!is.numeric(dt.samples)) {
              stop("The assay must contain only numeric values.")
            }

            if (!is.null(num_features)) {
              if (!is.numeric(num_features) || length(num_features) != 1 || is.na(num_features) || num_features < 1) {
                stop("num_features must be a single positive number.")
              }

              n_features <- min(as.integer(num_features), nrow(dt.samples))
              row_variances <- matrixStats::rowVars(dt.samples, na.rm = TRUE)
              row_variances[is.na(row_variances)] <- -Inf
              selected_rows <- order(row_variances, decreasing = TRUE)[seq_len(n_features)]
              dt.samples <- dt.samples[selected_rows, , drop = FALSE]
            }

            dt.corrs <- cor(dt.samples + 1,
                            method = method,
                            use = "pairwise.complete.obs")

            # Format correlations as 3 digits. Explicitly name the value column;
            # reshape2's matrix method does not consistently honor value.name.
            dt.corrs <- data.table::as.data.table(reshape2::melt(dt.corrs))
            data.table::setnames(dt.corrs, names(dt.corrs)[seq_len(3)], c("SampleA", "SampleB", "Spearman"))
            dt.corrs <- dt.corrs[!is.na(dt.corrs[["Spearman"]]), ]
            dt.corrs$Spearman <- round(dt.corrs$Spearman, 3)

            return(dt.corrs[])
          }
)

#' @rdname plot_correlation_heatmap
#' @export
setMethod("plot_correlation_heatmap", "SummarizedExperiment",
          function(object, order_by = NULL, label_by = NULL, num_features = NULL) {

            # --- 1. Calculate Correlation Data ---
            DT.corrs <- get_sample_correlation(object, num_features = num_features)

            # --- 2. Determine Sample Order ---
            metadata <- as.data.frame(colData(object))

            # Default order follows the assay
            sample_order <- rownames(metadata)

            if (!is.null(order_by)) {
              if (!order_by %in% names(metadata)) {
                stop("'", order_by, "' is not a valid column in the condition data.")
              }

              # -------------------------------------------------------------------- #
              # --- NEW: Smart Sorting Logic ---
              # -------------------------------------------------------------------- #
              ordering_vector <- metadata[[order_by]]

              # Attempt to extract all digits from the ordering variable
              # Empty digit strings represent missing numeric sort keys.
              digits <- gsub("\\D", "", ordering_vector)
              digits[!is.na(digits) & !nzchar(digits)] <- NA_character_
              numeric_part <- as.numeric(digits)

              # If the numeric conversion was successful (i.e., we found numbers), sort by them.
              if (is.factor(ordering_vector)) {
                sample_order <- rownames(metadata)[order(ordering_vector)]
              } else if (!all(is.na(numeric_part))) {
                cat("Numeric values detected in ordering variable. Applying natural sort.\n")
                # Order the sample names based on the extracted numeric values
                sample_order <- rownames(metadata)[order(numeric_part)]
              } else {
                # Otherwise, if no numbers were found, fall back to the default alphanumeric sort.
                cat("No numeric values detected in ordering variable. Applying alphanumeric sort.\n")
                sample_order <- rownames(metadata)[order(plot_group_factor(ordering_vector))]
              }
              # -------------------------------------------------------------------- #
            }

            # --- 3. Apply the Order to the Data ---
            DT.corrs$SampleA <- factor(DT.corrs$SampleA, levels = sample_order)
            DT.corrs$SampleB <- factor(DT.corrs$SampleB, levels = sample_order)

            # --- 4. Define Plot Aesthetics ---
            max_limit <- max(DT.corrs$Spearman)
            min_limit <- min(DT.corrs$Spearman)
            mid_limit <- round((max_limit + min_limit) / 2, 3)

            # --- 5. Create the Plot (Single, clean ggplot call) ---
            g <- ggplot2::ggplot(DT.corrs, ggplot2::aes(x = SampleA, y = SampleB, fill = Spearman)) +
              ggplot2::geom_tile(color = "white", linewidth = 0.5) +
              ggplot2::theme_classic() +
              ggplot2::scale_fill_gradient2(
                low = "skyblue", high = "tomato1", mid = "white",
                midpoint = mid_limit, limit = c(min_limit, max_limit),
                space = "Lab", breaks = c(min_limit, mid_limit, max_limit),
                name = "Spearman\nCorrelation"
              ) +
              ggplot2::theme(
                axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1, size = 10),
                axis.text.y = ggplot2::element_text(size = 10),
                axis.title = ggplot2::element_blank()
              )

            # --- 6. Conditionally Add Axis Labels ---
            if (!is.null(label_by)) {
              if (!label_by %in% names(metadata)) {
                stop("'", label_by, "' is not a valid column in the condition data.")
              }
              label_map <- setNames(as.character(metadata[[label_by]]), rownames(metadata))

              g <- g +
                ggplot2::scale_x_discrete(labels = label_map) +
                ggplot2::scale_y_discrete(labels = label_map)
            }

            return(g)
          }
)
