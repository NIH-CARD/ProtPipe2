# Summarize original missingness for the samples in a binary contrast.
protpipe_binary_missingness <- function(object, data, control, treatment) {
  mask <- SummarizedExperiment::assays(object)[["protpipe_missing_mask"]]
  n <- nrow(data)
  if (is.null(mask)) {
    oc <- ot <- ic <- it <- rep(NA_integer_, n)
  } else {
    if (!is.logical(mask) || anyNA(mask)) stop("Invalid original missingness mask.")
    finite <- is.finite(as.matrix(data))
    oc <- rowSums(!mask[, control, drop = FALSE] & finite[, control, drop = FALSE])
    ot <- rowSums(!mask[, treatment, drop = FALSE] & finite[, treatment, drop = FALSE])
    ic <- rowSums(mask[, control, drop = FALSE] & finite[, control, drop = FALSE])
    it <- rowSums(mask[, treatment, drop = FALSE] & finite[, treatment, drop = FALSE])
  }
  pattern <- ifelse(oc == 0 & ot == 0, "neither_detected",
                    ifelse(oc == 0, "treatment_only",
                           ifelse(ot == 0, "control_only", "both_detected")))
  data.frame(n_observed_control = oc, n_observed_treatment = ot,
             detection_rate_control = oc / length(control),
             detection_rate_treatment = ot / length(treatment),
             n_imputed_control = ic, n_imputed_treatment = it,
             missingness_pattern = pattern,
             imputation_dependent = (oc == 0 & ic > 0) | (ot == 0 & it > 0),
             row.names = rownames(data))
}

# Validate model metadata before constructing a design matrix.
protpipe_de_design <- function(formula, data) {
  if (anyNA(data) || any(vapply(data, function(x) {
    if (is.numeric(x)) any(!is.finite(x)) else any(!nzchar(trimws(as.character(x))))
  }, logical(1)))) {
    stop("Model metadata contains missing, blank or non-finite values.", call. = FALSE)
  }
  data <- droplevels(data)
  design <- stats::model.matrix(formula, data = data)
  if (nrow(design) != nrow(data) || qr(design)$rank < ncol(design)) {
    stop("Model design is rank deficient; check confounded covariates.", call. = FALSE)
  }
  if (nrow(design) <= ncol(design)) {
    stop("Model design has no residual degrees of freedom.", call. = FALSE)
  }
  design
}

#' Helper function to filter out sparse proteins
#'
#' @param DT_limma Matrix or data frame of intensities with samples as columns.
#' @param control_samples Character vector of control sample column names.
#' @param treatment_samples Character vector of treatment sample column names.
#' @param alpha Minimum fraction of non-missing values required within a group.
#'
#' @return A logical vector marking the rows that pass the sparsity filter.
#'
#' @keywords internal
#' @noRd
filter_features <- function(DT_limma, control_samples, treatment_samples, alpha){
  n_treatment <- length(treatment_samples)
  n_control <- length(control_samples)
  if (n_treatment>3&n_control>3) {
    # Drop rows (protein groups) with > 50% missingness in samples
    DT_limma$missing_value <- apply(DT_limma, 1, function(x) sum(x==0))
    DT_limma$missing_value_c <- apply(DT_limma[,control_samples], 1, function(x) sum(x==0))
    DT_limma$missing_value_t <- apply(DT_limma[,treatment_samples], 1, function(x) sum(x==0))
    DT_limma <- DT_limma[!(DT_limma$missing_value_t >(n_treatment * alpha)&DT_limma$missing_value_t < n_treatment),]
    DT_limma <- DT_limma[!(DT_limma$missing_value_c >(n_control * alpha)&DT_limma$missing_value_c <n_control),]
    DT_limma <- DT_limma[DT_limma$missing_value != (n_treatment+n_control),]
    DT_limma[,grep('missing_value',colnames(DT_limma))]=NULL
  } else{
    # Drop rows (protein groups) with missingness in samples
    DT_limma$missing_value <- apply(DT_limma, 1, function(x) sum(x==0))
    DT_limma$missing_value_c <- apply(DT_limma[,control_samples], 1, function(x) sum(x==0))
    DT_limma$missing_value_t <- apply(DT_limma[,treatment_samples], 1, function(x) sum(x==0))
    DT_limma <- DT_limma[DT_limma$missing_value_t %in% c(0,n_treatment),]
    DT_limma <- DT_limma[DT_limma$missing_value_c %in% c(0,n_control),]
    DT_limma <- DT_limma[DT_limma$missing_value != (n_treatment+n_control),]
    DT_limma[,grep('missing_value',colnames(DT_limma))]=NULL
  }
  return(DT_limma)

}

#' @describeIn do_limma_binary Method for SummarizedExperiment objects.
#' @export
setMethod("do_limma_binary", "SummarizedExperiment",
          function(object, condition, treatment_group, control_group, covariates) {
            # -- prepare assay data --
            meta_cols <- names(rowData(object))
            if (ProtPipe2::has_step(object, "log2_transform")) {
              data <- assay(object) %>% as.data.frame()
            } else {
              object <- ProtPipe2::log2_transform(object)
              data <- assay(object) %>% as.data.frame()
            }
            if (anyNA(data)) stop("Missing values detected. Please impute before running limma.")

            DT <- cbind(rowData(object), data) %>% as.data.frame()
            meta <- colData(object) %>% as.data.frame()

            # -- check condition column --
            if (!(condition %in% colnames(meta))) {
              stop("`condition` must be a column name in colData(object).")
            }
            # -- ensure groups are different --
            if (treatment_group == control_group) {
              stop("Treatment group and control group must be different.")
            }

            # -- covariate check: must not include the grouping variable --
            if (!is.null(covariates) && condition %in% covariates) {
              stop("Covariates cannot include the grouping variable used for treatment/control.")
            }

            # -- extract sample groups --
            groups <- meta[[condition]]
            if (!(treatment_group %in% groups && control_group %in% groups)) {
              stop("Both treatment and control groups must exist in `condition`.")
            }

            treatment_samples <- rownames(meta)[which(!is.na(groups) & groups == treatment_group)]
            control_samples <- rownames(meta)[which(!is.na(groups) & groups == control_group)]

            if (length(treatment_samples) == 0 || length(control_samples) == 0) {
              stop("Treatment or control group has no valid samples after removing missing metadata.")
            }

            if (length(treatment_samples) < 2 || length(control_samples) < 2) {
              stop("Each group must contain at least 2 samples.")
            }

            missing_samples <- setdiff(c(treatment_samples, control_samples), colnames(DT))
            if (length(missing_samples) > 0) {
              stop(
                paste(
                  "These samples were found in colData but not in assay data:",
                  paste(missing_samples, collapse = ", ")
                )
              )
            }

            DT_limma <- DT[, c(treatment_samples, control_samples), drop = FALSE]

            # -- build design matrix --
            group_list <- factor(c(rep("treatment", length(treatment_samples)),
                                   rep("control",   length(control_samples))),
                                 levels = c("control", "treatment"))

            design_df <- data.frame(group = group_list)
            rownames(design_df) <- c(treatment_samples, control_samples)

            # add covariates if provided
            if (!is.null(covariates)) {
              for (cov in covariates) {
                if (!(cov %in% colnames(meta))) {
                  stop("Covariate ", cov, " not found in colData(object).")
                }
                design_df[[cov]] <- meta[rownames(design_df), cov]
              }
            }

            limma_design <- protpipe_de_design(~ 0 + ., design_df)
            colnames(limma_design) <- make.names(colnames(limma_design))
            if (anyDuplicated(colnames(limma_design))) stop("Model coefficient names collide after sanitization.")

            # -- contrast matrix --
            cont.matrix <- limma::makeContrasts(grouptreatment - groupcontrol, levels = limma_design)

            # -- limma pipeline --
            fit <- limma::lmFit(DT_limma, limma_design)
            fit2 <- limma::contrasts.fit(fit, cont.matrix)
            fit2 <- limma::eBayes(fit2, trend = TRUE)

            result_limma <- limma::topTable(fit2, coef = 1, n = Inf)
            result_limma <- merge(DT[, c(meta_cols, treatment_samples, control_samples)],
                                  result_limma, by.x = 0, by.y = 0)
            missingness <- protpipe_binary_missingness(object, data, control_samples, treatment_samples)
            if (any(names(missingness) %in% names(result_limma))) stop("Reserved DE missingness column name collision.")
            result_limma <- cbind(result_limma, missingness[match(result_limma$Row.names, rownames(missingness)), , drop = FALSE])
            result_limma$Row.names <- NULL

            # sort by adjusted p-value then effect size
            result_limma_sorted <- result_limma[order(result_limma$adj.P.Val, -abs(result_limma$logFC)), ]
            return(result_limma_sorted)
          })

#' @describeIn do_t_test_binary Method for SummarizedExperiment objects.
#' @export
setMethod("do_t_test_binary", "SummarizedExperiment",
          function(object, condition, treatment_group, control_group, covariates) {
            meta_cols <- names(rowData(object))
            if (ProtPipe2::has_step(object, "log2_transform")) {
              data <- assay(object) %>% as.data.frame()
            } else {
              object <- ProtPipe2::log2_transform(object)
              data <- assay(object) %>% as.data.frame()
            }
            if (anyNA(data)) stop("Missing values detected. Please impute before running t-tests.")

            DT <- cbind(rowData(object), data) %>% as.data.frame()
            meta <- colData(object) %>% as.data.frame()

            if (!(condition %in% colnames(meta))) {
              stop("`condition` must be a column name in colData(object).")
            }
            if (treatment_group == control_group) {
              stop("Treatment group and control group must be different.")
            }
            if (!is.null(covariates) && condition %in% covariates) {
              stop("Covariates cannot include the grouping variable used for treatment/control.")
            }

            groups <- meta[[condition]]
            if (!(treatment_group %in% groups && control_group %in% groups)) {
              stop("Both treatment and control groups must exist in `condition`.")
            }

            treatment_samples <- rownames(meta)[which(!is.na(groups) & groups == treatment_group)]
            control_samples <- rownames(meta)[which(!is.na(groups) & groups == control_group)]

            if (length(treatment_samples) < 2 || length(control_samples) < 2) {
              stop("Each group must contain at least 2 samples.")
            }

            selected_samples <- c(treatment_samples, control_samples)
            feature_ids <- rownames(object)
            test_data <- as.matrix(DT[, selected_samples, drop = FALSE])
            if (is.null(feature_ids) || length(feature_ids) != nrow(test_data)) {
              feature_ids <- seq_len(nrow(test_data))
            }

            if (length(covariates)) {
              stop("Covariate-adjusted comparisons require do_limma_binary(); use covariates = NULL for Welch t-tests.", call. = FALSE)
            }

            test_results <- lapply(seq_len(nrow(test_data)), function(i) {
              treat_vals <- as.numeric(test_data[i, treatment_samples])
              ctrl_vals <- as.numeric(test_data[i, control_samples])

              tt <- tryCatch(stats::t.test(treat_vals, ctrl_vals), error = function(e) {
                if (!grepl("essentially constant", conditionMessage(e), fixed = TRUE)) stop(e)
                list(statistic = NA_real_, p.value = NA_real_)
              })
              data.frame(
                Row.names = feature_ids[i],
                logFC = mean(treat_vals) - mean(ctrl_vals),
                AveExpr = mean(c(treat_vals, ctrl_vals)),
                t = unname(tt$statistic),
                P.Value = tt$p.value,
                B = NA_real_,
                stringsAsFactors = FALSE
              )
            })

            result_ttest <- do.call(rbind, test_results)
            result_ttest$adj.P.Val <- stats::p.adjust(result_ttest$P.Value, method = "BH")

            result_ttest <- merge(
              DT[, c(meta_cols, treatment_samples, control_samples), drop = FALSE],
              result_ttest,
              by.x = 0,
              by.y = "Row.names"
            )
            missingness <- protpipe_binary_missingness(object, data, control_samples, treatment_samples)
            if (any(names(missingness) %in% names(result_ttest))) stop("Reserved DE missingness column name collision.")
            result_ttest <- cbind(result_ttest, missingness[match(result_ttest$Row.names, rownames(missingness)), , drop = FALSE])
            result_ttest$Row.names <- NULL

            result_ttest_sorted <- result_ttest[order(result_ttest$adj.P.Val, -abs(result_ttest$logFC)), ]
            return(result_ttest_sorted)
          })

#' @describeIn do_anova Method for SummarizedExperiment objects.
#' @export
setMethod("do_anova", "SummarizedExperiment",
          function(object, condition, covariates = NULL) {
            # -- prepare assay data --
            meta_cols <- names(rowData(object))
            if (ProtPipe2::has_step(object, "log2_transform")) {
              data <- assay(object) %>% as.data.frame()
            } else {
              object <- ProtPipe2::log2_transform(object)
              data <- assay(object) %>% as.data.frame()
            }
            if (anyNA(data)) stop("Missing values detected. Please impute before running ANOVA.")

            DT <- cbind(rowData(object), data) %>% as.data.frame()
            meta <- colData(object) %>% as.data.frame()

            # -- check condition column --
            if (!(condition %in% colnames(meta))) {
              stop("`condition` must be a column name in colData(object).")
            }

            # -- covariate checks --
            if (!is.null(covariates) && condition %in% covariates) {
              stop("Covariates cannot include the grouping variable used for `condition`.")
            }
            if (!is.null(covariates)) {
              for (cov in covariates) {
                if (!(cov %in% colnames(meta))) {
                  stop("Covariate ", cov, " not found in colData(object).")
                }
              }
            }

            # -- extract samples with a non-missing group label --
            groups_raw <- meta[[condition]]
            keep <- !is.na(groups_raw)
            samples <- rownames(meta)[keep]
            groups <- factor(as.character(groups_raw[keep]))

            n_groups <- nlevels(groups)
            if (n_groups == 2) {
              stop(
                "`condition` has exactly 2 groups. Use `do_limma_binary()` for two-group comparisons instead of `do_anova()`."
              )
            }
            if (n_groups < 3) {
              stop("`condition` must have at least 3 distinct groups to run an ANOVA.")
            }

            group_counts <- table(groups)
            if (any(group_counts < 2)) {
              stop(
                paste(
                  "Each group must contain at least 2 samples. Too few samples in:",
                  paste(names(group_counts)[group_counts < 2], collapse = ", ")
                )
              )
            }

            missing_samples <- setdiff(samples, colnames(DT))
            if (length(missing_samples) > 0) {
              stop(
                paste(
                  "These samples were found in colData but not in assay data:",
                  paste(missing_samples, collapse = ", ")
                )
              )
            }

            DT_anova <- DT[, samples, drop = FALSE]

            # -- build cell-means design matrix (one coefficient per group) --
            design_df <- data.frame(group = groups)
            rownames(design_df) <- samples

            if (!is.null(covariates)) {
              for (cov in covariates) {
                design_df[[cov]] <- meta[samples, cov]
              }
            }

            limma_design <- protpipe_de_design(~ 0 + ., design_df)
            colnames(limma_design) <- make.names(colnames(limma_design))
            if (anyDuplicated(colnames(limma_design))) stop("Model coefficient names collide after sanitization.")

            # -- contrasts: every non-reference group vs. the first (alphabetical) level --
            # This tests the same omnibus null (all group means equal) regardless of
            # which level is used as the reference; the choice only affects which
            # per-group logFC columns are reported, not the F-statistic or p-value.
            group_coefs <- make.names(paste0("group", levels(groups)))
            reference_coef <- group_coefs[1]
            contrast_strings <- paste0(group_coefs[-1], "-", reference_coef)
            names(contrast_strings) <- paste0(levels(groups)[-1], " - ", levels(groups)[1])

            cont.matrix <- limma::makeContrasts(contrasts = contrast_strings, levels = limma_design)
            colnames(cont.matrix) <- names(contrast_strings)

            # -- limma pipeline: moderated F-test across all group contrasts --
            fit <- limma::lmFit(DT_anova, limma_design)
            fit2 <- limma::contrasts.fit(fit, cont.matrix)
            fit2 <- limma::eBayes(fit2, trend = TRUE)

            result_anova <- limma::topTable(fit2, coef = seq_len(ncol(cont.matrix)), n = Inf)
            result_anova <- merge(DT[, c(meta_cols, samples)], result_anova, by.x = 0, by.y = 0)
            result_anova$Row.names <- NULL

            # sort by adjusted p-value then omnibus F-statistic
            result_anova_sorted <- result_anova[order(result_anova$adj.P.Val, -result_anova$F), ]
            return(result_anova_sorted)
          })

#' @describeIn do_comparison_continuous Method for SummarizedExperiment objects.
#' @export
setMethod("do_comparison_continuous", "SummarizedExperiment",
          function(object, condition) {

            # -- Prepare assay data --
            meta_cols <- names(rowData(object))
            if (ProtPipe2::has_step(object, "log2_transform")) {
              data <- assay(object) %>% as.data.frame()
            } else {
              object <- ProtPipe2::log2_transform(object)
              data <- assay(object) %>% as.data.frame()
            }

            if (anyNA(data))
              stop("Missing values detected. Please impute before running correlation analysis.")

            DT <- cbind(rowData(object), data) %>% as.data.frame()
            meta <- colData(object) %>% as.data.frame()

            # -- Check condition column --
            if (!(condition %in% colnames(meta))) {
              stop("`condition` must be a column name in colData(object).")
            }

            # -- Condition must be numeric --
            if (!is.numeric(meta[[condition]])) {
              stop("For continuous outcome, `condition` must be numeric.")
            }

            # -- Run Spearman correlations for each protein --
            cor_results <- apply(data, 1, function(x) {
              # Spearman tests may warn about ties; preserve the existing
              # automatic exact/asymptotic p-value selection.
              test <- suppressWarnings(cor.test(x, meta[[condition]], method = "spearman"))
              c(rho = unname(test$estimate), pval = test$p.value)
            })

            cor_df <- as.data.frame(t(cor_results)) %>%
              dplyr::rename(P.Value = pval)
            cor_df$protein <- rownames(cor_df)

            # -- Add adjusted p-values --
            cor_df$adj.P.Val <- p.adjust(cor_df$P.Value, method = "BH")

            # -- Merge with metadata (if needed) --
            cor_df <- merge(DT, cor_df, by.x = "row.names", by.y = "protein", all.x = TRUE)
            cor_df$Row.names <- NULL
            # -- Sort by adjusted p-value (then by |rho|) --
            cor_df_sorted <- cor_df[order(cor_df$adj.P.Val, -abs(cor_df$rho)), ]

            return(cor_df_sorted)
          })

#' @describeIn do_linear_model Method for SummarizedExperiment objects.
#' @export
setMethod("do_linear_model", "SummarizedExperiment",
          function(object, predictor, covariates = NULL) {
            if (!predictor %in% colnames(colData(object))) {
              stop("`predictor` must be a column name in colData(object).", call. = FALSE)
            }
            if (!is.numeric(colData(object)[[predictor]])) {
              stop("`predictor` must be numeric for do_linear_model().", call. = FALSE)
            }
            if (!is.null(covariates)) {
              missing_covariates <- setdiff(covariates, colnames(colData(object)))
              if (length(missing_covariates)) {
                stop("Covariate(s) not found in colData(object): ",
                     paste(missing_covariates, collapse = ", "), call. = FALSE)
              }
              if (predictor %in% covariates) {
                stop("`predictor` cannot also be included in `covariates`.", call. = FALSE)
              }
            }

            if (!has_step(object, "log2_transform")) {
              object <- log2_transform(object)
            }
            values <- as.matrix(assay(object))
            if (anyNA(values)) {
              stop("Missing values detected. Please impute before running a linear model.", call. = FALSE)
            }

            sample_data <- as.data.frame(colData(object))
            sample_data$.protpipe_predictor <- sample_data[[predictor]]
            design_columns <- c(".protpipe_predictor", covariates)
            complete <- stats::complete.cases(sample_data[, design_columns, drop = FALSE])
            if (sum(complete) < 3) {
              stop("At least three samples with complete model metadata are required.", call. = FALSE)
            }
            design <- protpipe_de_design(
              stats::reformulate(design_columns),
              data = sample_data[complete, , drop = FALSE]
            )
            values <- values[, complete, drop = FALSE]
            fit <- limma::eBayes(limma::lmFit(values, design), trend = TRUE)
            result <- limma::topTable(
              fit, coef = ".protpipe_predictor", number = Inf, sort.by = "P"
            )
            result <- cbind(
              as.data.frame(rowData(object))[rownames(result), , drop = FALSE],
              result
            )
            result <- result[order(result$adj.P.Val, -abs(result$logFC)), , drop = FALSE]
            rownames(result) <- NULL
            result
          })










#' Plot a Volcano Plot for Differential Expression Results
#'
#' This function generates a volcano plot based on log fold changes (logFC) and
#' adjusted p-values from differential expression analysis. It highlights genes
#' that pass the specified thresholds for logFC and FDR (false discovery rate).
#' Optionally, it can label genes of interest or the top up/downregulated genes.
#'
#' @param DT.original A data frame containing the differential expression results.
#'        It should have columns `logFC` (log fold change) and `adj.P.Val` (adjusted p-value).
#' @param label_col The column name (as a string) used for labeling genes in the plot. Default is `NULL`.
#'        If `NULL`, the function will select the first column of `DT.original` for labeling.
#' @param lfc_threshold A numeric value representing the threshold for log fold change (default is 1).
#'        Genes with logFC greater than or equal to this value are labeled as "UP",
#'        and genes with logFC less than or equal to the negative of this value are labeled as "DOWN".
#' @param fdr_threshold A numeric value representing the false discovery rate (FDR) threshold (default is 0.01).
#'        Genes with an adjusted p-value greater than or equal to this threshold will be labeled as "Others".
#' @param labelgene A character vector of gene names to be labeled in the plot (default is `NULL`).
#'        If provided, only these genes will be labeled in the plot.
#' @param adj A boolean. Set to true to use adj.P.val for the y axis (default) and false to
#'        use P.value.
#' Zero p-values are bounded at the smallest positive normal double for plotting only.
#' @return A `ggplot2` object representing the volcano plot.
#' @export
#'
#' @examples
#' de <- data.frame(Genes = c("P1", "P2", "P3"),
#'                  logFC = c(2, -2, 0), adj.P.Val = c(0.001, 0.002, 0.5))
#' plot_volcano(de)
plot_volcano <- function(DT.original, label_col = NULL, lfc_threshold=1, fdr_threshold=0.01, labelgene=NULL, adj = TRUE) {

  if(is.null(label_col)){
    label_col = names(DT.original)[1]
  }

  DT <- as.data.frame(DT.original)

  # 1. Determine which column to use based on the 'adj' parameter
  target_p_col <- if(adj) "adj.P.Val" else "P.Value"

  # Check if column exists to prevent crashing
  if(!target_p_col %in% names(DT)) stop("Column ", target_p_col, " not found in input data.")

  if (!is.numeric(DT$logFC) || !is.numeric(DT[[target_p_col]]) || !label_col %in% names(DT)) {
    stop("Expected numeric logFC and p-values and an existing label column.")
  }
  if (any(DT[[target_p_col]] < 0 | DT[[target_p_col]] > 1, na.rm = TRUE)) stop("P-values must be in [0, 1].")
  # Set initial group to 'Others' and update based on thresholds
  DT <- DT %>%
    dplyr::mutate(Group = 'Others',
                  Group = dplyr::if_else(logFC >= lfc_threshold, 'UP', Group),
                  Group = dplyr::if_else(logFC <= -lfc_threshold, 'DOWN', Group),
                  # 2. Use .data[[target_p_col]] to dynamically access the p-value column
                  Group = dplyr::if_else(.data[[target_p_col]] >= fdr_threshold, 'Others', Group),
                  labeltext = '')

  # If labelgene is provided, update labeltext accordingly
  if (!is.null(labelgene)) {
    DT <- DT %>%
      dplyr::mutate(labeltext = dplyr::if_else(!!rlang::sym(label_col) %in% labelgene, as.character(!!rlang::sym(label_col)), labeltext))
  } else{
    # Select top 5 genes for UP and DOWN groups
    up_rows <- which(DT$Group == "UP")
    sorted_up_indices <- up_rows[order(DT$logFC[up_rows], decreasing = TRUE)]
    top_up_indices <- head(sorted_up_indices, 5)

    down_rows <- which(DT$Group == "DOWN")
    sorted_down_indices <- down_rows[order(DT$logFC[down_rows], decreasing = FALSE)]
    top_down_indices <- head(sorted_down_indices, 5)

    top_indices <- c(top_up_indices, top_down_indices)
    DT$labeltext[top_indices] <- as.character(DT[[label_col]][top_indices])
  }

  # plot
  # 3. Updated y mapping to use the dynamic column
  g <- ggplot2::ggplot(DT, ggplot2::aes(x = logFC, y = -log10(pmax(.data[[target_p_col]], .Machine$double.xmin)))) +
    ggplot2::geom_point(ggplot2::aes(color = Group)) +
    ggplot2::scale_color_manual(breaks = c("DOWN", "Others", "UP"),
                                values = c("#67a9cf", "#969696", "#ef8a62")) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom") +
    ggrepel::geom_label_repel(
      data = DT,
      ggplot2::aes(label = labeltext),
      size = 5,
      max.overlaps = Inf,
      box.padding = grid::unit(0.35, "lines"),
      point.padding = grid::unit(0.3, "lines")) +
    ggplot2::geom_hline(yintercept = -log10(fdr_threshold), linetype = "dashed") +
    ggplot2::geom_vline(xintercept = lfc_threshold, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = -lfc_threshold, linetype = "dashed") +
    ggplot2::theme_classic() +
    # 4. Optional: Update label so you know what you are looking at
    ggplot2::ylab(paste0("-log10(", target_p_col, ")"))+
    ggplot2::xlab(paste0("log2FC"))

  if ("imputation_dependent" %in% names(DT) && any(DT$imputation_dependent %in% TRUE)) {
    g <- g + ggplot2::geom_point(data = DT[DT$imputation_dependent %in% TRUE, , drop = FALSE],
      shape = 1, size = 3, stroke = 0.8) +
      ggplot2::labs(caption = "Outlined points: at least one group entirely imputed.")
  }
  return(g)
}


#' Plot a Volcano Plot for Correlation Results
#'
#' This function generates a volcano plot based on the correlation coefficient rho and
#' adjusted p-values. It highlights genes
#' that pass the specified thresholds for rho and FDR (false discovery rate).
#' Optionally, it can label genes of interest or the top up/downregulated genes.
#'
#' @param DT.original A data frame containing the correlation results.
#'        It should have columns `rho` and `adj.P.Val` (or `P.Value` when `adj = FALSE`).
#' @param label_col The column name (as a string) used for labeling genes in the plot. Default is `NULL`.
#'        If `NULL`, the function will select the first column of `DT.original` for labeling.
#' @param rho_threshold A numeric value representing the threshold for rho (default is 0.35).
#'        Features with rho greater than or equal to this value are labeled as "Positive",
#'        and genes with logFC less than or equal to the negative of this value are labeled as "Negative".
#' @param fdr_threshold A numeric value representing the false discovery rate (FDR) threshold (default is 0.01).
#'        Genes with an adjusted p-value greater than or equal to this threshold will be labeled as "Others".
#' @param labelgene A character vector of gene names to be labeled in the plot (default is `NULL`).
#'        If provided, only these genes will be labeled in the plot.
#' @param adj A boolean. Set to true to use adj.P.Val for the y axis (default) and false to
#'        use P.Value.
#' Zero p-values are bounded at the smallest positive normal double for plotting only.
#' @return A `ggplot2` object representing the volcano plot.
#' @export
#'
#' @examples
#' de <- data.frame(Genes = c("P1", "P2", "P3"),
#'                  rho = c(0.8, -0.7, 0), adj.P.Val = c(0.001, 0.002, 0.5))
#' plot_correlation_volcano(de)
plot_correlation_volcano <- function(DT.original, label_col = NULL, rho_threshold = 0.35, fdr_threshold = 0.01, labelgene = NULL, adj = TRUE) {

  # 1. Select the column to use based on the 'adj' parameter
  target_p_col <- if (adj) "adj.P.Val" else "P.Value"

  if(is.null(label_col)){
    label_col = names(DT.original)[1]
  }

  DT <- as.data.frame(DT.original)

  if (!is.numeric(DT$rho) || !is.numeric(DT[[target_p_col]]) || !label_col %in% names(DT)) {
    stop("Expected numeric rho and p-values and an existing label column.")
  }
  if (any(DT[[target_p_col]] < 0 | DT[[target_p_col]] > 1, na.rm = TRUE)) stop("P-values must be in [0, 1].")
  # 2. Update Grouping logic to use the dynamic 'target_p_col'
  # We use .data[[target_p_col]] to access the column by string name within dplyr
  DT <- DT %>%
    dplyr::mutate(Group = 'Others',
                  Group = dplyr::if_else(rho >= rho_threshold, "Positive", Group),
                  Group = dplyr::if_else(rho <= -rho_threshold, "Negative", Group),
                  Group = dplyr::if_else(.data[[target_p_col]] >= fdr_threshold, 'Others', Group),
                  labeltext = '')

  # If labelgene is provided, update labeltext accordingly
  if (!is.null(labelgene)) {
    DT <- DT %>%
      dplyr::mutate(labeltext = dplyr::if_else(!!rlang::sym(label_col) %in% labelgene, as.character(!!rlang::sym(label_col)), labeltext))
  } else {
    # Select top 5 genes for UP and DOWN groups
    up_rows <- which(DT$Group == "Positive")
    sorted_up_indices <- up_rows[order(DT$rho[up_rows], decreasing = TRUE)]
    top_up_indices <- head(sorted_up_indices, 5)

    down_rows <- which(DT$Group == "Negative")
    sorted_down_indices <- down_rows[order(DT$rho[down_rows], decreasing = FALSE)]
    top_down_indices <- head(sorted_down_indices, 5)

    top_indices <- c(top_up_indices, top_down_indices)
    DT$labeltext[top_indices] <- as.character(DT[[label_col]][top_indices])
  }

  # 3. Plot update:
  # - Y-axis uses the dynamic column
  # - Added labs(y=...) to change the label text
  g <- ggplot2::ggplot(DT, ggplot2::aes(x = rho, y = -log10(pmax(.data[[target_p_col]], .Machine$double.xmin)))) +
    ggplot2::geom_point(ggplot2::aes(color = Group)) +
    ggplot2::scale_color_manual(breaks = c("Negative", "Others", "Positive"),
                                values = c("#67a9cf", "#969696", "#ef8a62")) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom") +
    ggrepel::geom_label_repel(
      data = DT,
      ggplot2::aes(label = labeltext),
      size = 5,
      max.overlaps = Inf,
      box.padding = grid::unit(0.35, "lines"),
      point.padding = grid::unit(0.3, "lines")) +
    ggplot2::geom_hline(yintercept = -log10(fdr_threshold), linetype = "dashed") +
    ggplot2::geom_vline(xintercept = rho_threshold, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = -rho_threshold, linetype = "dashed") +
    ggplot2::labs(y = paste0("-log10(", target_p_col, ")")) + # Dynamic Label
    ggplot2::theme_classic()
  return(g)
}


# Resolve candidate sets without arbitrarily selecting an ambiguous gene.
resolve_olink_entrez <- function(uniprot, symbol) {
  uniprot <- unique(uniprot[!is.na(uniprot) & nzchar(uniprot)])
  symbol <- unique(symbol[!is.na(symbol) & nzchar(symbol)])
  shared <- intersect(uniprot, symbol)
  if (length(uniprot) == 1L && (!length(symbol) || length(shared)))
    return(c(id = uniprot, status = "uniprot"))
  if (length(shared) == 1L) return(c(id = shared, status = "symbol_resolved"))
  if (!length(uniprot) && length(symbol) == 1L)
    return(c(id = symbol, status = "symbol_fallback"))
  c(id = NA_character_, status = if (!length(c(uniprot, symbol))) "unmapped" else "ambiguous_or_conflicting")
}

map_protein_entrez <- function(DE, org, gene_col, uniprot_col) {
  DE <- as.data.frame(DE)
  if (!all(c(gene_col, uniprot_col) %in% names(DE))) stop("Mapping columns not found.")
  tokens <- function(x) lapply(strsplit(ifelse(is.na(x), "", as.character(x)), "[;,[:space:]]+"), trimws)
  u <- if (is.null(uniprot_col)) rep(list(character()), nrow(DE)) else tokens(DE[[uniprot_col]])
  # Olink import stores assay labels in Genes, not a list of gene symbols.
  # Match the complete label only; never interpret individual label words as genes.
  g <- if ("OlinkID" %in% names(DE) && gene_col %in% c("Genes", "Assay")) {
    lapply(trimws(ifelse(is.na(DE[[gene_col]]), "", as.character(DE[[gene_col]]))), identity)
  } else tokens(DE[[gene_col]])
  lookup <- function(x, type) {
    keys <- intersect(unique(unlist(x)), AnnotationDbi::keys(org, keytype = type))
    if (!length(keys)) return(list())
    AnnotationDbi::mapIds(org, keys = keys, column = "ENTREZID", keytype = type, multiVals = "list")
  }
  um <- lookup(u, "UNIPROT")
  gm <- lookup(g, "SYMBOL")
  candidates <- function(x, mapping) {
    ids <- unique(as.character(unlist(mapping[intersect(x, names(mapping))])))
    ids[!is.na(ids) & nzchar(ids)]
  }
  uc <- lapply(u, candidates, mapping = um)
  gc <- lapply(g, candidates, mapping = gm)
  resolved <- vapply(seq_len(nrow(DE)), function(i) {
    # Multiple explicitly annotated genes must not be collapsed by a partial match.
    if (length(gc[[i]]) > 1L && length(unique(g[[i]][nzchar(g[[i]])])) > 1L)
      return(c(id = NA_character_, status = "ambiguous_or_conflicting"))
    # Distinguish multiple accessions with distinct targets from a single ambiguous accession.
    per_accession <- lapply(unique(u[[i]]), candidates, mapping = um)
    nonempty <- Filter(length, per_accession)
    if (length(nonempty) > 1L && !length(Reduce(intersect, nonempty)))
      return(c(id = NA_character_, status = "ambiguous_or_conflicting"))
    resolve_olink_entrez(uc[[i]], gc[[i]])
  }, character(2))
  DE$ENTREZID <- unname(resolved[1, ])
  DE$entrez_mapping_status <- unname(resolved[2, ])
  DE$uniprot_entrez_candidates <- vapply(uc, paste, character(1), collapse = ";")
  DE$symbol_entrez_candidates <- vapply(gc, paste, character(1), collapse = ";")
  DE
}

#' Add Entrez Gene IDs to a Data Frame
#'
#' @description Maps protein accessions and gene symbols to unique Entrez IDs.
#' Original feature rows and annotations are retained, including unresolved rows.
#' @param DE A data frame containing protein-level results.
#' @param org An organism annotation database object.
#' @param gene_col Column containing gene symbols.
#' @param uniprot_col Optional UniProt column. NULL detects PG.ProteinGroups
#'   or Protein_Group when present. Otherwise only symbols are used.
#' @details Semicolon, comma and whitespace delimit identifiers. UniProt is
#'   preferred, with unique SYMBOL fallback or disambiguation. For Olink rows
#'   identified by OlinkID, Genes and Assay labels are matched only as complete
#'   strings, not split into words. Supply a verified gene-symbol column via
#'   gene_col when available. Explicitly
#'   conflicting multi-gene targets are excluded from gene-level enrichment.
#' @return A data frame with ENTREZID, mapping status and candidate columns.
#'   Unresolved features retain NA IDs; no feature rows are removed.
#'
#' @export
#'
#' @importFrom dplyr inner_join
#'
#' @examples
#' add_entrez(data.frame(Genes = c("TP53", "EGFR"),
#'                       Protein_Group = c("P04637", "P00533")))
add_entrez <- function(DE, org = org.Hs.eg.db::org.Hs.eg.db, gene_col = "Genes", uniprot_col = NULL) {
  if (!gene_col %in% names(DE)) stop("Gene column not found: ", gene_col)
  if (is.null(uniprot_col)) {
    detected <- intersect(c("PG.ProteinGroups", "Protein_Group"), names(DE))
    if (length(detected)) uniprot_col <- detected[1L]
  }
  map_protein_entrez(DE, org, gene_col, uniprot_col)
}

#' Read a Custom Ontology File
#'
#' @description
#' Reads a user-supplied ontology into the `TERM2GENE` and optional `TERM2NAME`
#' structures required by `clusterProfiler::enricher()` and
#' `clusterProfiler::GSEA()`.
#'
#' Supported formats are:
#' - GMT files, where each line is `term`, `name`, then one or more gene IDs
#' - Delimited text files (`csv` or `tsv`) with either:
#'   - 2 columns: `term`, `gene`
#'   - 3 columns: `term`, `name`, `gene`
#'
#' Gene identifiers in uploaded ontologies must match the identifiers used for
#' enrichment. In the ProtPipe Shiny app, this currently means Entrez gene IDs.
#'
#' @param file Path to a `.gmt`, `.csv`, or `.tsv` ontology file.
#'
#' @return A named list with `term2gene` and `term2name`.
#' @export
#' @examples
#' path <- tempfile(fileext = ".gmt")
#' writeLines("TERM_A\tTerm A\t101\t102", path)
#' read_ontology(path)
#' unlink(path)
read_ontology <- function(file) {
  ext <- tolower(tools::file_ext(file))

  if (ext == "gmt") {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[nzchar(lines)]

    parsed <- lapply(lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]])
    parsed <- parsed[lengths(parsed) >= 3]

    if (length(parsed) == 0) {
      stop("The ontology file did not contain any valid GMT records.")
    }

    term2gene <- do.call(rbind, lapply(parsed, function(x) {
      data.frame(term = x[[1]], gene = x[-c(1, 2)], stringsAsFactors = FALSE)
    }))
    term2name <- unique(do.call(rbind, lapply(parsed, function(x) {
      data.frame(term = x[[1]], name = x[[2]], stringsAsFactors = FALSE)
    })))
  } else if (ext %in% c("csv", "tsv")) {
    sep <- if (ext == "csv") "," else "\t"
    dat <- data.table::fread(file, sep = sep, data.table = FALSE)

    if (ncol(dat) < 2) {
      stop("Delimited ontology files must contain at least 2 columns.")
    }

    if (ncol(dat) == 2) {
      term2gene <- dat[, seq_len(2), drop = FALSE]
      colnames(term2gene) <- c("term", "gene")
      term2name <- NULL
    } else {
      term2gene <- dat[, c(1, 3), drop = FALSE]
      colnames(term2gene) <- c("term", "gene")
      term2name <- unique(dat[, seq_len(2), drop = FALSE])
      colnames(term2name) <- c("term", "name")
    }
  } else {
    stop("Unsupported ontology format. Use .gmt, .csv, or .tsv.")
  }

  term2gene <- unique(term2gene[!is.na(term2gene$term) & !is.na(term2gene$gene), , drop = FALSE])
  if (nrow(term2gene) == 0) {
    stop("The ontology file did not contain any valid term-to-gene mappings.")
  }

  if (!is.null(term2name)) {
    term2name <- unique(term2name[!is.na(term2name$term) & !is.na(term2name$name), , drop = FALSE])
    if (nrow(term2name) == 0) {
      term2name <- NULL
    }
  }

  list(term2gene = term2gene, term2name = term2name)
}

# Apply BH filtering to the full backend result; q-values are descriptive only.
filter_enrichment_bh <- function(result, cutoff) {
  if (!is.numeric(cutoff) || length(cutoff) != 1L ||
      !is.finite(cutoff) || cutoff < 0 || cutoff > 1) {
    stop("enrich_pvalue must be a number between 0 and 1.")
  }
  if (is.null(result)) return(NULL)
  tab <- result@result
  if (is.null(tab) || nrow(tab) == 0L) return(NULL)
  keep <- is.finite(tab$p.adjust) & tab$p.adjust <= cutoff
  result@result <- tab[keep, , drop = FALSE]
  if (methods::is(result, "enrichResult")) {
    result@pvalueCutoff <- 1
    # Use a permissive numeric cutoff: some backends replace NA with
    # their default q-value threshold when coercing to a data.frame.
    result@qvalueCutoff <- 1
  }
  if (nrow(result@result) == 0L) return(NULL)
  result
}

#' Run Over-Representation Analysis for Custom Gene Sets
#'
#' @description
#' A thin wrapper around `clusterProfiler::enricher()` for user-supplied gene
#' sets represented as `TERM2GENE` and optional `TERM2NAME` tables.
#'
#' @param gene_id A character vector of significant gene IDs.
#' @param all_gene_vector A character vector containing the background universe.
#' @param term2gene A two-column data frame with term IDs in the first column and
#'   gene IDs in the second.
#' @param term2name An optional two-column data frame with term IDs and readable
#'   term names.
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to `1`. Q-values are not used for filtering.
#'
#' @return An `enrichResult` object, or `NULL` if no terms are enriched.
#' @export
#' @examples
#' universe <- as.character(seq_len(20))
#' sets <- data.frame(term = rep(c("A", "B"), each = 10),
#'                    gene = universe)
#' enrich_terms(universe[seq_len(10)], universe, sets)
enrich_terms <- function(gene_id, all_gene_vector, term2gene, term2name = NULL, enrich_pvalue = 1) {
  protpipe_require_packages("clusterProfiler", feature = "enrich_terms()")

  enrichment <- tryCatch({
    clusterProfiler::enricher(
      gene = gene_id,
      universe = unique(all_gene_vector),
      TERM2GENE = term2gene,
      TERM2NAME = term2name,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1
    )
  }, error = function(e) {
    warning("Custom enrichment failed: ", conditionMessage(e))
    return(NULL)
  })

  enrichment <- filter_enrichment_bh(enrichment, enrich_pvalue)
  if (!is.null(enrichment) && !is.null(enrichment@result) && nrow(enrichment@result) > 0) {
    return(enrichment)
  }

  NULL
}

#' Run GSEA for Custom Gene Sets
#'
#' @description
#' A thin wrapper around `clusterProfiler::GSEA()` for user-supplied gene sets
#' represented as `TERM2GENE` and optional `TERM2NAME` tables.
#'
#' @param gene_list A named numeric vector of ranked genes.
#' @param term2gene A two-column data frame with term IDs in the first column and
#'   gene IDs in the second.
#' @param term2name An optional two-column data frame with term IDs and readable
#'   term names.
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to `1`.
#'
#' @return A `gseaResult` object, or `NULL` if no terms are enriched.
#' @export
#' @examples
#' universe <- as.character(seq_len(20))
#' sets <- data.frame(term = rep(c("A", "B"), each = 10),
#'                    gene = universe)
#' ranks <- stats::setNames(c(seq(2, 1.1, length.out = 10),
#'                           seq(-1.1, -2, length.out = 10)), universe)
#' withr::with_seed(17, gse_terms(ranks, sets))
gse_terms <- function(gene_list, term2gene, term2name = NULL, enrich_pvalue = 1) {
  protpipe_require_packages("clusterProfiler", feature = "gse_terms()")

  enrichment <- tryCatch({
    clusterProfiler::GSEA(
      geneList = gene_list,
      TERM2GENE = term2gene,
      TERM2NAME = term2name,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      verbose = FALSE
    )
  }, error = function(e) {
    warning("Custom GSEA failed: ", conditionMessage(e))
    return(NULL)
  })

  enrichment <- filter_enrichment_bh(enrichment, enrich_pvalue)
  if (!is.null(enrichment) && !is.null(enrichment@result) && nrow(enrichment@result) > 0) {
    return(enrichment)
  }

  NULL
}

has_valid_gsea_ranking <- function(gene_list) {
  stats <- as.numeric(gene_list)
  stats <- stats[is.finite(stats)]

  if (length(stats) < 2) {
    return(FALSE)
  }

  if (length(unique(stats)) < 2) {
    return(FALSE)
  }

  if (!any(stats > 0) || !any(stats < 0)) {
    return(FALSE)
  }

  TRUE
}

sanitize_gsea_ranking <- function(gene_list) {
  stats <- as.numeric(gene_list)
  ids <- names(gene_list)

  keep <- !is.na(stats) & is.finite(stats) & !is.na(ids) & nzchar(ids)
  stats <- stats[keep]
  ids <- ids[keep]

  if (length(stats) == 0) {
    return(stats::setNames(numeric(0), character(0)))
  }

  out <- vapply(split(stats, ids), stats::median, numeric(1))
  out <- sort(out, decreasing = TRUE)
  out
}

has_enrichment_signal <- function(stats) {
  stats <- as.numeric(stats)
  stats <- stats[is.finite(stats)]

  if (length(stats) == 0) {
    return(FALSE)
  }

  length(unique(stats)) > 1 && any(stats != 0)
}


#' Perform Gene Ontology (GO) Over-Representation Analysis (ORA)
#'
#' @description A wrapper around clusterProfiler::enrichGO to perform ORA to
#' find enriched GO terms (Biological Process, Molecular Function, Cellular Component).
#'
#' @param gene_id A character vector of significant Entrez gene IDs to test.
#' @param all_gene_vector A character vector of all background (universe) Entrez
#'   gene IDs against which to test.
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to 1. Q-values are not used for filtering.
#' @param org An organism annotation database (e.g., org.Hs.eg.db).
#' @param ont GO ontology to test. One of `"BP"`, `"MF"`, `"CC"`, or `"ALL"`.
#'
#' @return An enrichResult object if the analysis is successful and finds
#'   enriched terms, otherwise NULL.
#'
#' @export
#'
#' @examples
#' \donttest{
#' genes <- c("7157", "1956", "672", "7124", "3569", "7422")
#' enrich_go(genes[seq_len(3)], genes)
#' }
enrich_go <- function(gene_id, all_gene_vector, enrich_pvalue = 1, org = org.Hs.eg.db::org.Hs.eg.db, ont = "BP") {
  protpipe_require_packages("clusterProfiler", feature = "enrich_go()")

  cat("Processing GO\n")

  GO <- tryCatch({
    clusterProfiler::enrichGO(
      gene          = gene_id,
      universe      = unique(all_gene_vector),
      OrgDb         = org,
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      readable      = TRUE
    )
  }, error = function(e) {
    warning("GO enrichment failed: ", conditionMessage(e))
    return(NULL)
  })

  GO <- filter_enrichment_bh(GO, enrich_pvalue)
  if (!is.null(GO) && !is.null(GO@result) && nrow(GO@result) > 0) {
    return(GO)
  } else {
    return(NULL)
  }
}


#' Perform KEGG Over-Representation Analysis (ORA)
#'
#' @description A wrapper around clusterProfiler::enrichKEGG to perform ORA
#' to find enriched KEGG pathways from a list of significant genes.
#'
#' @param gene_id A character vector of significant Entrez gene IDs to test for enrichment.
#' @param all_gene_vector A character vector of all background (universe) Entrez
#'   gene IDs against which to test.
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to 1. Q-values are not used for filtering.
#' @param org An organism annotation database (e.g., org.Hs.eg.db) used to
#'   map Entrez IDs to gene symbols.
#' @param organism A character string for the KEGG organism code (e.g., 'hsa' for human).
#'
#' @return An enrichResult object if the analysis is successful and finds
#'   enriched pathways, otherwise NULL.
#'
#' @export
#'
#' @examples
#' \donttest{
#' genes <- c("7157", "1956", "672", "7124", "3569", "7422")
#' enrich_kegg(genes[seq_len(3)], genes) # Requires internet access.
#' }
enrich_kegg <- function(gene_id, all_gene_vector, enrich_pvalue = 1, org = org.Hs.eg.db::org.Hs.eg.db, organism = 'hsa') {
  protpipe_require_packages(c("clusterProfiler"), feature = "enrich_kegg()")

  cat("Processing KEGG\n")

  KEGG <- tryCatch({
    clusterProfiler::enrichKEGG(
      gene         = gene_id,
      organism     = organism,
      universe     = all_gene_vector,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1
    )
  }, error = function(e) {
    warning("KEGG enrichment failed: ", conditionMessage(e))
    return(NULL)
  })

  KEGG <- filter_enrichment_bh(KEGG, enrich_pvalue)
  if (!is.null(KEGG)) {
    KEGG <- clusterProfiler::setReadable(KEGG, OrgDb = org, keyType = "ENTREZID")
    if (!is.null(KEGG@result) && nrow(KEGG@result) > 0) {
      return(KEGG)
    }
  }

  return(NULL)
}

#' Perform Gene Ontology (GO) Gene Set Enrichment Analysis (GSEA)
#'
#' @description A wrapper around clusterProfiler::gseGO to perform GSEA for
#' Gene Ontology terms on a ranked list of genes.
#'
#' @param gene_list A named numeric vector of genes. Names should be Entrez IDs
#'   and values should be the ranking metric (e.g., log2 fold change).
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to 1 (no cutoff).
#' @param org An organism annotation database (e.g., org.Hs.eg.db).
#' @param ont GO ontology to test. One of `"BP"`, `"MF"`, `"CC"`, or `"ALL"`.
#'
#' @return A gseResult object if the analysis is successful and finds
#'   enriched terms, otherwise NULL.
#'
#' @export
#'
#' @examples
#' \donttest{
#' genes <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,
#'                              keytype = "ENTREZID")
#' genes <- sort(genes)[seq_len(200)]
#' ranks <- stats::setNames(seq(2, -2, length.out = 200), genes)
#' withr::with_seed(17, gse_go(ranks))
#' }
gse_go <- function(gene_list, enrich_pvalue = 1, org = org.Hs.eg.db::org.Hs.eg.db, ont = "BP") {
  protpipe_require_packages(c("clusterProfiler"), feature = "gse_go()")

  cat("Processing GSEA GO\n")

  GO <- tryCatch({
    clusterProfiler::gseGO(
      geneList     = gene_list,
      OrgDb        = org,
      ont          = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 1,
      verbose       = FALSE
    )
  }, error = function(e) {
    warning("GSEA GO failed: ", conditionMessage(e))
    return(NULL)
  })

  GO <- filter_enrichment_bh(GO, enrich_pvalue)
  if (!is.null(GO)) {
    GO <- clusterProfiler::setReadable(GO, OrgDb = org, keyType = "ENTREZID")
    if (!is.null(GO@result) && nrow(GO@result) > 0) {
      return(GO)
    }
  }

  return(NULL)
}

#' Perform KEGG Gene Set Enrichment Analysis (GSEA)
#'
#' @description A wrapper around clusterProfiler::gseKEGG to perform GSEA on a
#' ranked list of genes and convert IDs to readable gene symbols.
#'
#' @param gene_list A named numeric vector of genes. Names should be Entrez IDs
#'   and values should be the ranking metric (e.g., log2 fold change).
#' @param enrich_pvalue The BH-adjusted p-value cutoff. Defaults to 1 (no cutoff).
#' @param org An organism annotation database (e.g., org.Hs.eg.db) used to
#'   map Entrez IDs to gene symbols.
#' @param organism A character string for the KEGG organism code (e.g., 'hsa' for human).
#'
#' @return A gseKEGGResult object if the analysis is successful and finds
#'   enriched pathways, otherwise NULL.
#'
#' @export
#'
#' @examples
#' \donttest{
#' genes <- sort(AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,
#'                                   keytype = "ENTREZID"))[seq_len(200)]
#' ranks <- stats::setNames(seq(2, -2, length.out = 200), genes)
#' withr::with_seed(17, gse_kegg(ranks)) # Requires internet access.
#' }
gse_kegg <- function(gene_list, enrich_pvalue = 1, org = org.Hs.eg.db::org.Hs.eg.db, organism = 'hsa') {
  protpipe_require_packages(c("clusterProfiler"), feature = "gse_kegg()")

  cat("Processing GSEA KEGG\n")

  KEGG <- tryCatch({
    clusterProfiler::gseKEGG(
      geneList     = gene_list,
      organism     = organism,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      verbose      = FALSE
    )
  }, error = function(e) {
    warning("GSEA KEGG failed: ", conditionMessage(e))
    return(NULL)
  })

  KEGG <- filter_enrichment_bh(KEGG, enrich_pvalue)
  if (!is.null(KEGG)) {
    KEGG <- clusterProfiler::setReadable(KEGG, OrgDb = org, keyType = "ENTREZID")
    if (!is.null(KEGG@result) && nrow(KEGG@result) > 0) {
      return(KEGG)
    }
  }

  return(NULL)
}

###pathway analysis
#' Perform Comprehensive GO and KEGG Pathway Enrichment Analysis
#'
#' @description
#' This function conducts a full suite of pathway enrichment analyses on a given
#' differential expression (DE) result set. It performs Over-Representation
#' Analysis (ORA) for significantly up- and down-regulated genes, as well as
#' Gene Set Enrichment Analysis (GSEA) on the complete ranked list of genes.
#' It analyzes both Gene Ontology (GO) terms and KEGG pathways. For omnibus
#' ANOVA, overall ORA returns `ora` and optionally `kegg` without direction.
#' The universe contains unique mapped genes with valid F and p-values;
#' the foreground is the significant subset. No GSEA is run in overall mode.
#'
#' @param DE A data frame containing differential expression results. Must include
#'   columns for gene identifiers, log fold change, and adjusted p-values.
#' @param lfc_threshold A numeric value for the absolute log2 fold change
#'   threshold to define significant genes for ORA. Defaults to `1`.
#' @param fdr_threshold A numeric value for the adjusted p-value (FDR) threshold
#'   to define significant genes for ORA. Defaults to `0.01`.
#' @param enrich_pvalue A numeric value for the BH-adjusted p-value cutoff used to determine
#'   significant enrichment for pathways/terms. Defaults to `0.05`.
#' @param go_org An annotation database object (e.g., `org.Hs.eg.db` for human)
#'   used for GO analysis and mapping gene IDs.
#' @param kegg_org A character string specifying the KEGG organism code (e.g.,
#'   `'hsa'` for Homo sapiens).
#' @param gene_col A character string indicating the name of the column in the `DE`
#'   data frame that contains the gene symbols/identifiers. Defaults to `"Genes"`.
#' @param source Pathway source. Use `"go"` for Gene Ontology or `"custom"` for
#'   user-supplied ontologies.
#' @param go_ont GO ontology to test when `source = "go"`. Defaults to `"BP"`.
#' @param term2gene Optional two-column data frame of term-to-gene mappings for
#'   custom ontologies. Gene IDs must match the IDs used for enrichment,
#'   currently Entrez IDs in the Shiny app workflow.
#' @param term2name Optional two-column data frame of term-to-name mappings for
#'   custom ontologies.
#' @param uniprot_col Optional UniProt column passed to [add_entrez()]. Standard
#'   DIA, Olink and SomaScan columns are detected automatically. Unresolved
#'   mappings are excluded. ORA uses unique IDs and excludes significant
#'   bidirectional genes from both foregrounds, retaining them in the universe.
#'   GSEA uses the median finite effect per gene. Mapping and input diagnostics
#'   are included in results.
#' @param mode Enrichment mode: directional (default for signed effects), or
#'   overall for omnibus ANOVA. Auto detects an F column without a signed
#'   effect column. Overall mode uses finite nonnegative F statistics and valid
#'   selected p-values, ignores the fold-change cutoff and skips GSEA.
#' @param run_ora Logical; run over-representation analysis.
#' @param run_gsea Logical; run gene set enrichment analysis.
#' @param run_kegg Logical; also run KEGG analyses. Defaults to `FALSE`.
#' @param adj Logical; when `TRUE` (the default) select significant genes using
#'   the adjusted p-value column, otherwise use the raw p-value.
#'
#' @return
#' A list containing two named elements:
#' \describe{
#'   \item{`results`}{A list of data frames with the detailed enrichment statistics for each analysis type (e.g., `go_up`, `kegg_down`, `gse_go`).}
#'   \item{`plots`}{A list of `ggplot` objects for visualizing the enrichment results (e.g., dot plots, bar plots).}
#' }
#' If no genes map, the returned results retain mapping diagnostics.
#'
#' @export
#'
#' @examples
#' # Create a sample DE results dataframe
#' de_results <- data.frame(
#'   Genes = c("TP53", "EGFR", "BRCA1", "TNF", "MMP9", "IL6", "VEGFA", "JUN"),
#'   logFC = c(2.5, -1.8, 2.1, 1.6, -2.2, 3.0, -1.7, 2.2),
#'   adj.P.Val = c(0.001, 0.005, 0.002, 0.009, 0.003, 0.0001, 0.008, 0.001)
#' )
#'
#' # This example uses the locally installed org.Hs.eg.db package.
#' \donttest{
#' if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
#'   enrichment_output <- enrich_pathways(
#'     DE = de_results,
#'     lfc_threshold = 1.5,
#'     fdr_threshold = 0.01,
#'     go_org = org.Hs.eg.db::org.Hs.eg.db,
#'     kegg_org = 'hsa'
#'   )
#'
#'   # Check if the analysis produced results
#'   if (!is.null(enrichment_output)) {
#'     # View the head of the GO results for upregulated genes
#'     print(head(enrichment_output$results$go_up))
#'
#'     # Display one of the generated plots
#'     if (!is.null(enrichment_output$plots$go_up_dotplot)) {
#'       print(enrichment_output$plots$go_up_dotplot)
#'     }
#'   }
#' }
#' }
enrich_pathways <- function(DE, lfc_threshold=1, fdr_threshold=0.01, enrich_pvalue=0.05,
                           go_org = org.Hs.eg.db::org.Hs.eg.db, kegg_org = 'hsa', gene_col = "Genes", adj = TRUE,
                           source = c("go", "custom"), go_ont = "BP", term2gene = NULL,
                           term2name = NULL, run_ora = TRUE, run_gsea = TRUE, run_kegg = FALSE, uniprot_col = NULL,
                           mode = c("auto", "directional", "overall")){
  protpipe_require_packages(c("clusterProfiler", "enrichplot"), feature = "enrich_pathways()")

  source <- match.arg(source)
  datas <- list()
  plots <- list()

  mode <- match.arg(mode)
  if (mode == "auto") {
    mode <- if ("F" %in% names(DE) &&
                !any(c("rho", "logFC") %in% names(DE))) "overall" else "directional"
  }
  stat_col <- if ("rho" %in% names(DE)) "rho" else "logFC"
  if (mode == "directional" &&
      (!stat_col %in% names(DE) || !has_enrichment_signal(DE[[stat_col]]))) {
    datas$message <- data.frame(
      message = "Pathway enrichment was skipped because the comparison had no effect-size signal.",
      stringsAsFactors = FALSE
    )
    plots$ora_up_dotplot <- plots$ora_down_dotplot <- plots$gsea_dotplot <- NULL
    return(list(results = datas, plots = plots))
  }
  DT <- ProtPipe2::add_entrez(DE, org = go_org, gene_col = gene_col, uniprot_col = uniprot_col)
  if (!is.null(DT) && "entrez_mapping_status" %in% names(DT)) {
    datas$gene_mapping <- DT
    datas$mapping_summary <- as.data.frame(table(status = DT$entrez_mapping_status))
    DT <- DT[!is.na(DT$ENTREZID) & nzchar(DT$ENTREZID), , drop = FALSE]
    if (!nrow(DT)) DT <- NULL
  }

  if("rho" %in% names(DT)){
    DT$logFC <- DT$rho
  }

  # Check if any genes were successfully mapped
  if (is.null(DT)) {
    warning("No genes were mapped to Entrez IDs. Skipping enrichment.")
    return(list(results = datas, plots = plots))
  }

  # Restrict the ORA universe to genes with valid statistics in this comparison.
  p_col <- if (adj) "adj.P.Val" else "P.Value"
  if (!p_col %in% names(DT)) stop("Missing p-value column: ", p_col)
  if (mode == "overall") {
    if (!"F" %in% names(DT)) stop("Overall ORA requires an F statistic column.")
    valid <- is.finite(DT$F) & DT$F >= 0 &
      is.finite(DT[[p_col]]) & DT[[p_col]] >= 0 & DT[[p_col]] <= 1
    universe <- unique(DT$ENTREZID[valid])
    foreground <- unique(DT$ENTREZID[valid & DT[[p_col]] <= fdr_threshold])
    datas$ora_gene_input <- data.frame(ENTREZID = universe,
      significant = universe %in% foreground)
    duplicate_ids <- unique(DT$ENTREZID[duplicated(DT$ENTREZID)])
    datas$duplicate_gene_features <- DT[DT$ENTREZID %in% duplicate_ids, , drop = FALSE]
    if (run_ora && length(foreground)) {
      ora <- if (source == "go") {
        ProtPipe2::enrich_go(foreground, universe, org = go_org,
          enrich_pvalue = enrich_pvalue, ont = go_ont)
      } else {
        ProtPipe2::enrich_terms(foreground, universe, term2gene = term2gene,
          term2name = term2name, enrich_pvalue = enrich_pvalue)
      }
      if (!is.null(ora)) {
        datas$ora <- ora@result
        plots$ora_dotplot <- enrichplot::dotplot(ora, showCategory = 10)
      }
      if (run_kegg) {
        kegg <- ProtPipe2::enrich_kegg(foreground, universe, org = go_org,
          organism = kegg_org, enrich_pvalue = enrich_pvalue)
        if (!is.null(kegg)) {
          datas$kegg <- kegg@result
          plots$kegg_dotplot <- enrichplot::dotplot(kegg, showCategory = 10)
        }
      }
    } else if (run_ora) {
      datas$message <- data.frame(message = "No mapped genes passed the significance threshold.")
    }
    return(list(results = datas, plots = plots))
  }

  valid <- is.finite(DT$logFC) & is.finite(DT[[p_col]]) & DT[[p_col]] >= 0 & DT[[p_col]] <= 1
  ora_universe <- unique(DT$ENTREZID[valid])

  #initialize all plots and dataframes
  datas$ora_up <- datas$ora_down <- datas$gsea <- NULL
  plots$ora_up_dotplot <- plots$ora_down_dotplot <- plots$gsea_dotplot <- NULL


  up_genes <- DT[valid & DT$logFC >= lfc_threshold & DT$logFC > 0 & DT[[p_col]] <= fdr_threshold, , drop = FALSE]
  down_genes <- DT[valid & DT$logFC <= -lfc_threshold & DT$logFC < 0 & DT[[p_col]] <= fdr_threshold, , drop = FALSE]
  conflict <- intersect(up_genes$ENTREZID, down_genes$ENTREZID)
  datas$ora_direction_conflicts <- DT[DT$ENTREZID %in% conflict, , drop = FALSE]
  up_genes <- up_genes[!up_genes$ENTREZID %in% conflict, , drop = FALSE]
  down_genes <- down_genes[!down_genes$ENTREZID %in% conflict, , drop = FALSE]
  datas$ora_gene_input <- data.frame(ENTREZID = ora_universe,
    direction = ifelse(ora_universe %in% conflict, "conflict",
      ifelse(ora_universe %in% up_genes$ENTREZID, "up",
        ifelse(ora_universe %in% down_genes$ENTREZID, "down", "background"))))
  duplicate_ids <- unique(DT$ENTREZID[duplicated(DT$ENTREZID)])
  datas$duplicate_gene_features <- DT[DT$ENTREZID %in% duplicate_ids, , drop = FALSE]

  # over representation enrichment for upregulated genes ###############################
  if (run_ora && nrow(up_genes) > 0){
    ora_up <- if (source == "go") {
      ProtPipe2::enrich_go(unique(up_genes$ENTREZID), ora_universe, org = go_org, enrich_pvalue = enrich_pvalue, ont = go_ont)
    } else {
      ProtPipe2::enrich_terms(unique(up_genes$ENTREZID), ora_universe, term2gene = term2gene, term2name = term2name, enrich_pvalue = enrich_pvalue)
    }

    if(!is.null(ora_up)){
      datas$ora_up <- ora_up@result
      plots$ora_up_dotplot <- enrichplot::dotplot(ora_up, showCategory = 10)
    }

    if (run_kegg) {
      kegg_up <- ProtPipe2::enrich_kegg(unique(up_genes$ENTREZID), ora_universe, org = go_org, organism = kegg_org, enrich_pvalue = enrich_pvalue)
      if(!is.null(kegg_up)){
        datas$kegg_up <- kegg_up@result
        plots$kegg_up_dotplot <- enrichplot::dotplot(kegg_up, showCategory = 10)
      }
    }
  }
  # over representation enrichment for downregulated genes ###############################
  if (run_ora && nrow(down_genes) > 0){
    ora_down <- if (source == "go") {
      ProtPipe2::enrich_go(unique(down_genes$ENTREZID), ora_universe, org = go_org, enrich_pvalue = enrich_pvalue, ont = go_ont)
    } else {
      ProtPipe2::enrich_terms(unique(down_genes$ENTREZID), ora_universe, term2gene = term2gene, term2name = term2name, enrich_pvalue = enrich_pvalue)
    }

    if(!is.null(ora_down)){
      datas$ora_down <- ora_down@result
      plots$ora_down_dotplot <- enrichplot::dotplot(ora_down, showCategory = 10)
    }

    if (run_kegg) {
      kegg_down <- ProtPipe2::enrich_kegg(unique(down_genes$ENTREZID), ora_universe, org = go_org, organism = kegg_org, enrich_pvalue = enrich_pvalue)
      if(!is.null(kegg_down)){
        datas$kegg_down <- kegg_down@result
        plots$kegg_down_dotplot <- enrichplot::dotplot(kegg_down, showCategory = 10)
      }
    }
  }

  #Gene Set Enrichment ##############
  df_ordered <- DT[order(DT$logFC, decreasing = TRUE), ]
  ordered_genes <- df_ordered$logFC
  names(ordered_genes) <- df_ordered$ENTREZID
  ordered_genes_unique <- sanitize_gsea_ranking(ordered_genes)
  datas$gsea_gene_input <- data.frame(ENTREZID = names(ordered_genes_unique), score = unname(ordered_genes_unique))

  if (run_gsea) {
    if (!has_valid_gsea_ranking(ordered_genes_unique)) {
      datas$gsea_message <- data.frame(
        message = "GSEA was skipped because the ranked statistics had no directional signal.",
        stringsAsFactors = FALSE
      )
    } else {
      gse_result <- if (source == "go") {
        ProtPipe2::gse_go(ordered_genes_unique, org = go_org, enrich_pvalue = enrich_pvalue, ont = go_ont)
      } else {
        ProtPipe2::gse_terms(ordered_genes_unique, term2gene = term2gene, term2name = term2name, enrich_pvalue = enrich_pvalue)
      }

      if(!is.null(gse_result)){
        datas$gsea <- gse_result@result
        plots$gsea_dotplot <- enrichplot::dotplot(gse_result, showCategory=10, split=".sign") + ggplot2::facet_grid(.~.sign)
      }

      if (run_kegg) {
        gse_kegg <- ProtPipe2::gse_kegg(ordered_genes_unique, org = go_org, organism = kegg_org, enrich_pvalue = enrich_pvalue)
        if(!is.null(gse_kegg)){
          datas$gse_kegg <- gse_kegg@result
          plots$gse_kegg_dotplot <- enrichplot::dotplot(gse_kegg, showCategory=10, split=".sign") + ggplot2::facet_grid(.~.sign)
        }
      }
    }
  }
  return(list(results = datas, plots = plots))
}
