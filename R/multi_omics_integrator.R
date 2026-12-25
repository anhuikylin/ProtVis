# Multi-Omics Integrator: Transcriptomics, Metabolomics, Genomics, Epigenomics

#' Integrate an external omics table with a ProtVis proteome dataset
#'
#' Harmonizes an additional omics layer (\code{"Transcriptomics"},
#' \code{"Metabolomics"}, \code{"Genomics"}, or \code{"Epigenomics"}) with a
#' proteome expression matrix or \code{ProtVis_dataset}. Supports feature-level
#' ID alignment (matched genes/proteins across omics layers) and sample-level
#' cross-omics correlation (e.g., protein-metabolite pairs across shared
#' samples).
#'
#' @param proteome A \code{ProtVis_dataset} or data.frame with an ID column (or
#'   rownames) and numeric sample columns.
#' @param omics_df A data.frame representing the additional omics layer.
#' @param omics_type One of \code{"Transcriptomics"}, \code{"Metabolomics"},
#'   \code{"Genomics"}, or \code{"Epigenomics"}.
#' @param mode One of \code{"auto"}, \code{"feature_match"}, or
#'   \code{"sample_correlation"}.
#' @param cor_method Correlation method (\code{"pearson"} or \code{"spearman"}).
#' @param max_pairs Maximum number of top correlated pairs to return in
#'   \code{sample_correlation} mode.
#' @return A list with \code{omics_type}, \code{mode}, \code{summary},
#'   \code{integrated_table}, and \code{correlations}.
#' @export
integrate_multi_omics_table <- function(proteome,
                                        omics_df,
                                        omics_type = c("Transcriptomics", "Metabolomics", "Genomics", "Epigenomics"),
                                        mode = c("auto", "feature_match", "sample_correlation"),
                                        cor_method = c("pearson", "spearman"),
                                        max_pairs = 500L) {
  omics_type <- match.arg(omics_type)
  mode <- match.arg(mode)
  cor_method <- match.arg(cor_method)

  if (inherits(proteome, "ProtVis_dataset")) {
    mat <- as.data.frame(proteome$expression_data, check.names = FALSE)
    prot_df <- cbind(ID = rownames(mat), mat, stringsAsFactors = FALSE)
  } else if (is.data.frame(proteome)) {
    prot_df <- as.data.frame(proteome, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"ID" %in% names(prot_df)) {
      prot_df <- cbind(ID = rownames(prot_df), prot_df, stringsAsFactors = FALSE)
    }
  } else {
    stop("proteome must be a ProtVis_dataset or data.frame.", call. = FALSE)
  }

  if (!is.data.frame(omics_df) || !nrow(omics_df) || !ncol(omics_df)) {
    stop("Additional omics table must be a non-empty data.frame.", call. = FALSE)
  }
  omics_df <- as.data.frame(omics_df, stringsAsFactors = FALSE, check.names = FALSE)

  id_candidates <- c(
    "ID", "id", "Gene", "gene", "gene_id", "GeneID", "Protein", "protein",
    "ProteinID", "protein_id", "Accession", "accession", "Symbol", "symbol",
    "Metabolite", "metabolite", "Compound", "compound", "Feature", "feature",
    "Peak", "peak", "Region", "region", "Locus", "locus"
  )
  omics_id_col <- intersect(id_candidates, names(omics_df))
  omics_id_col <- if (length(omics_id_col)) omics_id_col[[1L]] else names(omics_df)[[1L]]

  prot_samples <- setdiff(names(prot_df), "ID")
  prot_samples <- prot_samples[vapply(prot_df[prot_samples], is.numeric, logical(1))]
  omics_num_cols <- setdiff(names(omics_df), omics_id_col)
  omics_num_cols <- omics_num_cols[vapply(omics_df[omics_num_cols], is.numeric, logical(1))]

  shared_samples <- intersect(prot_samples, omics_num_cols)
  clean_id <- function(x) trimws(as.character(x))
  prot_ids <- clean_id(prot_df$ID)
  omics_ids <- clean_id(omics_df[[omics_id_col]])
  shared_ids <- intersect(prot_ids[nzchar(prot_ids)], omics_ids[nzchar(omics_ids)])

  resolved_mode <- if (identical(mode, "auto")) {
    if (identical(omics_type, "Metabolomics") && length(shared_samples) >= 3L && length(shared_ids) < 3L) {
      "sample_correlation"
    } else if (length(shared_ids) > 0L) {
      "feature_match"
    } else if (length(shared_samples) >= 3L) {
      "sample_correlation"
    } else {
      "feature_match"
    }
  } else {
    mode
  }

  if (identical(resolved_mode, "feature_match")) {
    prot_df$.match_id <- prot_ids
    omics_df$.match_id <- omics_ids
    prot_summary <- data.frame(
      FeatureID = prot_df$.match_id,
      Proteome_Mean = if (length(prot_samples)) rowMeans(as.matrix(prot_df[, prot_samples, drop = FALSE]), na.rm = TRUE) else NA_real_,
      Proteome_SD = if (length(prot_samples) >= 2L) apply(as.matrix(prot_df[, prot_samples, drop = FALSE]), 1L, stats::sd, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
    prot_summary <- prot_summary[!duplicated(prot_summary$FeatureID), , drop = FALSE]

    omics_clean <- omics_df[!duplicated(omics_df$.match_id), setdiff(names(omics_df), omics_id_col), drop = FALSE]
    names(omics_clean)[names(omics_clean) == ".match_id"] <- "FeatureID"
    if (length(omics_num_cols)) {
      omics_clean$Omics_Mean <- rowMeans(as.matrix(omics_clean[, omics_num_cols, drop = FALSE]), na.rm = TRUE)
    }

    merged <- merge(prot_summary, omics_clean, by = "FeatureID", all = FALSE, sort = FALSE)

    cor_val <- NA_real_
    cor_p <- NA_real_
    if (nrow(merged) >= 3L && "Omics_Mean" %in% names(merged)) {
      ok <- is.finite(merged$Proteome_Mean) & is.finite(merged$Omics_Mean)
      if (sum(ok) >= 3L) {
        ct <- suppressWarnings(stats::cor.test(merged$Proteome_Mean[ok], merged$Omics_Mean[ok], method = cor_method))
        cor_val <- unname(as.numeric(ct$estimate))
        cor_p <- as.numeric(ct$p.value)
      }
    }

    if (nrow(merged) > 0L && length(shared_samples) >= 3L) {
      prot_idx <- match(merged$FeatureID, prot_df$.match_id)
      omics_idx <- match(merged$FeatureID, omics_df$.match_id)
      p_mat <- as.matrix(prot_df[prot_idx, shared_samples, drop = FALSE])
      o_mat <- as.matrix(omics_df[omics_idx, shared_samples, drop = FALSE])
      r_vec <- rep(NA_real_, nrow(merged))
      p_vec <- rep(NA_real_, nrow(merged))
      for (i in seq_len(nrow(merged))) {
        x <- as.numeric(p_mat[i, ])
        y <- as.numeric(o_mat[i, ])
        ok <- is.finite(x) & is.finite(y)
        if (sum(ok) >= 3L && stats::sd(x[ok]) > 0 && stats::sd(y[ok]) > 0) {
          ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = cor_method))
          r_vec[[i]] <- unname(as.numeric(ct$estimate))
          p_vec[[i]] <- as.numeric(ct$p.value)
        }
      }
      merged$CrossOmics_r <- round(r_vec, 4)
      merged$CrossOmics_pvalue <- signif(p_vec, 4)
      merged$CrossOmics_padj <- signif(stats::p.adjust(p_vec, method = "BH"), 4)
    }

    summary_df <- data.frame(
      Metric = c(
        "Additional omics layer",
        "Integration mode",
        "Proteome features",
        "External omics features",
        "Matched features",
        "Shared samples",
        paste0("Global ", cor_method, " r"),
        "Global correlation P-value"
      ),
      Value = c(
        omics_type,
        "Feature-level ID alignment",
        as.character(length(unique(prot_ids[nzchar(prot_ids)]))),
        as.character(length(unique(omics_ids[nzchar(omics_ids)]))),
        as.character(nrow(merged)),
        as.character(length(shared_samples)),
        if (is.finite(cor_val)) sprintf("%.4f", cor_val) else "NA",
        if (is.finite(cor_p)) sprintf("%.3e", cor_p) else "NA"
      ),
      stringsAsFactors = FALSE
    )

    return(list(
      omics_type = omics_type,
      mode = resolved_mode,
      summary = summary_df,
      integrated_table = merged,
      correlations = merged
    ))
  }

  if (length(shared_samples) < 3L) {
    stop(
      "Sample-level cross-omics correlation requires at least 3 shared sample columns between proteome and ",
      omics_type, " tables.",
      call. = FALSE
    )
  }

  p_mat <- as.matrix(prot_df[, shared_samples, drop = FALSE])
  rownames(p_mat) <- make.unique(prot_ids)
  o_mat <- as.matrix(omics_df[, shared_samples, drop = FALSE])
  rownames(o_mat) <- make.unique(omics_ids)

  if (nrow(p_mat) > 150L) {
    p_var <- apply(p_mat, 1L, stats::var, na.rm = TRUE)
    p_mat <- p_mat[order(p_var, decreasing = TRUE)[seq_len(150L)], , drop = FALSE]
  }
  if (nrow(o_mat) > 150L) {
    o_var <- apply(o_mat, 1L, stats::var, na.rm = TRUE)
    o_mat <- o_mat[order(o_var, decreasing = TRUE)[seq_len(150L)], , drop = FALSE]
  }

  cor_mat <- suppressWarnings(stats::cor(t(p_mat), t(o_mat), use = "pairwise.complete.obs", method = cor_method))
  idx <- which(is.finite(cor_mat), arr.ind = TRUE)
  if (!nrow(idx)) {
    pairs_df <- data.frame(
      Protein = character(), OmicsFeature = character(), r = numeric(),
      pvalue = numeric(), padj = numeric(), stringsAsFactors = FALSE
    )
  } else {
    r_vals <- cor_mat[idx]
    ord <- order(abs(r_vals), decreasing = TRUE)
    ord <- ord[seq_len(min(length(ord), as.integer(max_pairs)))]
    idx <- idx[ord, , drop = FALSE]
    r_top <- r_vals[ord]
    n_s <- length(shared_samples)
    t_stat <- r_top * sqrt(pmax(n_s - 2, 1) / pmax(1 - r_top^2, 1e-12))
    p_vals <- 2 * stats::pt(-abs(t_stat), df = max(n_s - 2, 1))
    pairs_df <- data.frame(
      Protein = rownames(cor_mat)[idx[, 1L]],
      OmicsFeature = colnames(cor_mat)[idx[, 2L]],
      r = round(r_top, 4),
      pvalue = signif(p_vals, 4),
      padj = signif(stats::p.adjust(p_vals, method = "BH"), 4),
      stringsAsFactors = FALSE
    )
  }

  summary_df <- data.frame(
    Metric = c(
      "Additional omics layer",
      "Integration mode",
      "Shared samples",
      "Proteins evaluated",
      "Omics features evaluated",
      "Top correlated pairs returned",
      "Significant pairs (padj < 0.05)"
    ),
    Value = c(
      omics_type,
      "Sample-level cross-omics correlation",
      as.character(length(shared_samples)),
      as.character(nrow(p_mat)),
      as.character(nrow(o_mat)),
      as.character(nrow(pairs_df)),
      as.character(sum(is.finite(pairs_df$padj) & pairs_df$padj < 0.05))
    ),
    stringsAsFactors = FALSE
  )

  list(
    omics_type = omics_type,
    mode = resolved_mode,
    summary = summary_df,
    integrated_table = pairs_df,
    correlations = pairs_df
  )
}

#' Multi-Omics Integrator UI Module
#'
#' Integrates Transcriptomics, Metabolomics, Genomics, and Epigenomics tables
#' with the active \code{ProtVis_dataset}.
#'
#' @param id Module namespace ID.
#' @return A Shiny UI tag list.
#' @export
multi_omics_integrator_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 330,
        shiny::h5("Additional Omics Integration", class = "fw-bold mb-2"),
        shiny::p(
          "Align Transcriptomics, Metabolomics, Genomics, or Epigenomics data with the active ProtVis_dataset proteome.",
          class = "text-muted small"
        ),
        shiny::selectInput(
          ns("omics_type"), "Additional omics layer",
          choices = c("Transcriptomics", "Metabolomics", "Genomics", "Epigenomics"),
          selected = "Transcriptomics"
        ),
        shiny::fileInput(
          ns("omics_file"), "Upload omics table (.csv, .tsv, .txt, .xlsx, .xls)",
          accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")
        ),
        shiny::selectInput(
          ns("integration_mode"), "Integration mode",
          choices = c(
            "Auto-detect" = "auto",
            "Feature-level ID alignment" = "feature_match",
            "Sample-level cross-omics correlation" = "sample_correlation"
          ),
          selected = "auto"
        ),
        shiny::selectInput(
          ns("cor_method"), "Correlation method",
          choices = c("Pearson" = "pearson", "Spearman" = "spearman"),
          selected = "pearson"
        ),
        shiny::actionButton(
          ns("run_integrate"), "Integrate with ProtVis_dataset",
          icon = bsicons::bs_icon("diagram-3"),
          class = "btn btn-primary w-100 fw-bold mb-2"
        ),
        shiny::downloadButton(
          ns("download_table"), "Download integrated table (.csv)",
          class = "btn btn-outline-primary w-100 mb-2"
        ),
        shiny::downloadButton(
          ns("download_plot"), "Download figure (.png)",
          class = "btn btn-outline-secondary w-100"
        )
      ),
      bslib::card(
        bslib::card_header("Multi-Omics Integration Summary & Visualization"),
        bslib::card_body(
          shiny::uiOutput(ns("status_banner")),
          bslib::navset_tab(
            bslib::nav_panel("Overview & Plot", shiny::plotOutput(ns("integration_plot"), height = "460px")),
            bslib::nav_panel("Summary", DT::DTOutput(ns("summary_table"))),
            bslib::nav_panel("Integrated Table", DT::DTOutput(ns("integrated_table")))
          )
        )
      )
    )
  )
}

#' Multi-Omics Integrator Server Module
#'
#' @param id Module namespace ID.
#' @param shared_state Shared application reactiveValues.
#' @return None. Called for side effects.
#' @export
multi_omics_integrator_server <- function(id, shared_state = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    result_rv <- shiny::reactiveVal(NULL)
    status_rv <- shiny::reactiveVal(NULL)

    shiny::observeEvent(input$run_integrate, {
      if (is.null(shared_state) || !inherits(shared_state$dataset, "ProtVis_dataset")) {
        status_rv(list(type = "warning", text = "Load or initialize a ProtVis_dataset before integrating additional omics layers."))
        return(invisible(NULL))
      }
      if (is.null(input$omics_file)) {
        status_rv(list(type = "warning", text = "Upload an external omics table first."))
        return(invisible(NULL))
      }

      res <- tryCatch({
        omics_df <- read_proteomics_table(input$omics_file$datapath, filename = input$omics_file$name)
        integrate_multi_omics_table(
          proteome = shared_state$dataset,
          omics_df = omics_df,
          omics_type = input$omics_type %||% "Transcriptomics",
          mode = input$integration_mode %||% "auto",
          cor_method = input$cor_method %||% "pearson"
        )
      }, error = function(e) {
        status_rv(list(type = "danger", text = paste("Integration failed:", conditionMessage(e))))
        NULL
      })

      if (!is.null(res)) {
        result_rv(res)
        status_rv(list(
          type = "success",
          text = paste0(
            "Integrated ", res$omics_type, " (", res$mode, ") with active ProtVis_dataset: ",
            nrow(res$integrated_table), " rows produced."
          )
        ))
        .protvis_record_shared_run(
          shared_state,
          module = paste0("multi_omics_", tolower(res$omics_type)),
          method = res$mode,
          category = "multi_omics",
          parameters = list(
            omics_type = res$omics_type,
            mode = res$mode,
            cor_method = input$cor_method %||% "pearson"
          ),
          tables = list(
            summary = res$summary,
            integrated = utils::head(res$integrated_table, 5000L)
          )
        )
      }
    }, ignoreInit = TRUE)

    output$status_banner <- shiny::renderUI({
      st <- status_rv()
      if (is.null(st)) {
        return(shiny::div(
          class = "alert alert-info mb-3",
          "Select an omics layer (Transcriptomics, Metabolomics, Genomics, or Epigenomics), upload a table, and click Integrate."
        ))
      }
      shiny::div(class = paste0("alert alert-", st$type, " mb-3"), st$text)
    })

    build_plot <- shiny::reactive({
      res <- result_rv()
      shiny::req(res)
      df <- res$integrated_table
      if (!nrow(df)) {
        return(
          ggplot2::ggplot() +
            ggplot2::annotate("text", x = 0, y = 0, label = "No overlapping features or valid pairs found.") +
            ggplot2::theme_void()
        )
      }

      if (identical(res$mode, "feature_match") && all(c("Proteome_Mean", "Omics_Mean") %in% names(df))) {
        plot_df <- df[is.finite(df$Proteome_Mean) & is.finite(df$Omics_Mean), , drop = FALSE]
        return(
          ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$Omics_Mean, y = .data$Proteome_Mean)) +
            ggplot2::geom_point(alpha = 0.65, color = "#1787c9", size = 1.8) +
            ggplot2::geom_smooth(method = "lm", se = TRUE, color = "#d95f02", linewidth = 0.8) +
            ggplot2::theme_minimal(base_size = 12) +
            ggplot2::labs(
              title = paste("Proteome vs.", res$omics_type, "Feature Alignment"),
              x = paste(res$omics_type, "mean signal"),
              y = "Proteome mean abundance"
            )
        )
      }

      top_df <- utils::head(df[order(abs(df$r), decreasing = TRUE), , drop = FALSE], 25L)
      top_df$Pair <- paste0(top_df$Protein, " x ", top_df$OmicsFeature)
      top_df$Pair <- factor(top_df$Pair, levels = rev(unique(top_df$Pair)))
      ggplot2::ggplot(top_df, ggplot2::aes(x = .data$Pair, y = .data$r, fill = .data$r > 0)) +
        ggplot2::geom_col(width = 0.72) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#c0392b", "FALSE" = "#2980b9"), guide = "none") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::labs(
          title = paste("Top Proteome-", res$omics_type, "Correlations"),
          x = NULL,
          y = "Correlation coefficient (r)"
        )
    })

    output$integration_plot <- shiny::renderPlot({
      print(build_plot())
    })

    output$summary_table <- DT::renderDT({
      res <- result_rv()
      if (is.null(res)) return(data.frame(Message = "Run integration to view summary."))
      DT::datatable(res$summary, rownames = FALSE, options = list(dom = "t", paging = FALSE))
    })

    output$integrated_table <- DT::renderDT({
      res <- result_rv()
      if (is.null(res)) return(data.frame(Message = "Run integration to view integrated table."))
      DT::datatable(res$integrated_table, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
    })

    output$download_table <- shiny::downloadHandler(
      filename = function() {
        paste0("ProtVis_", tolower(input$omics_type %||% "multiomics"), "_integrated_", Sys.Date(), ".csv")
      },
      content = function(file) {
        res <- result_rv()
        shiny::req(res)
        utils::write.csv(res$integrated_table, file, row.names = FALSE)
      }
    )

    output$download_plot <- shiny::downloadHandler(
      filename = function() {
        paste0("ProtVis_", tolower(input$omics_type %||% "multiomics"), "_plot_", Sys.Date(), ".png")
      },
      content = function(file) {
        ggplot2::ggsave(file, plot = build_plot(), width = 8, height = 5.5, dpi = 300)
      }
    )
  })
}
