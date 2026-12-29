#' Overview UI Module
#' Creates the user interface for the overview analysis module
#' @param id Character string specifying the namespace id
#' @return A Shiny UI tagList containing the overview analysis interface
#' @import shiny
#' @import bslib
#' @importFrom colourpicker colourInput
#' @name overview_ui
#' @export
#'
overview_ui <- function(id) {
  ns <- NS(id)
  shiny::tagList(
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 300,
        shiny::actionButton(ns("load_data"), "LOAD DATA", class = "btn btn-light fw-bold"),
        shiny::uiOutput(ns("load_status_panel")),
        bslib::accordion(
          open = NULL,
          bslib::accordion_panel(
            title = "Correlation",
            icon = correlation_icon,
            shiny::selectInput(
              inputId = ns("cor_method"),
              label = "Correlation Method:",
              choices = c("Pearson", "Spearman", "Kendall"),
              selected = "Pearson"
            ),
            colourpicker::colourInput(
              ns("cor_high_color"),
              "High Color",
              value = "#E19782"
            ),
            colourpicker::colourInput(
              ns("cor_mid_color"),
              "Middle Color",
              value = "#FFFFFF"
            ),
            colourpicker::colourInput(
              ns("cor_low_color"),
              "Low Color",
              value = "#80B8CF"
            ),
            shiny::numericInput(ns("cor_color_min"), "Set Min Value", value = -0.5, step = 0.1),
            shiny::numericInput(ns("cor_color_max"), "Set Max Value", value = 1, step = 0.1),
            shiny::checkboxInput(ns("cor_cluster_rows"), "Cluster rows", TRUE),
            shiny::checkboxInput(ns("cor_cluster_columns"), "Cluster columns", TRUE),
            shiny::checkboxInput(ns("cor_show_numbers"), "Show correlation values", TRUE),
            shiny::checkboxInput(ns("cor_show_column_names"), "Show sample names", TRUE),
            shiny::actionButton(ns("run_correlation"), "Run Correlation"),
            shiny::numericInput(ns("cor_plot_width"), "Download Plot Width (inches)", value = 10),
            shiny::numericInput(ns("cor_plot_height"), "Download Plot Height (inches)", value = 7),
            shiny::downloadButton(ns("cor_download_pdf"), "Download PDF"),
            shiny::downloadButton(
              ns("cor_download_table"),
              "Download Correlation Table"
            )
          ),
          bslib::accordion_panel(
            title = "Expression pattern",
            icon = expression_pattern_icon,
            shiny::sliderInput(
              inputId = ns("exp_top_n"),
              label = "Top N Features:",
              min = 50,
              max = 2000,
              value = 500,
              step = 50
            ),
            shiny::checkboxInput(
              inputId = ns("exp_scale"),
              label = "Scale Data",
              value = TRUE
            ),
            shiny::selectInput(
              ns("exp_scale_method"),
              "Scaling direction",
              choices = c("By protein (row)" = "row",
                          "By sample (column)" = "column",
                          "No scaling" = "none"),
              selected = "row"
            ),
            shiny::checkboxInput(ns("exp_cluster_rows"), "Cluster samples", FALSE),
            shiny::checkboxInput(ns("exp_cluster_columns"), "Cluster proteins", TRUE),
            shiny::checkboxInput(ns("exp_show_feature_names"), "Show protein names", FALSE),
            colourpicker::colourInput(
              ns("exp_high_color"),
              "High Color",
              value = "#E19782"
            ),
            colourpicker::colourInput(
              ns("exp_mid_color"),
              "Middle Color",
              value = "#FFFFFF"
            ),
            colourpicker::colourInput(
              ns("exp_low_color"),
              "Low Color",
              value = "#80B8CF"
            ),
            shiny::numericInput(ns("exp_color_min"), "Set Min Value", value = -1, step = 0.1),
            shiny::numericInput(ns("exp_color_max"), "Set Max Value", value = 1, step = 0.1),
            shiny::actionButton(ns("run_expression"), "Run Expression"),
            shiny::numericInput(ns("exp_plot_width"), "Download Plot Width (inches)", value = 10),
            shiny::numericInput(ns("exp_plot_height"), "Download Plot Height (inches)", value = 7),
            shiny::downloadButton(ns("exp_download_pdf"), "Download PDF")
          ),
          bslib::accordion_panel(
            title = "Dimensionality Reduction",
            icon = dimensionality_reduction_icon,
            shiny::helpText(
              "UMAP of the transformed pre-KNN intensity matrix for the five ",
              "early developmental groups."
            ),
            bslib::accordion(
              open = NULL,
              bslib::accordion_panel(
                title = "UMAP parameters",
                shiny::numericInput(
                  ns("dr_n_neighbors"),
                  "Neighbors",
                  value = 15,
                  min = 2,
                  max = 50,
                  step = 1
                ),
                shiny::numericInput(
                  ns("dr_min_dist"),
                  "Minimum distance",
                  value = 0.1,
                  min = 0,
                  max = 0.99,
                  step = 0.05
                ),
                shiny::numericInput(
                  ns("dr_seed"),
                  "Random seed",
                  value = 10086,
                  min = 1,
                  step = 1
                )
              ),
              bslib::accordion_panel(
                title = "Plot appearance",
                shiny::numericInput(
                  ns("dr_point_size"),
                  "Point size",
                  value = 2.3,
                  min = 0.5,
                  max = 8,
                  step = 0.1
                ),
                shiny::sliderInput(
                  ns("dr_point_alpha"),
                  "Point opacity",
                  min = 0.1,
                  max = 1,
                  value = 0.85,
                  step = 0.05
                ),
                shiny::sliderInput(
                  ns("dr_ellipse_alpha"),
                  "Ellipse opacity",
                  min = 0,
                  max = 0.8,
                  value = 0.18,
                  step = 0.02
                ),
                shiny::numericInput(
                  ns("dr_ellipse_linewidth"),
                  "Ellipse line width",
                  value = 0.35,
                  min = 0,
                  max = 3,
                  step = 0.05
                ),
                shiny::checkboxInput(
                  ns("dr_show_region_labels"),
                  "Show region labels",
                  value = TRUE
                ),
                shiny::numericInput(
                  ns("dr_region_label_size"),
                  "Region label size",
                  value = 2.6,
                  min = 1,
                  max = 8,
                  step = 0.1
                ),
                colourpicker::colourInput(
                  ns("dr_color_root_ve"),
                  "Root_VE",
                  value = "#00468B"
                ),
                colourpicker::colourInput(
                  ns("dr_color_root_v1v2"),
                  "Root_V1.V2",
                  value = "#ED0000"
                ),
                colourpicker::colourInput(
                  ns("dr_color_root_v4"),
                  "Root_V4",
                  value = "#42B540"
                ),
                colourpicker::colourInput(
                  ns("dr_color_leaf_vev2"),
                  "Leaf_VE.V1.V2",
                  value = "#0099B4"
                ),
                colourpicker::colourInput(
                  ns("dr_color_leaf_v4v8"),
                  "Leaf_V4.V6.V8",
                  value = "#925E9F"
                )
              )
            ),
            shiny::actionButton(ns("DR_analyse"), "Run UMAP"),
            shiny::numericInput(
              ns("dr_plot_width"),
              "Download Plot Width (inches)",
              value = 10
            ),
            shiny::numericInput(
              ns("dr_plot_height"),
              "Download Plot Height (inches)",
              value = 7
            ),
            shiny::downloadButton(ns("dr_download_pdf"), "Download PDF")
          ),
          bslib::accordion_panel(
            title = "Normalized intensity density",
            icon = bsicons::bs_icon("activity"),
            bslib::accordion(
              open = NULL,
              bslib::accordion_panel(
                title = "Density parameters",
                shiny::selectInput(
                  ns("qc_density_group_by"),
                  "Line colour grouping",
                  choices = c(
                    "Triplicate group" = "triplicate",
                    "Individual sample" = "sample"
                  ),
                  selected = "triplicate"
                ),
                shiny::numericInput(
                  ns("qc_density_adjust"),
                  "Bandwidth adjustment",
                  value = 1,
                  min = 0.1,
                  max = 5,
                  step = 0.1
                )
              ),
              bslib::accordion_panel(
                title = "Plot appearance",
                shiny::numericInput(
                  ns("qc_density_linewidth"),
                  "Line width",
                  value = 0.65,
                  min = 0.1,
                  max = 3,
                  step = 0.05
                ),
                shiny::sliderInput(
                  ns("qc_density_alpha"),
                  "Line opacity",
                  min = 0.1,
                  max = 1,
                  value = 1,
                  step = 0.05
                ),
                shiny::numericInput(
                  ns("qc_density_base_size"),
                  "Font size",
                  value = 13,
                  min = 8,
                  max = 24,
                  step = 1
                ),
                shiny::checkboxInput(
                  ns("qc_density_show_legend"),
                  "Show legend",
                  value = FALSE
                ),
                shiny::selectInput(
                  ns("qc_density_legend_position"),
                  "Legend position",
                  choices = c(
                    "Right" = "right",
                    "Bottom" = "bottom",
                    "Top" = "top",
                    "Left" = "left"
                  ),
                  selected = "right"
                )
              )
            ),
            shiny::actionButton(
              ns("run_qc_density"),
              "RUN DENSITY",
              class = "btn btn-primary w-100"
            ),
            shiny::numericInput(
              ns("qc_density_plot_width"),
              "Download Plot Width (inches)",
              value = 8,
              min = 1,
              max = 40
            ),
            shiny::numericInput(
              ns("qc_density_plot_height"),
              "Download Plot Height (inches)",
              value = 6,
              min = 1,
              max = 40
            ),
            shiny::downloadButton(
              ns("qc_density_download_pdf"),
              "Download PDF"
            ),
            shiny::downloadButton(
              ns("qc_download_matrix"),
              "Download Normalized Matrix"
            )
          ),
          bslib::accordion_panel(
            title = "Protein coefficient of variation",
            icon = bsicons::bs_icon("bar-chart"),
            bslib::accordion(
              open = NULL,
              bslib::accordion_panel(
                title = "Histogram parameters",
                shiny::numericInput(
                  ns("qc_cv_bins"),
                  "Histogram bins",
                  value = 50,
                  min = 10,
                  max = 200,
                  step = 5
                ),
                shiny::checkboxInput(
                  ns("qc_cv_show_median"),
                  "Show median CV",
                  value = FALSE
                )
              ),
              bslib::accordion_panel(
                title = "Plot appearance",
                colourpicker::colourInput(
                  ns("qc_cv_fill_color"),
                  "Bar fill colour",
                  value = "#22c55e"
                ),
                colourpicker::colourInput(
                  ns("qc_cv_border_color"),
                  "Bar border colour",
                  value = "#FFFFFF"
                ),
                shiny::sliderInput(
                  ns("qc_cv_alpha"),
                  "Bar opacity",
                  min = 0.1,
                  max = 1,
                  value = 1,
                  step = 0.05
                ),
                shiny::numericInput(
                  ns("qc_cv_border_linewidth"),
                  "Border line width",
                  value = 0.5,
                  min = 0,
                  max = 3,
                  step = 0.05
                ),
                shiny::numericInput(
                  ns("qc_cv_base_size"),
                  "Font size",
                  value = 13,
                  min = 8,
                  max = 24,
                  step = 1
                ),
                colourpicker::colourInput(
                  ns("qc_cv_median_color"),
                  "Median line colour",
                  value = "#DC2626"
                )
              )
            ),
            shiny::actionButton(
              ns("run_qc_cv"),
              "RUN CV",
              class = "btn btn-primary w-100"
            ),
            shiny::numericInput(
              ns("qc_cv_plot_width"),
              "Download Plot Width (inches)",
              value = 10,
              min = 1,
              max = 40
            ),
            shiny::numericInput(
              ns("qc_cv_plot_height"),
              "Download Plot Height (inches)",
              value = 5,
              min = 1,
              max = 40
            ),
            shiny::downloadButton(
              ns("qc_cv_download_pdf"),
              "Download PDF"
            )
          ),
          bslib::accordion_panel(
            title = "Cumulative protein abundance",
            icon = bsicons::bs_icon("graph-up-arrow"),
          shiny::selectInput(
            ns("cum_source"),
            "Data source",
            choices = c(
              "Automatic" = "auto",
              "Active expression matrix" = "active"
            ),
            selected = "auto"
          ),
            shiny::conditionalPanel(
              "output.paper_source === 'yes'", ns = ns,
              shiny::helpText("Figure 4D · B73 and Y12 · 3 MS1 intensity curves per accession")
            ),
            shiny::conditionalPanel(
              "output.paper_source !== 'yes'", ns = ns,
              shiny::selectInput(
                ns("cum_scale"), "Active matrix scale",
                choices = c("From recorded scale" = "auto",
                            "Linear intensity" = "linear",
                            "Log2 (no additive offset)" = "log2"),
                selected = "auto"
              ),
              shiny::helpText("For an unknown imported scale, choose only if verified. Standardized or offset-transformed values cannot be treated as raw abundance."),
              shiny::selectInput(
                ns("cum_mode"),
                "Curve mode",
                choices = c(
                  "By accession (mean)" = "accession",
                  "By sample" = "sample"
                ),
                selected = "accession"
              )
            ),
            colourpicker::colourInput(
              ns("cum_col_1"),
              "Group 1 color",
              value = "#E6623C"
            ),
            colourpicker::colourInput(
              ns("cum_col_2"),
              "Group 2 color",
              value = "#3F6FA8"
            ),
            shiny::numericInput(
              ns("cum_plot_width"),
              "Download Plot Width (inches)",
              value = 8,
              min = 1,
              max = 40
            ),
            shiny::numericInput(
              ns("cum_plot_height"),
              "Download Plot Height (inches)",
              value = 5.5,
              min = 1,
              max = 40
            ),
            shiny::actionButton(
              ns("run_cum_abundance"),
              "Run Cumulative Abundance",
              class = "btn-primary pv-run-button"
            ),
            shiny::conditionalPanel(
              "output.cum_ready === 'yes'", ns = ns,
              shiny::downloadButton(ns("cum_download_pdf"), "Download PDF")
            )
          )

        )
      ),
      bslib::page_fluid(
        bslib::layout_column_wrap(
          width = 1/2,
          gap = "1rem",
          bslib::card(
            height = "520px",
            bslib::card_header("Correlation"),
            bslib::card_body(
              shiny::plotOutput(ns("cor_res"), height = "430px")
            )
          ),
          bslib::card(
            height = "520px",
            bslib::card_header("Expression pattern"),
            bslib::card_body(
              shiny::plotOutput(ns("expression_pattern"), height = "430px")
            )
          ),
          bslib::card(
            height = "520px",
            bslib::card_header("Dimensionality reduction analyse"),
            bslib::card_body(
              shiny::plotOutput(ns("DR_Reproduction"), height = "430px")
            )
          ),
          bslib::card(
            height = "520px",
            bslib::card_header("Normalized intensity density"),
            bslib::card_body(
              shiny::plotOutput(ns("qc_density_plot"), height = "430px")
            )
          )
        ),
        shiny::div(style = "height: 1rem;"),
        bslib::layout_column_wrap(
          width = 1/2,
          gap = "1rem",
          bslib::card(
            height = "440px",
            bslib::card_header("Protein coefficient of variation"),
            bslib::card_body(
              shiny::plotOutput(ns("qc_cv_plot"), height = "350px")
            )
          ),
          shiny::conditionalPanel(
            "output.cum_ready === 'yes'", ns = ns,
            bslib::card(
              bslib::card_header(
                "Cumulative protein abundance",
                shiny::textOutput(ns("cum_origin"), inline = TRUE)
              ),
              bslib::card_body(
                shiny::plotOutput(ns("cum_abundance_plot"), height = "380px")
              )
            )
          )
        )
      )
    )
  )
}

#' Overview Server Module
#' Server-side logic for the overview analysis module
#' @param id Character string specifying the namespace id
#' @param shared_state Reactive values shared across modules
#' @return A module server function that handles the overview analysis logic
#' @import shiny
#' @importFrom dplyr left_join mutate select case_when
#' @importFrom stringr str_split str_remove_all
#' @importFrom ComplexHeatmap Heatmap rowAnnotation draw
#' @importFrom circlize colorRamp2
#' @importFrom grid gpar grid.text
#' @importFrom grDevices pdf dev.off
#' @importFrom matrixStats rowVars
#' @importFrom Rtsne Rtsne
#' @importFrom umap umap
#' @importFrom vegan metaMDS
#' @importFrom ggsci scale_color_lancet scale_fill_lancet
#' @importFrom gridExtra grid.arrange
#' @importFrom ggplot2 ggplot aes geom_point stat_ellipse theme_bw labs geom_col geom_boxplot geom_density geom_histogram geom_text theme_minimal theme element_text
#' @name overview_server
#' @export
#'
utils::globalVariables(c(
  "tissue", "tissue2", "species", "Type", "Species",
  "V1", "V2", "SampleType", "UMAP1", "UMAP2", "Group", "Region"
))

overview_server <- function(id, shared_state) {
  shiny::moduleServer(id, function(input, output, session) {

    standardize_overview_matrix <- function(data) {
      matrix <- base::as.matrix(data)
      storage.mode(matrix) <- "numeric"
      matrix[!is.finite(matrix)] <- NA_real_
      if (base::ncol(matrix) == 0L) return(matrix)
      for (j in base::seq_len(base::ncol(matrix))) {
        observed <- matrix[, j]
        center <- if (base::any(is.finite(observed))) {
          stats::median(observed[is.finite(observed)])
        } else {
          0
        }
        matrix[, j] <- observed - center
      }
      matrix
    }

    impute_overview_matrix <- function(data) {
      matrix <- base::as.matrix(data)
      storage.mode(matrix) <- "numeric"
      matrix[!is.finite(matrix)] <- NA_real_
      for (j in base::seq_len(base::ncol(matrix))) {
        missing <- is.na(matrix[, j])
        if (base::any(missing)) {
          replacement <- if (base::any(!missing)) {
            stats::median(matrix[!missing, j])
          } else {
            0
          }
          matrix[missing, j] <- replacement
        }
      }
      matrix
    }

    rv <- shiny::reactiveValues(
      sample_info = NULL,
      load_success = FALSE,
      transformed_matrix = NULL,
      normalized_matrix = NULL, imputed_matrix = NULL, imputed_correlation = NULL,
      cor_results = NULL,
      exp_results = NULL,
      qc_density_result = NULL,
      qc_cv_result = NULL,
      cum_curves = NULL
    )

    shiny::observeEvent(input$load_data, {
      tryCatch({
        step4 <- NULL
        step5 <- NULL; step6 <- NULL
        active <- shared_state$dataset
        if (inherits(active, "ProtVis_dataset") && length(active$checkpoint_info$lineage)) {
          step4 <- .pv_stage_object(active, "transformation")
          step5 <- .pv_stage_object(active, "imputation")
          step6 <- .pv_stage_object(active, "normalization")
          # The normalization module also supports in-memory results without a snapshot.
          if (is.null(step6) && !is.null(active$analysis_results$normalization)) step6 <- active
        } else if (!base::is.null(shared_state$workdir)) {
          step4_path <- base::file.path(
            shared_state$workdir, "Step4_data_transformed.rda"
          )
          step6_path <- base::file.path(
            shared_state$workdir, "Step6_data_normalization.rda"
          )
          step4 <- .protvis_load_stage_dataset(
            step4_path, expression_names = "transformed"
          )
          step6 <- .protvis_load_stage_dataset(
            step6_path, expression_names = "normalized_data"
          ); step5_path <- base::file.path(shared_state$workdir, "Step5_data_imputation.rda"); step5 <- .protvis_load_stage_dataset(step5_path, expression_names = c("imputed_data", "imputed", "imputation"))
        }

        if (!base::is.null(step4) && !base::is.null(step6)) {
          transformed_mat <- base::as.matrix(step4$expression_data)
          normalized_mat <- base::as.matrix(step6$expression_data)
          storage.mode(transformed_mat) <- "numeric"
          storage.mode(normalized_mat) <- "numeric"

          rv$sample_info <- step6$sample_info
          rv$transformed_matrix <- transformed_mat
          rv$normalized_matrix <- normalized_mat
          if (is.null(active)) shared_state$dataset <- step6
          notice <- paste0(
            "✅ Transformed (Step4) and normalized (Step6) ",
            "ProtVis_dataset stages loaded."
          )
        } else if (inherits(shared_state$dataset, "ProtVis_dataset")) {
          matrix <- base::as.matrix(shared_state$dataset$expression_data)
          storage.mode(matrix) <- "numeric"
          rv$sample_info <- shared_state$dataset$sample_info
          rv$transformed_matrix <- NULL
          rv$normalized_matrix <- matrix
          notice <- paste0(
            "⚠️ Step4/Step6 snapshots were unavailable. QC uses the current ",
            "ProtVis_dataset; the built-in UMAP preset requires ",
            "Step4_data_transformed.rda."
          )
        } else {
          stop(
            "Run transformation and normalization before loading the overview."
          )
        }

        rv$cor_results <- NULL
        rv$exp_results <- NULL
        rv$qc_density_result <- NULL
        rv$qc_cv_result <- NULL
        rv$cum_curves <- NULL
        imputed_mat <- NULL; if (!base::is.null(step5)) { imputed_mat <- base::as.matrix(step5$expression_data); storage.mode(imputed_mat) <- "numeric"; rn_imp <- rownames(imputed_mat); if (!base::is.null(rn_imp) && any(startsWith(rn_imp, "REV__"))) imputed_mat <- imputed_mat[!startsWith(rn_imp, "REV__"), , drop = FALSE] }; rv$imputed_matrix <- imputed_mat; rv$imputed_correlation <- if (!base::is.null(step5) && !base::is.null(step5$analysis_results$imputation$correlation)) step5$analysis_results$imputation$correlation else if (inherits(shared_state$dataset, "ProtVis_dataset")) shared_state$dataset$analysis_results$imputation$correlation else NULL; rv$load_success <- TRUE
        shiny::showNotification(notice, type = "message")
      }, error = function(e) {
        shiny::showNotification(
          base::paste("Error loading data:", e$message),
          type = "error"
        )
        rv$load_success <- FALSE; rv$imputed_matrix <- NULL; rv$imputed_correlation <- NULL
        rv$transformed_matrix <- NULL
        rv$normalized_matrix <- NULL
        rv$cor_results <- NULL
        rv$exp_results <- NULL
        rv$qc_density_result <- NULL
        rv$qc_cv_result <- NULL
        rv$cum_curves <- NULL
      })
    })

    output$load_status_panel <- shiny::renderUI({
      if (isTRUE(rv$load_success)) {
        items <- list(
          shiny::span("✅ Data loaded successfully", style = "color: green;"),
          shiny::br()
        )
        if (!base::is.null(rv$transformed_matrix)) {
          items <- base::c(
            items,
            list(base::paste(
              "Transformed data:",
              base::nrow(rv$transformed_matrix), "proteins,",
              base::ncol(rv$transformed_matrix), "samples"
            ), shiny::br())
          )
        }
        items <- base::c(
          items,
          list(base::paste(
            "Normalized data:",
            base::nrow(rv$normalized_matrix), "proteins,",
            base::ncol(rv$normalized_matrix), "samples"
          ))
        )
        do.call(shiny::div, items)
      } else {
        shiny::span("❌ Data not loaded", style = "color: red;")
      }
    })

    shiny::observeEvent(input$run_correlation, {
      shiny::req(!base::is.null(rv$imputed_correlation) || !base::is.null(rv$imputed_matrix) || !base::is.null(rv$normalized_matrix) || (inherits(shared_state$dataset, "ProtVis_dataset") && !base::is.null(shared_state$dataset$analysis_results$imputation$correlation)))

      shiny::withProgress(message = "Calculating correlations...", value = 0.5, {
        cor_method <- base::tolower(input$cor_method); stored_cor <- if (!base::is.null(rv$imputed_correlation)) rv$imputed_correlation else if (inherits(shared_state$dataset, "ProtVis_dataset")) shared_state$dataset$analysis_results$imputation$correlation else NULL; use_stored_cor <- identical(cor_method, "pearson") && !base::is.null(stored_cor); matrix <- if (use_stored_cor) base::as.matrix(stored_cor) else { tmp <- base::as.matrix(if (!base::is.null(rv$imputed_matrix)) rv$imputed_matrix else rv$normalized_matrix); rn_tmp <- rownames(tmp); if (!base::is.null(rn_tmp) && any(startsWith(rn_tmp, "REV__"))) tmp <- tmp[!startsWith(rn_tmp, "REV__"), , drop = FALSE]; tmp }
        storage.mode(matrix) <- "numeric"
        if (base::ncol(matrix) < 2L) {
          shiny::showNotification(
            "At least two samples are required for correlation analysis.",
            type = "error"
          )
          rv$cor_results <- NULL
          return()
        }
        result <- tryCatch(
          if (use_stored_cor) matrix else stats::cor(
            matrix,
            method = base::tolower(input$cor_method),
            use = "pairwise.complete.obs"
          ),
          error = function(e) {
            shiny::showNotification(
              paste("Correlation failed:", conditionMessage(e)),
              type = "error"
            )
            NULL
          }
        )
        if (!base::is.null(result)) {
          # Constant or entirely missing samples have undefined correlation.
          # Preserve that information in the result; the heatmap converts it
          # to a neutral display value without modifying the dataset.
          diag(result) <- 1
        }
        rv$cor_results <- result
        if (!base::is.null(result)) {
          .protvis_record_shared_run(
            shared_state,
            module = "overview_correlation",
            method = base::tolower(input$cor_method),
            category = "qc",
            parameters = list(
              method = base::tolower(input$cor_method),
              cluster_rows = isTRUE(input$cor_cluster_rows),
              cluster_columns = isTRUE(input$cor_cluster_columns)
            ),
            matrices = list(correlation_matrix = result),
            plot_data = list(
              correlation_matrix = as.data.frame(result)
            ),
            plot_config = list(
              color_min = input$cor_color_min,
              color_max = input$cor_color_max,
              low_color = input$cor_low_color,
              mid_color = input$cor_mid_color,
              high_color = input$cor_high_color
            )
          )
        }
        shiny::incProgress(1, detail = "Done")
      })
    })

    make_metadata_annotation <- function(matrix) {
      metadata_share <- base::data.frame(
        sample_id = base::colnames(matrix), stringsAsFactors = FALSE
      )
      info <- rv$sample_info
      if (base::is.null(info) || !is.data.frame(info)) {
        info <- base::data.frame(sample_id = character(),
                                 stringsAsFactors = FALSE)
      }
      info_index <- match(metadata_share$sample_id, info$sample_id)
      if ("maxquant_id" %in% base::colnames(info)) {
        fallback_index <- match(metadata_share$sample_id, info$maxquant_id)
        info_index[is.na(info_index)] <- fallback_index[is.na(info_index)]
      }
      for (column in base::setdiff(base::colnames(info), "sample_id")) {
        metadata_share[[column]] <- info[[column]][info_index]
      }
      tissue_values <- if ("tissue2" %in% names(metadata_share)) {
        as.character(metadata_share$tissue2)
      } else if ("tissue" %in% names(metadata_share)) {
        as.character(metadata_share$tissue)
      } else {
        rep(NA_character_, nrow(metadata_share))
      }
      tissue_lower <- tolower(tissue_values)
      tissue_values[grepl("root|below[ ._-]*ground|underground", tissue_lower)] <- "Root"
      tissue_values[grepl("leaf|shoot|stem|above[ ._-]*ground|aerial", tissue_lower)] <- "Shoot"
      sample_lower <- tolower(metadata_share$sample_id)
      fallback_tissue <- ifelse(
        grepl("root|below[ ._-]*ground|underground", sample_lower), "Root",
        ifelse(grepl("leaf|shoot|stem|above[ ._-]*ground|aerial", sample_lower),
               "Shoot", NA_character_)
      )
      channel <- suppressWarnings(as.integer(sub("^([0-9]+)_.*$", "\\1", metadata_share$sample_id)))
      fallback_tissue[is.na(fallback_tissue) & !is.na(channel) & channel <= 3L] <- "Root"
      fallback_tissue[is.na(fallback_tissue) & !is.na(channel) & channel >= 4L] <- "Shoot"
      tissue_values[is.na(tissue_values) | !nzchar(tissue_values) |
                      tissue_values == "NA" | tissue_values == "All samples"] <-
        fallback_tissue[is.na(tissue_values) | !nzchar(tissue_values) |
                         tissue_values == "NA" | tissue_values == "All samples"]
      tissue_values[is.na(tissue_values) | !nzchar(tissue_values)] <- "All samples"
      metadata_share$tissue2 <- tissue_values
      metadata_share$species <- if ("species" %in% names(metadata_share)) {
        as.character(metadata_share$species)
      } else {
        ifelse(grepl("B73", metadata_share$sample_id, ignore.case = TRUE),
               "Zea mays ssp. mays",
               ifelse(grepl("Y12", metadata_share$sample_id,
                            ignore.case = TRUE),
                      "Zea mays ssp. mexicana", "All samples"))
      }
      metadata_share$species[is.na(metadata_share$species) |
                               !nzchar(metadata_share$species)] <- "All samples"
      metadata_share$group <- .protvis_sample_group_values(
        rv$sample_info,
        metadata_share$sample_id,
        mode = "triplicate"
      )
      group_colors <- .protvis_group_palette(metadata_share$group)
      ComplexHeatmap::rowAnnotation(
        Group = base::as.matrix(metadata_share["group"]),
        Tissue = base::as.matrix(metadata_share["tissue2"]),
        Species = base::as.matrix(metadata_share["species"]),
        col = base::list(
          Group = group_colors,
          Tissue = c("Shoot" = "#65a30d", "Root" = "#c2410c",
                     "Leaf" = "#65a30d", "Pulvinus" = "#a16207",
                     "Stem" = "#166534",
                     "Shoot.tip" = "#2563eb", "All samples" = "#94a3b8"),
          Species = c("Zea mays ssp. mays" = "#f59e0b",
                      "Zea mays ssp. mexicana" = "#84cc16",
                      "All samples" = "#94a3b8")
        ),
        show_legend = c(
          Group = FALSE,
          Tissue = TRUE,
          Species = TRUE
        ),
        annotation_name_gp = grid::gpar(
          fontsize = 7, fontfamily = "sans", fontface = "plain"
        ),
        annotation_legend_param = base::list(
          Tissue = base::list(
            title_gp = grid::gpar(
              fontsize = 7, fontfamily = "sans", fontface = "plain"
            ),
            labels_gp = grid::gpar(
              fontsize = 7, fontfamily = "sans", fontface = "plain"
            )
          ),
          Species = base::list(
            title_gp = grid::gpar(
              fontsize = 7, fontfamily = "sans", fontface = "plain"
            ),
            labels_gp = grid::gpar(
              fontsize = 7, fontfamily = "sans", fontface = "plain"
            )
          )
        )
      )
    }

    cor_heatmap <- shiny::reactive({
      shiny::req(isTRUE(rv$load_success))
      shiny::req(!base::is.null(rv$cor_results))
      shiny::req(!base::is.null(rv$sample_info))

      ha <- make_metadata_annotation(rv$normalized_matrix)

      min_break <- input$cor_color_min
      max_break <- input$cor_color_max
      shiny::validate(shiny::need(
        is.finite(min_break) && is.finite(max_break) && min_break < max_break,
        "Correlation color limits must be finite and min < max."
      ))
      mid_break <- (min_break + max_break) / 2
      heatmap_matrix <- rv$cor_results
      heatmap_matrix[!is.finite(heatmap_matrix)] <- 0
      sample_groups <- .protvis_sample_group_values(
        rv$sample_info,
        base::rownames(heatmap_matrix),
        mode = "triplicate"
      )
      sample_groups <- base::factor(
        sample_groups,
        levels = base::unique(sample_groups)
      )

      ComplexHeatmap::Heatmap(
        heatmap_matrix,
        right_annotation = ha,
        row_split = sample_groups,
        column_split = sample_groups,
        cluster_row_slices = FALSE,
        cluster_column_slices = FALSE,
        row_gap = grid::unit(1.2, "mm"),
        column_gap = grid::unit(1.2, "mm"),
        row_title = NULL,
        column_title = NULL,
        cluster_rows = isTRUE(input$cor_cluster_rows),
        cluster_columns = isTRUE(input$cor_cluster_columns),
        show_row_names = TRUE,
        show_column_names = isTRUE(input$cor_show_column_names),
        row_names_gp = grid::gpar(
          fontsize = 7, fontfamily = "sans", fontface = "plain"
        ),
        column_names_gp = grid::gpar(
          fontsize = 7, fontfamily = "sans", fontface = "plain"
        ),
        border = "black",
        na_col = "#d1d5db",
        name = "r",
        col = circlize::colorRamp2(
          breaks = c(min_break, mid_break, max_break),
          colors = c(
            input$cor_low_color,
            input$cor_mid_color,
            input$cor_high_color
          )
        ),
        heatmap_legend_param = base::list(
          title_gp = grid::gpar(
            fontsize = 7, fontfamily = "sans", fontface = "plain"
          ),
          labels_gp = grid::gpar(
            fontsize = 7, fontfamily = "sans", fontface = "plain"
          )
        ),
        cell_fun = if (isTRUE(input$cor_show_numbers)) function(j, i, x, y, width, height, fill) {
          grid::grid.text(
            label = if (is.finite(rv$cor_results[i, j])) {
              base::round(rv$cor_results[i, j], 2)
            } else {
              "NA"
            },
            x = x,
            y = y,
            gp = grid::gpar(
              fontsize = 6, col = "white",
              fontfamily = "sans", fontface = "plain"
            )
          )
        } else NULL
      )
    })

    output$cor_res <- shiny::renderPlot({
      shiny::validate(
        shiny::need(isTRUE(rv$load_success), "")
      )
      shiny::validate(
        shiny::need(!base::is.null(rv$cor_results), "")
      )

      tryCatch({
        if (.pf_is_pub_corr(rv$cor_results)) {
          .pf_corr(rv$cor_results, panel_label = "", low_col = input$cor_low_color %||% "#80B8CF", mid_col = input$cor_mid_color %||% "#FFFFFF", high_col = input$cor_high_color %||% "#E19782", min_val = input$cor_color_min %||% -0.5, max_val = input$cor_color_max %||% 1.0, method_label = paste(input$cor_method %||% "Pearson", "r"))
          } else {
          ht <- cor_heatmap()
        shiny::req(!base::is.null(ht))
        ComplexHeatmap::draw(ht)
        }
      }, error = function(e) {
        graphics::plot.new()
        graphics::text(0.5, 0.5, paste("Correlation unavailable:",
                                       conditionMessage(e)), cex = 0.9)
      })
    })

    output$cor_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0("correlation_heatmap_", base::Sys.Date(), ".pdf")
      },
      content = function(file) {
        shiny::req(isTRUE(rv$load_success))
        shiny::req(!base::is.null(rv$cor_results))

        if (.pf_is_pub_corr(rv$cor_results)) {
          return(.pf_corr_pdf(file, rv$cor_results, panel_label = "", low_col = input$cor_low_color %||% "#80B8CF", mid_col = input$cor_mid_color %||% "#FFFFFF", high_col = input$cor_high_color %||% "#E19782", min_val = input$cor_color_min %||% -0.5, max_val = input$cor_color_max %||% 1.0, method_label = paste(input$cor_method %||% "Pearson", "r"), width = input$cor_plot_width, height = input$cor_plot_height))
          }
        grDevices::pdf(
          file,
          width = input$cor_plot_width,
          height = input$cor_plot_height
        )
        ComplexHeatmap::draw(cor_heatmap())
        grDevices::dev.off()
      }
    )

    # Download the computed sample-by-sample correlation matrix without
    # rendering another table in the UI. Keep undefined pairwise correlations
    # as NA in the exported file rather than replacing them with heatmap display
    # values.
    output$cor_download_table <- shiny::downloadHandler(
      filename = function() {
        method <- base::tolower(input$cor_method %||% "pearson")
        base::paste0(
          "correlation_matrix_", method, "_", base::Sys.Date(), ".csv"
        )
      },
      content = function(file) {
        shiny::req(isTRUE(rv$load_success))
        shiny::req(!base::is.null(rv$cor_results))

        result <- base::as.data.frame(
          rv$cor_results,
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
        result <- base::data.frame(
          Sample = base::rownames(rv$cor_results),
          result,
          check.names = FALSE,
          stringsAsFactors = FALSE
        )
        utils::write.csv(
          result,
          file = file,
          row.names = FALSE,
          na = "NA"
        )
      }
    )

    shiny::observeEvent(input$run_expression, {
      shiny::req(rv$normalized_matrix)

      shiny::withProgress(message = "Analyzing expression patterns...", value = 0.5, {
        mat <- rv$normalized_matrix
        mat <- base::as.matrix(mat)
        storage.mode(mat) <- "numeric"
        row_vars <- matrixStats::rowVars(mat, na.rm = TRUE)
        row_vars[!is.finite(row_vars)] <- -Inf

        top_n <- base::min(input$exp_top_n, base::nrow(mat))
        top_idx <- base::order(row_vars, decreasing = TRUE)[base::seq_len(top_n)]
        mat <- mat[top_idx, , drop = FALSE]

        if (isTRUE(input$exp_scale) && input$exp_scale_method != "none") {
          if (identical(input$exp_scale_method, "column")) {
            mat <- base::scale(mat)
          } else {
            mat <- base::t(base::scale(base::t(mat)))
          }
          mat[!is.finite(mat)] <- NA_real_
        }

        rv$exp_results <- base::as.data.frame(
          mat, stringsAsFactors = FALSE, check.names = FALSE
        )
        .protvis_record_shared_run(
          shared_state,
          module = "overview_expression_pattern",
          method = if (isTRUE(input$exp_scale)) {
            paste0("top_variance_", input$exp_scale_method)
          } else {
            "top_variance_unscaled"
          },
          category = "qc",
          parameters = list(
            top_n = top_n,
            scale = isTRUE(input$exp_scale),
            scale_method = input$exp_scale_method,
            cluster_rows = isTRUE(input$exp_cluster_rows),
            cluster_columns = isTRUE(input$exp_cluster_columns)
          ),
          matrices = list(expression_pattern = mat),
          tables = list(
            expression_pattern = data.frame(
              protein_id = rownames(mat),
              mat,
              check.names = FALSE,
              stringsAsFactors = FALSE
            )
          ),
          plot_data = list(expression_pattern = as.data.frame(mat))
        )
        shiny::incProgress(1, detail = "Done")
      })
    })

    exp_heatmap <- shiny::reactive({
      shiny::req(isTRUE(rv$load_success))
      shiny::req(!base::is.null(rv$exp_results))
      shiny::req(!base::is.null(rv$sample_info))

      ha <- make_metadata_annotation(rv$normalized_matrix)

      min_break <- input$exp_color_min
      max_break <- input$exp_color_max
      shiny::validate(shiny::need(
        is.finite(min_break) && is.finite(max_break) && min_break < max_break,
        "Expression color limits must be finite and min < max."
      ))
      mid_break <- (min_break + max_break) / 2
      heatmap_matrix <- base::t(base::as.matrix(rv$exp_results))
      cluster_matrix <- heatmap_matrix
      for (i in base::seq_len(base::nrow(cluster_matrix))) {
        missing <- !is.finite(cluster_matrix[i, ])
        if (base::any(missing)) {
          replacement <- stats::median(cluster_matrix[i, !missing], na.rm = TRUE)
          if (!is.finite(replacement)) replacement <- 0
          cluster_matrix[i, missing] <- replacement
        }
      }
      # Rows are samples and are split into biological triplicate groups.
      # ComplexHeatmap does not allow a categorical row_split together with a
      # precomputed row dendrogram. Use a logical cluster_rows flag instead:
      # this clusters samples within each triplicate slice while preserving the
      # group order via cluster_row_slices = FALSE.
      cluster_sample_rows <- isTRUE(input$exp_cluster_rows) &&
        base::nrow(cluster_matrix) > 1L
      column_dend <- if (isTRUE(input$exp_cluster_columns) &&
                         base::ncol(cluster_matrix) > 1L) {
        stats::hclust(stats::dist(base::t(cluster_matrix)))
      } else FALSE

      sample_groups <- .protvis_sample_group_values(
        rv$sample_info,
        base::rownames(heatmap_matrix),
        mode = "triplicate"
      )
      sample_groups <- base::factor(
        sample_groups,
        levels = base::unique(sample_groups)
      )

      ComplexHeatmap::Heatmap(
        heatmap_matrix,
        right_annotation = ha,
        row_split = sample_groups,
        cluster_row_slices = FALSE,
        row_gap = grid::unit(1.2, "mm"),
        row_title = NULL,
        cluster_rows = cluster_sample_rows,
        cluster_columns = column_dend,
        show_row_names = TRUE,
        show_column_names = isTRUE(input$exp_show_feature_names),
        row_names_gp = grid::gpar(
          fontsize = 7, fontfamily = "sans", fontface = "plain"
        ),
        column_names_gp = grid::gpar(
          fontsize = 7, fontfamily = "sans", fontface = "plain"
        ),
        border = "black",
        na_col = "#d1d5db",
        name = ifelse(isTRUE(input$exp_scale) &&
                        input$exp_scale_method != "none",
                      "Z-score", "Intensity"),
        col = circlize::colorRamp2(
          breaks = c(min_break, mid_break, max_break),
          colors = c(
            input$exp_low_color,
            input$exp_mid_color,
            input$exp_high_color
          )
        ),
        heatmap_legend_param = base::list(
          title_gp = grid::gpar(
            fontsize = 7, fontfamily = "sans", fontface = "plain"
          ),
          labels_gp = grid::gpar(
            fontsize = 7, fontfamily = "sans", fontface = "plain"
          )
        )
      )
    })

    output$expression_pattern <- shiny::renderPlot({
      shiny::validate(
        shiny::need(isTRUE(rv$load_success), "")
      )
      shiny::validate(
        shiny::need(!base::is.null(rv$exp_results), "")
      )

      tryCatch({
        ht <- exp_heatmap()
        shiny::req(!base::is.null(ht))
        ComplexHeatmap::draw(ht)
      }, error = function(e) {
        graphics::plot.new()
        graphics::text(0.5, 0.5, paste("Expression pattern unavailable:",
                                       conditionMessage(e)), cex = 0.9)
      })
    })

    output$exp_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0("expression_pattern_heatmap_", base::Sys.Date(), ".pdf")
      },
      content = function(file) {
        shiny::req(isTRUE(rv$load_success))
        shiny::req(!base::is.null(rv$exp_results))

        grDevices::pdf(
          file,
          width = input$exp_plot_width,
          height = input$exp_plot_height
        )
        ComplexHeatmap::draw(exp_heatmap())
        grDevices::dev.off()
      }
    )

    DR_results <- shiny::reactiveValues(
      reproduction = NULL
    )

    archived_umap_groups <- c(
      "Root_VE",
      "Root_V1.V2",
      "Root_V4",
      "Leaf_VE.V1.V2",
      "Leaf_V4.V6.V8"
    )

    run_archived_umap <- function(
        data,
        n_neighbors = 15L,
        min_dist = 0.1,
        seed = 10086L
    ) {
      if (base::is.null(data)) {
        stop(
          "Step4 transformed data are required for the built-in UMAP preset.",
          call. = FALSE
        )
      }

      matrix <- base::as.matrix(data)
      storage.mode(matrix) <- "numeric"

      # Match the archived Figure 3 code: select columns containing VE, V2 or
      # V4, then sort sample names before UMAP.
      selected <- base::grepl("VE|V2|V4", base::colnames(matrix))
      sample_names <- base::sort(base::colnames(matrix)[selected])
      if (base::length(sample_names) < 3L) {
        stop(
          "The built-in UMAP preset requires the five early developmental groups.",
          call. = FALSE
        )
      }
      matrix <- matrix[, sample_names, drop = FALSE]

      # Match dplyr::filter(rowSums(.) > 0) from the archived script. Rows with
      # non-finite sums are discarded just as filter() discards NA conditions.
      keep <- base::rowSums(matrix) > 0
      keep[base::is.na(keep)] <- FALSE
      matrix <- matrix[keep, , drop = FALSE]
      if (base::nrow(matrix) < 2L) {
        stop("Too few complete positive features remain for UMAP.", call. = FALSE)
      }

      n_neighbors <- base::as.integer(n_neighbors)
      min_dist <- base::as.numeric(min_dist)
      seed <- base::as.integer(seed)

      if (!base::is.finite(n_neighbors) || n_neighbors < 2L) {
        n_neighbors <- 15L
      }
      n_neighbors <- base::min(n_neighbors, base::ncol(matrix) - 1L)

      if (!base::is.finite(min_dist) || min_dist < 0 || min_dist >= 1) {
        min_dist <- 0.1
      }
      if (!base::is.finite(seed) || seed < 1L) {
        seed <- 10086L
      }

      config <- umap::umap.defaults
      config$n_neighbors <- n_neighbors
      config$min_dist <- min_dist

      base::set.seed(seed)
      fit <- umap::umap(
        base::t(matrix),
        config = config
      )
      df <- base::as.data.frame(
        fit$layout[, 1:2, drop = FALSE],
        stringsAsFactors = FALSE
      )
      base::colnames(df) <- c("UMAP1", "UMAP2")
      df$sample <- base::rownames(df)
      if (base::is.null(df$sample) || base::any(!base::nzchar(df$sample))) {
        df$sample <- sample_names
      }
      df$Genotype <- base::sub("_.*$", "", df$sample)
      df$Group <- base::sub(
        "^(B73|Y12)_", "",
        base::sub("_[123]$", "", df$sample)
      )
      df$Species <- base::ifelse(
        df$Genotype == "B73",
        "Zea mays ssp. mays",
        "Zea mays ssp. mexicana"
      )
      df$Group <- base::factor(df$Group, levels = archived_umap_groups)
      df$Region <- base::ifelse(
        df$Group %in% c("Root_VE", "Root_V1.V2"),
        "Root VE-V2",
        base::ifelse(
          df$Group == "Root_V4",
          "Root V4",
          base::ifelse(
            df$Group == "Leaf_VE.V1.V2",
            "Leaf VE-V2",
            base::ifelse(
              df$Group == "Leaf_V4.V6.V8",
              "Leaf V4-V8",
              NA_character_
            )
          )
        )
      )
      df$Region <- base::factor(
        df$Region,
        levels = c("Root VE-V2", "Root V4", "Leaf VE-V2", "Leaf V4-V8")
      )

      df <- df[!base::is.na(df$Group) & !base::is.na(df$Region), , drop = FALSE]
      if (base::nrow(df) < 3L) {
        stop("No early-development sample groups were identified for the built-in UMAP preset.",
             call. = FALSE)
      }
      df
    }

    plot_archived_umap <- function(
        df,
        point_size = 2.3,
        point_alpha = 0.85,
        ellipse_alpha = 0.18,
        ellipse_linewidth = 0.35,
        show_region_labels = TRUE,
        region_label_size = 2.6,
        group_colors = NULL
    ) {
      region_centres <- df |>
        dplyr::group_by(Region) |>
        dplyr::summarise(
          UMAP1 = base::mean(UMAP1),
          UMAP2 = base::mean(UMAP2),
          .groups = "drop"
        )

      if (base::is.null(group_colors)) {
        group_colors <- c(
          "Root_VE" = "#00468B",
          "Root_V1.V2" = "#ED0000",
          "Root_V4" = "#42B540",
          "Leaf_VE.V1.V2" = "#0099B4",
          "Leaf_V4.V6.V8" = "#925E9F"
        )
      }

      plot <- ggplot2::ggplot(df, ggplot2::aes(UMAP1, UMAP2)) +
        ggplot2::stat_ellipse(
          ggplot2::aes(group = Region, fill = Region),
          geom = "polygon",
          type = "norm",
          alpha = ellipse_alpha,
          colour = "black",
          linewidth = ellipse_linewidth,
          show.legend = FALSE
        ) +
        ggplot2::geom_point(
          ggplot2::aes(colour = Group, shape = Species),
          size = point_size,
          alpha = point_alpha
        )

      if (isTRUE(show_region_labels)) {
        plot <- plot +
          ggplot2::geom_label(
            data = region_centres,
            ggplot2::aes(
              x = UMAP1, y = UMAP2, label = Region
            ),
            inherit.aes = FALSE,
            size = region_label_size,
            label.size = NA,
            fill = scales::alpha("white", 0.65)
          )
      }

      plot +
        ggplot2::scale_color_manual(values = group_colors) +
        ggplot2::scale_fill_manual(
          values = c(
            "Root VE-V2" = "#F4A6A1",
            "Root V4" = "#E7C570",
            "Leaf VE-V2" = "#9CD6B0",
            "Leaf V4-V8" = "#9CD6B0"
          )
        ) +
        ggplot2::labs(
          title = "UMAP analysis",
          x = "UMAP 1",
          y = "UMAP 2",
          colour = "Group",
          shape = NULL
        ) +
        ggplot2::theme_bw(base_size = 9) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(
            hjust = 0.5, face = "bold"
          ),
          panel.border = ggplot2::element_rect(
            colour = "black", linewidth = 0.8
          )
        )
    }

    shiny::observeEvent(input$DR_analyse, {
      if (!isTRUE(rv$load_success)) {
        shiny::showNotification(
          "Load data before dimensionality reduction.",
          type = "warning"
        )
        return(invisible(NULL))
      }
      run_pub_umap <- function() {
        pub_meta <- .pv_pub_design()
        pub_ids <- pub_meta$sample_id
        pub_s4 <- shared_state$dataset$analysis_results$noise_correction$corrected
        if (!base::is.null(pub_s4) && base::all(pub_ids %in% base::colnames(pub_s4))) {
          res <- .pf_embed(list(S4 = pub_s4))
          base::attr(res, "pub_umap") <- TRUE
          return(res)
        }
        mat <- rv$transformed_matrix
        if (!base::is.null(mat) && base::all(pub_ids %in% base::colnames(mat))) {
          m <- base::as.matrix(mat)
          rn <- base::rownames(m)
          if (!base::is.null(rn)) {
            m <- m[!base::grepl("^REV__", rn), , drop = FALSE]
          }
          m <- m[, pub_ids, drop = FALSE]
          ok <- base::rowSums(!base::is.finite(m)) == 0 & base::rowSums(m) > 0
          m <- m[!base::is.na(ok) & ok, , drop = FALSE]
          if (!base::nrow(m)) {
            stop("No complete rows for manuscript 30-sample UMAP.")
          }
          had_seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
          if (had_seed) old_seed <- base::get(".Random.seed", envir = .GlobalEnv)
          on.exit(
            if (had_seed) {
              base::assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
              base::rm(".Random.seed", envir = .GlobalEnv)
            },
            add = TRUE
          )
          base::set.seed(10086L)
          coords <- umap::umap(base::t(m), config = umap::umap.defaults)$layout
          res <- base::data.frame(
            sample_id = base::colnames(m),
            UMAP1 = coords[, 1],
            UMAP2 = coords[, 2],
            stringsAsFactors = FALSE
          )
          base::attr(res, "pub_umap") <- TRUE
          return(res)
        }
        NULL
      }

      pub_s4 <- shared_state$dataset$analysis_results$noise_correction$corrected
      if (base::is.null(rv$transformed_matrix) && base::is.null(pub_s4)) {
        shiny::showNotification(
          paste0(
            "The built-in UMAP preset requires Step4_data_transformed.rda. ",
            "Run the Transformation step first."
          ),
          type = "error",
          duration = 8
        )
        return(invisible(NULL))
      }

      shiny::withProgress(
        message = "Running built-in UMAP preset...",
        value = 0.5,
        {
          result <- tryCatch(
            {
              pub_res <- run_pub_umap()
              if (!base::is.null(pub_res)) {
                pub_res
              } else {
                if (base::is.null(rv$transformed_matrix)) {
                  stop(paste0(
                    "The built-in UMAP preset requires Step4_data_transformed.rda. ",
                    "Run the Transformation step first."
                  ))
                }
                run_archived_umap(
              rv$transformed_matrix,
              n_neighbors = input$dr_n_neighbors,
              min_dist = input$dr_min_dist,
              seed = input$dr_seed
                )
              }
            },
            error = function(e) {
              shiny::showNotification(
                base::paste(
                  "Built-in UMAP preset failed:",
                  base::conditionMessage(e)
                ),
                type = "error",
                duration = 8
              )
              NULL
            }
          )
          DR_results$reproduction <- result
          shiny::incProgress(1, detail = "Done")
        }
      )

      if (!base::is.null(DR_results$reproduction)) {
        .protvis_record_shared_run(
          shared_state,
          module = "dimensionality_reduction",
          method = "UMAP_archived_Figure3",
          category = "dimensionality_reduction",
          parameters = list(
            source_stage = "Step4_data_transformed",
            seed = as.integer(input$dr_seed),
            n_neighbors = as.integer(input$dr_n_neighbors),
            min_dist = as.numeric(input$dr_min_dist),
            groups = archived_umap_groups,
            ellipse_regions = c(
              "Root VE-V2", "Root V4", "Leaf VE-V2", "Leaf V4-V8"
            )
          ),
          tables = list(
            archived_umap = DR_results$reproduction
          ),
          plot_data = list(
            archived_umap = DR_results$reproduction
          ),
          plot_config = list(
            point_size = input$dr_point_size,
            point_alpha = input$dr_point_alpha,
            ellipse_alpha = input$dr_ellipse_alpha,
            ellipse_linewidth = input$dr_ellipse_linewidth,
            show_region_labels = input$dr_show_region_labels,
            region_label_size = input$dr_region_label_size,
            group_colors = c(
              "Root_VE" = input$dr_color_root_ve,
              "Root_V1.V2" = input$dr_color_root_v1v2,
              "Root_V4" = input$dr_color_root_v4,
              "Leaf_VE.V1.V2" = input$dr_color_leaf_vev2,
              "Leaf_V4.V6.V8" = input$dr_color_leaf_v4v8
            )
          )
        )
      }
    })

    output$DR_Reproduction <- shiny::renderPlot({
      shiny::validate(
        shiny::need(
          !base::is.null(DR_results$reproduction),
          "Run UMAP to display the built-in preset."
        )
      )
      if (base::isTRUE(base::attr(DR_results$reproduction, "pub_umap"))) {
        .pf_umap_pub(DR_results$reproduction, .pv_pub_design())
      } else {
        print(
        plot_archived_umap(
          DR_results$reproduction,
          point_size = input$dr_point_size,
          point_alpha = input$dr_point_alpha,
          ellipse_alpha = input$dr_ellipse_alpha,
          ellipse_linewidth = input$dr_ellipse_linewidth,
          show_region_labels = input$dr_show_region_labels,
          region_label_size = input$dr_region_label_size,
          group_colors = c(
            "Root_VE" = input$dr_color_root_ve,
            "Root_V1.V2" = input$dr_color_root_v1v2,
            "Root_V4" = input$dr_color_root_v4,
            "Leaf_VE.V1.V2" = input$dr_color_leaf_vev2,
            "Leaf_V4.V6.V8" = input$dr_color_leaf_v4v8
          )
        )
      )
      }
    })

    output$dr_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0(
          "UMAP_archived_Figure3_",
          base::Sys.Date(),
          ".pdf"
        )
      },
      content = function(file) {
        shiny::req(DR_results$reproduction)
        if (base::isTRUE(base::attr(DR_results$reproduction, "pub_umap"))) {
          grDevices::pdf(
            file,
            width = input$dr_plot_width,
            height = input$dr_plot_height,
            useDingbats = FALSE
          )
         .pf_umap_pub(DR_results$reproduction, .pv_pub_design())
          grDevices::dev.off()
        } else {
          grDevices::pdf(
          file,
          width = input$dr_plot_width,
          height = input$dr_plot_height
        )
        print(
          plot_archived_umap(
            DR_results$reproduction,
            point_size = input$dr_point_size,
            point_alpha = input$dr_point_alpha,
            ellipse_alpha = input$dr_ellipse_alpha,
            ellipse_linewidth = input$dr_ellipse_linewidth,
            show_region_labels = input$dr_show_region_labels,
            region_label_size = input$dr_region_label_size,
            group_colors = c(
              "Root_VE" = input$dr_color_root_ve,
              "Root_V1.V2" = input$dr_color_root_v1v2,
              "Root_V4" = input$dr_color_root_v4,
              "Leaf_VE.V1.V2" = input$dr_color_leaf_vev2,
              "Leaf_V4.V6.V8" = input$dr_color_leaf_v4v8
            )
          )
        )
        grDevices::dev.off()
        }
      }
    )

    qc_matrix <- shiny::reactive({
      shiny::req(isTRUE(rv$load_success))
      shiny::req(rv$normalized_matrix)
      base::as.matrix(rv$normalized_matrix)
    })

    qc_long_intensity <- shiny::reactive({
      mat <- qc_matrix()
      long <- base::data.frame(
        Sample = rep(base::colnames(mat), each = base::nrow(mat)),
        Intensity = as.vector(mat),
        stringsAsFactors = FALSE
      )
      long[is.finite(long$Intensity), , drop = FALSE]
    })

    qc_sample_total_plot <- shiny::reactive({
      mat <- qc_matrix()
      total_df <- base::data.frame(
        Sample = base::colnames(mat),
        TotalIntensity = base::colSums(mat, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      ggplot2::ggplot(total_df, ggplot2::aes(x = Sample, y = TotalIntensity)) +
        ggplot2::geom_col(fill = "#2563eb") +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(title = "Sample total normalized intensity", x = NULL, y = "Total intensity")
    })

    qc_missing_rate_plot <- shiny::reactive({
      mat <- qc_matrix()
      missing_df <- base::data.frame(
        Sample = base::colnames(mat),
        MissingRate = base::colMeans(base::is.na(mat)),
        stringsAsFactors = FALSE
      )
      ggplot2::ggplot(missing_df, ggplot2::aes(x = Sample, y = MissingRate)) +
        ggplot2::geom_col(fill = "#dc2626") +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(title = "Missing value rate by sample", x = NULL, y = "Missing rate")
    })

    qc_boxplot <- shiny::reactive({
      ggplot2::ggplot(qc_long_intensity(), ggplot2::aes(x = Sample, y = Intensity)) +
        ggplot2::geom_boxplot(fill = "#38bdf8", outlier.size = 0.6,
                              na.rm = TRUE) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(title = "Normalized intensity distribution", x = NULL, y = "Intensity")
    })

    build_qc_density_plot <- function() {
      df <- qc_long_intensity()
      grouping <- input$qc_density_group_by %||% "triplicate"
      if (base::identical(grouping, "sample")) {
        df$DensityGroup <- df$Sample
        legend_title <- "Sample"
      } else {
        sample_ids <- base::unique(df$Sample)
        group_values <- .protvis_sample_group_values(
          rv$sample_info,
          sample_ids,
          mode = "triplicate"
        )
        map <- stats::setNames(group_values, sample_ids)
        df$DensityGroup <- base::unname(map[df$Sample])
        legend_title <- "Experimental group"
      }
      group_levels <- base::unique(df$DensityGroup)
      df$DensityGroup <- base::factor(
        df$DensityGroup,
        levels = group_levels
      )
      palette <- .protvis_group_palette(group_levels)

      ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = Intensity,
          color = DensityGroup,
          group = Sample
        )
      ) +
        ggplot2::geom_density(
          na.rm = TRUE,
          adjust = input$qc_density_adjust %||% 1,
          linewidth = input$qc_density_linewidth %||% 0.65,
          alpha = input$qc_density_alpha %||% 1
        ) +
        ggplot2::scale_color_manual(
          values = palette,
          drop = FALSE
        ) +
        ggplot2::theme_minimal(
          base_size = input$qc_density_base_size %||% 13
        ) +
        ggplot2::theme(
          legend.position = if (isTRUE(input$qc_density_show_legend)) {
            input$qc_density_legend_position %||% "right"
          } else {
            "none"
          },
          legend.text = ggplot2::element_text(size = 7),
          legend.title = ggplot2::element_text(size = 8)
        ) +
        ggplot2::labs(
          title = "Normalized intensity density",
          x = "Intensity",
          y = "Density",
          color = legend_title
        )
    }

    qc_pca_plot <- shiny::reactive({
      mat <- qc_matrix()
      row_sds <- apply(mat, 1, stats::sd, na.rm = TRUE)
      keep <- is.finite(row_sds) & row_sds > 0
      top_n <- base::min(input$qc_top_n, base::sum(keep))
      if (top_n > 0 && base::sum(keep) > top_n) {
        top_idx <- base::order(row_sds, decreasing = TRUE)[base::seq_len(top_n)]
        keep <- base::seq_along(row_sds) %in% top_idx
      }
      pca_mat <- base::t(mat[keep, , drop = FALSE])
      pca_mat[base::is.na(pca_mat)] <- 0
      shiny::validate(shiny::need(base::nrow(pca_mat) >= 2 && base::ncol(pca_mat) >= 2, "Need at least two samples and two variable features for PCA."))
      pca <- stats::prcomp(pca_mat, center = TRUE, scale. = TRUE)
      var_exp <- base::round(100 * (pca$sdev^2 / base::sum(pca$sdev^2))[1:2], 1)
      pca_df <- base::data.frame(Sample = base::rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2], stringsAsFactors = FALSE)
      ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, label = Sample)) +
        ggplot2::geom_point(size = 3, color = "#7c3aed") +
        ggplot2::geom_text(vjust = -0.7, size = 3) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::labs(title = "PCA of normalized proteomics samples", x = base::paste0("PC1 (", var_exp[1], "%)"), y = base::paste0("PC2 (", var_exp[2], "%)"))
    })

    build_qc_cv_plot <- function() {
      mat <- qc_matrix()
      row_mean <- base::rowMeans(mat, na.rm = TRUE)
      row_sd <- apply(mat, 1, stats::sd, na.rm = TRUE)
      cv_df <- base::data.frame(
        CV = row_sd / base::abs(row_mean),
        stringsAsFactors = FALSE
      )
      cv_df <- cv_df[base::is.finite(cv_df$CV), , drop = FALSE]

      plot <- ggplot2::ggplot(cv_df, ggplot2::aes(x = CV)) +
        ggplot2::geom_histogram(
          bins = base::as.integer(input$qc_cv_bins %||% 50L),
          fill = input$qc_cv_fill_color %||% "#22c55e",
          color = input$qc_cv_border_color %||% "#FFFFFF",
          alpha = input$qc_cv_alpha %||% 1,
          linewidth = input$qc_cv_border_linewidth %||% 0.5
        ) +
        ggplot2::theme_minimal(
          base_size = input$qc_cv_base_size %||% 13
        ) +
        ggplot2::labs(
          title = "Protein coefficient of variation",
          x = "CV",
          y = "Protein count"
        )

      if (isTRUE(input$qc_cv_show_median) && base::nrow(cv_df) > 0L) {
        plot <- plot +
          ggplot2::geom_vline(
            xintercept = stats::median(cv_df$CV, na.rm = TRUE),
            linetype = "dashed",
            linewidth = 0.7,
            color = input$qc_cv_median_color %||% "#DC2626"
          )
      }

      plot
    }

    shiny::observeEvent(input$run_qc_density, {
      shiny::req(isTRUE(rv$load_success))
      shiny::req(rv$normalized_matrix)
      rv$qc_density_result <- tryCatch(
        build_qc_density_plot(),
        error = function(e) {
          shiny::showNotification(
            paste("Density plot failed:", conditionMessage(e)),
            type = "error"
          )
          NULL
        }
      )

      if (!base::is.null(rv$qc_density_result)) {
        .protvis_record_shared_run(
          shared_state,
          module = "overview_density",
          method = "kernel_density",
          category = "qc",
          parameters = list(
            group_by = input$qc_density_group_by %||% "triplicate",
            bandwidth_adjust = input$qc_density_adjust %||% 1
          ),
          plot_config = list(
            line_width = input$qc_density_linewidth %||% 0.65,
            line_opacity = input$qc_density_alpha %||% 1,
            font_size = input$qc_density_base_size %||% 13,
            show_legend = isTRUE(input$qc_density_show_legend),
            legend_position = input$qc_density_legend_position %||% "right"
          )
        )
      }
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$run_qc_cv, {
      shiny::req(isTRUE(rv$load_success))
      shiny::req(rv$normalized_matrix)
      rv$qc_cv_result <- tryCatch(
        build_qc_cv_plot(),
        error = function(e) {
          shiny::showNotification(
            paste("CV plot failed:", conditionMessage(e)),
            type = "error"
          )
          NULL
        }
      )

      if (!base::is.null(rv$qc_cv_result)) {
        .protvis_record_shared_run(
          shared_state,
          module = "overview_protein_cv",
          method = "coefficient_of_variation",
          category = "qc",
          parameters = list(
            formula = "sd / abs(mean)",
            histogram_bins = base::as.integer(input$qc_cv_bins %||% 50L)
          ),
          plot_config = list(
            fill_color = input$qc_cv_fill_color %||% "#22c55e",
            border_color = input$qc_cv_border_color %||% "#FFFFFF",
            bar_opacity = input$qc_cv_alpha %||% 1,
            border_line_width = input$qc_cv_border_linewidth %||% 0.5,
            font_size = input$qc_cv_base_size %||% 13,
            show_median = isTRUE(input$qc_cv_show_median),
            median_line_color = input$qc_cv_median_color %||% "#DC2626"
          )
        )
      }
    }, ignoreInit = TRUE)

    output$qc_summary <- shiny::renderPrint({
      mat <- qc_matrix()
      cat("Proteomics QC summary\n")
      cat("Proteins/features:", base::nrow(mat), "\n")
      cat("Samples:", base::ncol(mat), "\n")
      cat("Overall missing rate:", base::round(base::mean(base::is.na(mat)), 4), "\n")
      cat("Median sample intensity range:", base::paste(base::round(base::range(apply(mat, 2, stats::median, na.rm = TRUE)), 4), collapse = " - "), "\n")
    })

    safe_qc_plot <- function(plot_function) {
      tryCatch({
        print(plot_function())
      }, error = function(e) {
        graphics::plot.new()
        graphics::text(
          0.5, 0.5, paste("QC plot unavailable:", conditionMessage(e)),
          cex = 0.85
        )
      })
    }

    output$qc_sample_total_plot <- shiny::renderPlot(
      safe_qc_plot(qc_sample_total_plot), height = 280
    )
    output$qc_missing_rate_plot <- shiny::renderPlot(
      safe_qc_plot(qc_missing_rate_plot), height = 180
    )
    output$qc_boxplot <- shiny::renderPlot(
      safe_qc_plot(qc_boxplot), height = 260
    )
    output$qc_density_plot <- shiny::renderPlot({
      shiny::validate(
        shiny::need(
          !base::is.null(rv$qc_density_result),
          "Set parameters and click RUN DENSITY to display the plot."
        )
      )
      print(build_qc_density_plot())
    }, height = 430)
    output$qc_pca_plot <- shiny::renderPlot(
      safe_qc_plot(qc_pca_plot), height = 220
    )
    output$qc_cv_plot <- shiny::renderPlot({
      shiny::validate(
        shiny::need(
          !base::is.null(rv$qc_cv_result),
          "Set parameters and click RUN CV to display the plot."
        )
      )
      print(build_qc_cv_plot())
    }, height = 350)

    output$qc_density_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0(
          "normalized_intensity_density_",
          base::Sys.Date(),
          ".pdf"
        )
      },
      content = function(file) {
        grDevices::pdf(
          file,
          width = input$qc_density_plot_width,
          height = input$qc_density_plot_height
        )
        shiny::req(rv$qc_density_result)
        print(build_qc_density_plot())
        grDevices::dev.off()
      }
    )

    output$qc_cv_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0(
          "protein_coefficient_of_variation_",
          base::Sys.Date(),
          ".pdf"
        )
      },
      content = function(file) {
        grDevices::pdf(
          file,
          width = input$qc_cv_plot_width,
          height = input$qc_cv_plot_height
        )
        shiny::req(rv$qc_cv_result)
        print(build_qc_cv_plot())
        grDevices::dev.off()
      }
    )

    output$qc_download_matrix <- shiny::downloadHandler(
      filename = function() {
        base::paste0("overview_normalized_matrix_", base::Sys.Date(), ".csv")
      },
      content = function(file) {
        mat <- qc_matrix()
        out <- base::data.frame(ID = base::rownames(mat), mat, check.names = FALSE)
        utils::write.csv(out, file, row.names = FALSE)
      }
    )

    paper_source <- shiny::reactive({
      source <- input$cum_source %||% "auto"
      if (!identical(source, "auto")) return(FALSE)
      .pv_figure4d_source(shared_state$dataset)
    })
    output$paper_source <- shiny::renderText(if (isTRUE(paper_source())) "yes" else "no")
    shiny::outputOptions(output, "paper_source", suspendWhenHidden = FALSE)
    paper_curves <- shiny::reactive(.pv_figure4d_curves())

    draw_cum_abundance_plot <- function(curves, col1 = "#E6623C", col2 = "#3F6FA8") {
      shiny::req(!base::is.null(curves), base::nrow(curves) > 0L)
      raw_groups <- base::unique(base::as.character(curves$group))
      priority <- base::c("B73", "Y12")
      groups <- base::c(priority[priority %in% raw_groups], raw_groups[!raw_groups %in% priority])
      n_grp <- base::length(groups)
      if (n_grp == 1L) {
        palette_cols <- col1
        line_types <- "solid"
      } else if (n_grp == 2L) {
        palette_cols <- c(col1, col2)
        line_types <- base::c(1L, 2L)
      } else {
        extra_cols <- grDevices::hcl.colors(n_grp - 2L, "Dark 2")
        palette_cols <- c(col1, col2, extra_cols)
        line_types <- base::rep_len(base::c(1L, 2L), n_grp)
      }
      base::names(palette_cols) <- groups
      base::names(line_types) <- groups

      x_max <- base::max(curves$rank, na.rm = TRUE)
      old_par <- graphics::par(no.readonly = TRUE)
      base::on.exit(graphics::par(old_par), add = TRUE)
      if (identical(curves$type[[1L]], "precursor")) {
        graphics::par(mar = c(3.2, 4.5, 1.2, 1), las = 1, lwd = 0.6)
        graphics::plot(NULL, xlim = c(0, x_max), ylim = c(0, 1.03),
                       axes = FALSE, xlab = "", ylab = "")
        graphics::axis(1)
        graphics::axis(2, at = seq(0, 1, by = 0.2))
        graphics::box()
        graphics::abline(h = c(0, 1), lty = 3, lwd = 0.6)
        for (channel in unique(curves$curve)) {
          part <- curves[curves$curve == channel, , drop = FALSE]
          group <- part$group[[1L]]
          graphics::lines(part$rank, part$cumulative, col = palette_cols[[group]],
                          lty = line_types[[group]], lwd = 0.6)
        }
        graphics::mtext("Cumulative abundance", side = 2, line = 2.6, las = 0, cex = 0.9)
        graphics::mtext("Proteins ranked high to low", side = 1, line = 2.2, cex = 0.9)
        graphics::legend("center", legend = groups, col = palette_cols,
                         lty = line_types, lwd = 1.4, bty = "n")
        return(invisible(NULL))
      }
      x_upper <- base::max(10000, base::ceiling(x_max / 2000) * 2000)
      graphics::par(mar = c(4.5, 4.5, 1.2, 1.5), las = 1, bty = "o")

      graphics::plot(
        NA,
        xlim = c(0, x_upper),
        ylim = c(0, 1.03),
        xlab = "Proteins ranked high to low",
        ylab = "Cumulative abundance",
        main = "",
        xaxt = "n",
        yaxt = "n"
      )
      graphics::axis(2, at = base::seq(0, 1, by = 0.2), labels = base::sprintf("%.1f", base::seq(0, 1, by = 0.2)))
      graphics::axis(1, at = base::seq(0, x_upper, by = 2000))
      graphics::abline(h = c(0, 1), lty = 3L, col = "#333333")

      has_type <- "type" %in% base::colnames(curves)
      has_curve <- "curve" %in% base::colnames(curves)
      if (has_type) {
        mean_df <- curves[curves$type == "mean", , drop = FALSE]
        has_mean <- base::nrow(mean_df) > 0L
        sample_df <- curves[curves$type == "sample", , drop = FALSE]
        if (base::nrow(sample_df) > 0L) {
          cids <- base::unique(base::as.character(sample_df$curve))
          for (cid in cids) {
            sub_df <- sample_df[sample_df$curve == cid, , drop = FALSE]
            sub_df <- sub_df[base::order(sub_df$rank), , drop = FALSE]
            grp <- base::as.character(sub_df$group[1L])
            graphics::lines(
              sub_df$rank,
              sub_df$cumulative,
              col = grDevices::adjustcolor((if (!base::is.na(grp) && grp %in% base::names(palette_cols)) palette_cols[[grp]] else col1), alpha.f = if (has_mean) 0.16 else 0.7),
              lty = (if (!base::is.na(grp) && grp %in% base::names(line_types)) line_types[[grp]] else 1L),
              lwd = if (has_mean) 1.1 else 1.5
            )
          }
        }
        if (has_mean) {
          for (grp in groups) {
            sub_df <- mean_df[mean_df$group == grp, , drop = FALSE]
            if (base::nrow(sub_df) == 0L) next
            sub_df <- sub_df[base::order(sub_df$rank), , drop = FALSE]
            graphics::lines(
              sub_df$rank,
              sub_df$cumulative,
              col = (if (!base::is.na(grp) && grp %in% base::names(palette_cols)) palette_cols[[grp]] else col1),
              lty = (if (!base::is.na(grp) && grp %in% base::names(line_types)) line_types[[grp]] else 1L),
              lwd = 2.2
            )
          }
        }
      } else if (has_curve) {
        curve_ids <- base::unique(base::as.character(curves$curve))
        for (cid in curve_ids) {
          sub_df <- curves[curves$curve == cid, , drop = FALSE]
          sub_df <- sub_df[base::order(sub_df$rank), , drop = FALSE]
          grp <- base::as.character(sub_df$group[1L])
          graphics::lines(
            sub_df$rank,
            sub_df$cumulative,
            col = grDevices::adjustcolor((if (!base::is.na(grp) && grp %in% base::names(palette_cols)) palette_cols[[grp]] else col1), alpha.f = 0.7),
            lty = (if (!base::is.na(grp) && grp %in% base::names(line_types)) line_types[[grp]] else 1L),
            lwd = 1.5
          )
        }
      } else {
        for (grp in groups) {
          sub_df <- curves[curves$group == grp, , drop = FALSE]
          sub_df <- sub_df[base::order(sub_df$rank), , drop = FALSE]
          graphics::lines(
            sub_df$rank,
            sub_df$cumulative,
            col = (if (!base::is.na(grp) && grp %in% base::names(palette_cols)) palette_cols[[grp]] else col1),
            lty = (if (!base::is.na(grp) && grp %in% base::names(line_types)) line_types[[grp]] else 1L),
            lwd = 2.5
          )
        }
      }

      graphics::legend(
        x = "bottom",
        legend = groups,
        col = base::unname(palette_cols[groups]),
        lty = base::unname(line_types[groups]),
        lwd = 2.2,
        seg.len = 3,
        bty = "n",
        inset = c(0, 0.06)
      )
    }

    compute_cum_abundance_curves <- function(show_warning = FALSE) { base::tryCatch({
      rv$cum_error <- NULL
      if (is.na(paper_source())) {
        stop("B73/Y12 samples detected but the study quantitative values could not be verified. Reload Maxquant_Export.xlsx or select Active expression matrix.", call. = FALSE)
      }
      if (paper_source()) {
        rv$cum_curves <- paper_curves()
        rv$cum_description <- "Figure 4D · 12,300 protein rows · 6 precursor MS1 channels"
        return(invisible(NULL))
      }
      ds <- shared_state$dataset
      mat <- .pv_cum_active_matrix(ds, input$cum_scale %||% "auto")
      description <- attr(mat, "abundance_source")
      rn <- rownames(mat)
      if (!is.null(rn) && any(startsWith(rn, "REV__"))) {
        mat <- mat[!startsWith(rn, "REV__"), , drop = FALSE]
      }
      rv$cum_description <- paste0(description, " · ", nrow(mat),
                                   " protein rows · ", ncol(mat), " channels")

      sample_names <- base::colnames(mat)
      if (base::is.null(sample_names)) {
        sample_names <- base::paste0("Sample_", base::seq_len(base::ncol(mat)))
        base::colnames(mat) <- sample_names
      }

      sample_groups <- NULL
      if (!base::is.null(rv$sample_info) && base::is.data.frame(rv$sample_info)) {
        si <- rv$sample_info
        si_cols_lower <- base::tolower(base::colnames(si))
        acc_idx <- base::which(si_cols_lower %in% base::c("genotype", "accession"))
        if (base::length(acc_idx) > 0L) {
          grp_col <- base::colnames(si)[acc_idx[1L]]
          if (!base::is.null(base::rownames(si)) && base::all(sample_names %in% base::rownames(si))) {
            sample_groups <- base::as.character(si[sample_names, grp_col])
          } else if ("sample" %in% si_cols_lower && base::all(sample_names %in% si[[base::colnames(si)[base::match("sample", si_cols_lower)]]])) {
            s_col <- base::colnames(si)[base::match("sample", si_cols_lower)]
            idx <- base::match(sample_names, si[[s_col]])
            sample_groups <- base::as.character(si[[grp_col]][idx])
          } else if (base::nrow(si) == base::length(sample_names)) {
            sample_groups <- base::as.character(si[[grp_col]])
          }
        }
      }
      if (base::is.null(sample_groups)) {
        prefixes <- base::sub("_.*$", "", sample_names)
        uniq_prefixes <- base::unique(prefixes[base::nzchar(prefixes)])
        if (base::length(uniq_prefixes) >= 2L && base::length(uniq_prefixes) <= 6L && base::all(base::nzchar(prefixes))) {
          sample_groups <- prefixes
        }
      }
      if (base::is.null(sample_groups) && !base::is.null(rv$sample_info) && base::is.data.frame(rv$sample_info)) {
        si <- rv$sample_info
        si_cols_lower <- base::tolower(base::colnames(si))
        g_idx <- base::which(si_cols_lower == "group")
        if (base::length(g_idx) > 0L) {
          grp_col <- base::colnames(si)[g_idx[1L]]
          if (!base::is.null(base::rownames(si)) && base::all(sample_names %in% base::rownames(si))) {
            sample_groups <- base::as.character(si[sample_names, grp_col])
          } else if ("sample" %in% si_cols_lower && base::all(sample_names %in% si[[base::colnames(si)[base::match("sample", si_cols_lower)]]])) {
            s_col <- base::colnames(si)[base::match("sample", si_cols_lower)]
            idx <- base::match(sample_names, si[[s_col]])
            sample_groups <- base::as.character(si[[grp_col]][idx])
          } else if (base::nrow(si) == base::length(sample_names)) {
            sample_groups <- base::as.character(si[[grp_col]])
          }
        }
      }
      if (base::is.null(sample_groups)) {
        sample_groups <- base::rep("All", base::length(sample_names))
      }
      bad_grp <- base::is.na(sample_groups) | !base::nzchar(sample_groups) | base::tolower(sample_groups) == "unassigned"
      if (base::any(bad_grp)) {
        fallback_pref <- base::sub("_.*$", "", sample_names[bad_grp])
        sample_groups[bad_grp] <- base::ifelse(base::nzchar(fallback_pref), fallback_pref, "All")
      }

      mode <- if (base::is.null(input$cum_mode) || !base::length(input$cum_mode)) "accession" else input$cum_mode
      curve_list <- list()

      for (j in base::seq_len(base::ncol(mat))) {
        v <- mat[, j]
        v <- v[base::is.finite(v) & !base::is.na(v) & v > 0]
        if (base::length(v) == 0L) next
        v <- base::sort(v, decreasing = TRUE)
        curve_list[[base::length(curve_list) + 1L]] <- base::data.frame(
          group = sample_groups[j],
          curve = sample_names[j],
          type = "sample",
          rank = base::seq_along(v),
          cumulative = base::cumsum(v) / base::sum(v),
          stringsAsFactors = FALSE
        )
      }

      if (!base::identical(mode, "sample")) {
        raw_groups <- base::unique(sample_groups)
        priority <- base::c("B73", "Y12")
        groups <- base::c(priority[priority %in% raw_groups], raw_groups[!raw_groups %in% priority])
        for (grp in groups) {
          cols <- base::which(sample_groups == grp)
          sub_mat <- mat[, cols, drop = FALSE]
          v <- base::rowMeans(sub_mat, na.rm = TRUE)
          v <- v[base::is.finite(v) & !base::is.na(v) & v > 0]
          if (base::length(v) == 0L) next
          v <- base::sort(v, decreasing = TRUE)
          curve_list[[base::length(curve_list) + 1L]] <- base::data.frame(
            group = grp,
            curve = grp,
            type = "mean",
            rank = base::seq_along(v),
            cumulative = base::cumsum(v) / base::sum(v),
            stringsAsFactors = FALSE
          )
        }
      }

      if (base::length(curve_list) == 0L) {
        rv$cum_curves <- NULL
        if (base::isTRUE(show_warning)) {
          shiny::showNotification(
            "No positive abundance values available for cumulative curves.",
            type = "warning"
          )
        }
        return()
      }

      # Publish once. Assigning row names on rv$cum_curves reads the reactive
      # output inside its own observer and can keep the whole session busy.
      curves <- base::do.call(base::rbind, curve_list)
      base::rownames(curves) <- NULL
      rv$cum_curves <- curves
      }, error = function(e) {
        rv$cum_curves <- NULL
        rv$cum_error <- conditionMessage(e)
        if (base::isTRUE(show_warning)) shiny::showNotification(
          base::paste("Cumulative abundance error:", base::conditionMessage(e)), type = "warning"
        )
        NULL
      })
    }

    shiny::observeEvent(input$run_cum_abundance, {
      compute_cum_abundance_curves(show_warning = TRUE)
    })

    # Invalidate stale plots without starting a calculation on load or input changes.
    shiny::observeEvent(list(shared_state$dataset, input$cum_source, input$cum_mode, input$cum_scale), {
      rv$cum_curves <- NULL
      rv$cum_error <- NULL
    }, priority = 10)

    output$cum_origin <- shiny::renderText({
      shiny::req(rv$cum_curves)
      paste0(" · ", rv$cum_description)
    })
    output$cum_ready <- shiny::renderText({
      if (!is.null(rv$cum_curves) && nrow(rv$cum_curves) > 0L) "yes" else "no"
    })
    shiny::outputOptions(output, "cum_ready", suspendWhenHidden = FALSE)

    output$cum_abundance_plot <- shiny::renderPlot({
      shiny::validate(
        shiny::need(
          !base::is.null(rv$cum_curves) && base::nrow(rv$cum_curves) > 0L,
          rv$cum_error %||% "Click Run Cumulative Abundance to display the plot."
        )
      )
      draw_cum_abundance_plot(
        rv$cum_curves,
        col1 = if (base::is.null(input$cum_col_1) || !base::length(input$cum_col_1)) "#E6623C" else input$cum_col_1,
        col2 = if (base::is.null(input$cum_col_2) || !base::length(input$cum_col_2)) "#3F6FA8" else input$cum_col_2
      )
    })

    output$cum_download_pdf <- shiny::downloadHandler(
      filename = function() {
        base::paste0("cumulative_protein_abundance_", base::Sys.Date(), ".pdf")
      },
      content = function(file) {
        shiny::req(!base::is.null(rv$cum_curves), base::nrow(rv$cum_curves) > 0L)
        grDevices::pdf(
          file,
          width = if (base::is.null(input$cum_plot_width) || !base::length(input$cum_plot_width)) 8 else input$cum_plot_width,
          height = if (base::is.null(input$cum_plot_height) || !base::length(input$cum_plot_height)) 5.5 else input$cum_plot_height
        )
        draw_cum_abundance_plot(
          rv$cum_curves,
          col1 = if (base::is.null(input$cum_col_1) || !base::length(input$cum_col_1)) "#E6623C" else input$cum_col_1,
          col2 = if (base::is.null(input$cum_col_2) || !base::length(input$cum_col_2)) "#3F6FA8" else input$cum_col_2
        )
        grDevices::dev.off()
      }
    )
  })
}

# Verify both channel identity and quantitative values. Neither a reporter flag
# nor matching protein/sample names alone is evidence of the archived study.
.pv_study_matrix <- function(d) {
  if (is.null(d$expression_data)) return(NULL)
  m <- as.matrix(d$expression_data)
  design <- .pv_pub_design()
  if (ncol(m) != nrow(design) || is.null(colnames(m))) return(NULL)
  key <- function(x) {
    x <- trimws(as.character(x))
    stage <- sub("_[123]$", "", x)
    paste0(.protvis_dep_paper_key(stage), substring(x, nchar(stage) + 1L))
  }
  index <- match(key(colnames(m)), key(design$sample_id))
  valid <- function(x) length(x) == nrow(design) && !anyNA(x) && !anyDuplicated(x)
  if (!valid(index)) index <- match(sub("^X", "", colnames(m)), design$channel)
  if (!valid(index)) {
    info <- d$sample_info
    if (!is.data.frame(info) || nrow(info) != ncol(m)) return(NULL)
    # Tie legacy short sample labels to their actual reporter channel IDs.
    for (field in intersect(c("sample_id", "maxquant_id", "channel"), names(info))) {
      row <- match(colnames(m), as.character(info[[field]]))
      if (!valid(row)) next
      for (channel in intersect(c("maxquant_id", "channel"), names(info))) {
        index <- match(sub("^X", "", as.character(info[[channel]][row])), design$channel)
        if (valid(index)) break
      }
      if (valid(index)) break
    }
  }
  if (!valid(index)) return(NULL)
  info <- d$sample_info
  if (is.data.frame(info) && "group" %in% names(info)) {
    aliases <- c(list(rownames(info)), unname(as.list(info[intersect(
      c("sample_id", "maxquant_id", "channel"), names(info))])))
    rows <- lapply(aliases, function(x) match(colnames(m), as.character(x)))
    aligned <- Filter(valid, rows)
    if (!length(aligned)) return(NULL)
    actual <- .protvis_dep_paper_key(info$group[aligned[[1L]]])
    expected <- .protvis_dep_paper_key(design$group[index])
    short <- sub("_Root_V1_V2$", "_Root_V2", expected)
    short <- sub("_Shoot_VE_V2$", "_Shoot_VE", short)
    short <- sub("_Shoot_V4_V8$", "_Shoot_V4", short)
    if (!all(!is.na(actual) & (actual == expected | actual == short))) return(NULL)
  }
  m <- m[, order(index), drop = FALSE]
  colnames(m) <- design$sample_id
  m
}

.pv_study_matrix_fingerprint <- function(m) {
  if (is.null(m) || !is.numeric(m) || is.null(rownames(m)) ||
      anyDuplicated(rownames(m)) || any(is.infinite(m)) || any(is.nan(m))) return(NA_character_)
  m <- m[order(rownames(m), method = "radix"), , drop = FALSE]
  values <- as.numeric(m)
  values[is.na(values)] <- NA_real_
  path <- tempfile()
  on.exit(unlink(path))
  # Round only for the identity check, not for any analysis or output.
  writeBin(c(charToRaw(paste(rownames(m), collapse = "\n")),
             writeBin(signif(values, 12), raw(), endian = "little")), path)
  unname(tools::md5sum(path))
}

.pv_study_matrix_stage <- function(d) {
  if (is.null(d)) return(NULL)
  m <- .pv_study_matrix(d)
  if (is.null(m)) return(NULL)
  expected <- c(raw = "78e5a9ee4213b1a801b5fbb5c2ab4048",
    corrected = "48a79dc80eaeddfd94a1c5d74ef017a9",
    corrected_no_decoys = "f252b19df80f7db1f59b09dbdb934c2a",
    S4 = "ecc2af7e2ef12045e4422601a59fe5a4",
    transformed = "17a9de04b10700677f70ca6b776b404b",
    transformed_no_decoys = "e733528aec3e0eee03b3280562f4d34c",
    imputed = "af1cc26342b77122068a36d2adcff516",
    normalized = "5911c434fe68fcc7934e79b05f37883c")
  idx <- match(.pv_study_matrix_fingerprint(m), expected)
  if (is.na(idx)) NA_character_ else names(expected)[idx]
}

.pv_figure4d_source <- function(d) {
  stage <- .pv_study_matrix_stage(d)
  if (is.null(stage)) FALSE else if (is.na(stage)) NA else TRUE
}

# Active means the active matrix, never an earlier correction or a guessed
# magnitude. Known non-abundance scales are not reversible by exponentiation.
.pv_cum_active_matrix <- function(d, requested = "auto") {
  if (is.null(d) || is.null(d$expression_data) || !length(d$expression_data))
    stop("No active expression matrix. Load data first.", call. = FALSE)
  m <- as.matrix(d$expression_data)
  if (!is.numeric(m) || !nrow(m) || !ncol(m))
    stop("No numeric active expression matrix.", call. = FALSE)
  stage <- .pv_study_matrix_stage(d)
  scale <- tolower(d$metadata$expression_scale %||% "unknown")
  if (length(stage) && !is.na(stage)) {
    scale <- if (stage %in% c("raw", "corrected", "corrected_no_decoys", "S4")) "linear"
      else if (stage == "normalized") "standardized" else "log2"
  }
  if (scale == "raw") scale <- "linear"
  normalization <- tolower(d$analysis_results$normalization$method %||% "none")
  if ((!length(stage) || is.na(stage)) &&
      !normalization %in% c("none", "identity", "unknown", ""))
    stop("Active matrix is normalized, not original abundance. Select a linear intensity matrix.", call. = FALSE)
  if (!scale %in% c("linear", "log2", "unknown"))
    stop("Active matrix is standardized or on a non-reversible scale. Select a linear intensity matrix.", call. = FALSE)
  if (scale == "unknown") scale <- requested
  else if (requested != "auto" && requested != scale)
    stop("Selected scale conflicts with the recorded matrix scale.", call. = FALSE)
  if (!scale %in% c("linear", "log2"))
    stop("Active matrix scale is unknown. Select a verified scale.", call. = FALSE)
  if (scale == "log2") {
    method <- tolower(.protvis_norm_transformation_method(d))
    if (!length(stage) || is.na(stage)) {
      # General log2(x + offset + pseudocount) is not plain log2(x).
      # A recorded transform without its original offset must not be guessed.
      if (method == "log2")
        stop("Log2 transformation includes an additive offset. Select the original linear matrix.", call. = FALSE)
      if (method %in% c("unknown", "none", "identity") && requested != "log2")
        stop("Log2 transform is not fully documented. Confirm plain log2 or select the original linear matrix.", call. = FALSE)
    }
    m <- 2^m
  }
  if (any(is.infinite(m)) || any(m < 0, na.rm = TRUE))
    stop("Abundance values must be finite and non-negative.", call. = FALSE)
  attr(m, "abundance_source") <- paste0("Active expression matrix (", scale,
    if (scale == "log2") " back-transformed" else "", ")")
  m
}

# Figure 4D uses six raw MS1 channels, independently ranked before accumulation.
.pv_figure4d_curves <- function(path = ProtVisDatabase::protvis_database_path(
    "extdata", "studies", "B73_Y12", "Figure4D_precursor_intensity.csv",
    must_work = FALSE)) {
  # Accept both CRLF and LF checkouts of the verified study file.
  if (!file.exists(path) || !tools::md5sum(path) %in%
      c("0b812c95d4a539adf08f110c58684376", "e1a619fcd0ef3cd2fb0969411df7c149")) {
    stop("Figure 4D MS1 data missing or changed. Reinstall ProtVisDatabase >= 0.1.7 or select Active expression matrix.", call. = FALSE)
  }
  raw <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  channels <- paste0(rep(c("B73", "Y12"), each = 3), "_TMT", rep(1:3, 2))
  do.call(rbind, lapply(channels, function(channel) {
    values <- raw[[paste0("Intensity_", channel)]]
    v <- sort(values[is.finite(values) & values > 0], decreasing = TRUE)
    data.frame(rank = seq_along(v), cumulative = cumsum(v) / sum(v),
               group = sub("_.*", "", channel), curve = channel,
               type = "precursor", stringsAsFactors = FALSE)
  }))
}
