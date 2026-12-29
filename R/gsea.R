#' GSEA module UI
#' @import shiny
#' @import bslib
#' @name gsea_ui
#' @export
#'
gsea_ui <- function(id) {
  ns <- shiny::NS(id)

  gsea_css <- shiny::tags$style(
    shiny::HTML("
      .pv-gsea-sidebar {
        overflow-x: hidden;
      }

      .pv-gsea-sidebar .form-control,
      .pv-gsea-sidebar .selectize-control {
        max-width: 100%;
      }

      .pv-gsea-section-title {
        font-size: 0.82rem;
        font-weight: 700;
        color: #24384D;
        margin: 10px 0 6px 0;
      }

      .pv-gsea-comparison-head {
        display: flex;
        justify-content: space-between;
        align-items: center;
        gap: 8px;
        margin-bottom: 6px;
      }

      .pv-gsea-selected-badge {
        display: inline-flex;
        align-items: center;
        background: #EDF7FD;
        color: #1686C9;
        border: 1px solid #D5EAF7;
        border-radius: 999px;
        padding: 2px 8px;
        font-size: 0.72rem;
        font-weight: 700;
        white-space: nowrap;
      }

      .pv-gsea-comparison-box {
        max-height: 205px;
        overflow-y: auto;
        overflow-x: hidden;
        padding: 8px 9px;
        border: 1px solid #DCE8F0;
        border-radius: 9px;
        background: #FAFCFE;
      }

      .pv-gsea-comparison-box .form-group {
        margin-bottom: 0;
      }

      .pv-gsea-comparison-box .form-check,
      .pv-gsea-comparison-box .checkbox {
        margin-bottom: 5px;
      }

      .pv-gsea-comparison-box label {
        white-space: normal !important;
        overflow-wrap: anywhere;
        word-break: break-word;
        font-size: 0.79rem;
        line-height: 1.25;
      }

      .pv-gsea-comparison-actions {
        display: flex;
        flex-wrap: wrap;
        gap: 10px;
        margin: 6px 0 12px 0;
        font-size: 0.78rem;
      }

      .pv-gsea-advanced {
        border: 1px solid #DCE8F0;
        border-radius: 9px;
        background: #FAFCFE;
        margin-top: 8px;
        margin-bottom: 8px;
      }

      .pv-gsea-advanced summary {
        cursor: pointer;
        padding: 9px 11px;
        color: #31516A;
        font-size: 0.80rem;
        font-weight: 700;
        user-select: none;
      }

      .pv-gsea-advanced-body {
        padding: 0 11px 10px 11px;
      }

      .pv-gsea-main {
        width: 100%;
        min-width: 0;
      }

      .pv-gsea-status-card {
        margin-bottom: 12px;
      }

      .pv-gsea-status-card .card-body {
        padding: 12px 14px;
      }

      .pv-gsea-status-wrap {
        display: flex;
        flex-direction: column;
        gap: 8px;
      }

      .pv-gsea-status-title {
        font-size: 0.87rem;
        font-weight: 700;
        color: #24384D;
      }

      .pv-gsea-kpis {
        display: flex;
        flex-wrap: wrap;
        gap: 7px;
      }

      .pv-gsea-kpi {
        display: inline-flex;
        align-items: center;
        gap: 5px;
        border: 1px solid #D9E7F0;
        border-radius: 999px;
        background: #F7FBFD;
        padding: 4px 9px;
        font-size: 0.75rem;
        color: #52697C;
      }

      .pv-gsea-kpi strong {
        color: #15354C;
        font-weight: 700;
      }

      .pv-gsea-kpi-success {
        background: #F0FAF5;
        border-color: #CCEAD9;
        color: #278557;
      }

      .pv-gsea-kpi-warning {
        background: #FFF9ED;
        border-color: #F1DEAC;
        color: #A27412;
      }

      .pv-gsea-details {
        margin-bottom: 12px;
        min-width: 0;
      }

      .pv-gsea-details .card {
        min-width: 0;
      }

      .pv-gsea-summary-table {
        max-height: 300px;
        overflow: auto;
      }

      .pv-gsea-meta-grid {
        display: grid;
        grid-template-columns: minmax(155px, 0.8fr) minmax(200px, 1.7fr);
        border: 1px solid #E2EAF0;
        border-radius: 8px;
        overflow: hidden;
        margin: 8px;
      }

      .pv-gsea-meta-label,
      .pv-gsea-meta-value {
        padding: 7px 10px;
        border-bottom: 1px solid #E8EEF3;
        font-size: 0.78rem;
        line-height: 1.3;
      }

      .pv-gsea-meta-label {
        background: #F7FAFC;
        color: #536B7E;
        font-weight: 600;
      }

      .pv-gsea-meta-value {
        background: #FFFFFF;
        color: #20394D;
        overflow-wrap: anywhere;
      }

      .pv-gsea-plot-card {
        width: 100%;
        min-width: 0;
      }

      .pv-gsea-plot-card .card-header {
        font-weight: 700;
        color: #24384D;
      }

      .pv-gsea-plot-card .card-body {
        min-height: 0;
        overflow-x: auto;
        overflow-y: hidden;
        padding: 8px 14px 12px 14px;
      }

      .pv-gsea-plot-wrap {
        min-width: 550px;
        width: 100%;
      }

      @media (max-width: 900px) {
        .pv-gsea-meta-grid {
          grid-template-columns: 1fr;
        }

        .pv-gsea-meta-label {
          border-bottom: 0;
          padding-bottom: 2px;
        }

        .pv-gsea-meta-value {
          padding-top: 2px;
        }
      }
    ")
  )

  bslib::page_sidebar(
    fillable = FALSE,
    sidebar = bslib::sidebar(
      width = 330,

      shiny::selectInput(
        ns("analysis_mode"),
        "Analysis mode",
        choices = c(
          "Built-in GSEA workflow" = "archived",
          "Standard GSEA" = "standard"
        ),
        selected = "archived"
      ),

      shiny::conditionalPanel(
        condition = "input.analysis_mode === 'standard'",
        ns = ns,
        shiny::fileInput(
          ns("expr_file"),
          "Upload Expression Matrix",
          accept = ".txt"
        ),
        shiny::fileInput(
          ns("group_file"),
          "Upload Group Info",
          accept = ".txt"
        ),
        shiny::fileInput(
          ns("ko_file"),
          "Upload KO Pathway Info",
          accept = ".txt"
        ),
        shiny::numericInput(
          ns("minGSSize"),
          "minGSSize",
          value = 1,
          min = 1,
          step = 1
        ),
        shiny::numericInput(
          ns("maxGSSize"),
          "maxGSSize",
          value = 5000,
          min = 10,
          step = 10
        ),
        shiny::numericInput(
          ns("plot_top_x"),
          "Show Top X Pathways",
          value = 20,
          min = 1,
          step = 1
        ),
        shiny::checkboxInput(
          ns("sig_only"),
          "Show only significant (p.adjust < 0.05)",
          value = FALSE
        ),
        shiny::radioButtons(
          ns("sort_by"),
          "Dotplot Sort By",
          choices = c("NES", "p.adjust"),
          inline = TRUE
        ),
        shiny::selectInput(
          ns("pathway"),
          "Select a Pathway",
          choices = NULL
        )
      ),

      shiny::conditionalPanel(
        condition = "input.analysis_mode === 'archived'",
        ns = ns,

        shiny::div(
          class = "pv-gsea-sidebar",

          shiny::actionButton(
            ns("load_previous_dep"),
            "LOAD PREVIOUS DEP RESULTS",
            icon = shiny::icon("folder-open"),
            class = "btn-outline-primary w-100"
          ),

          shiny::uiOutput(ns("dep_load_status")),

          shiny::div(
            class = "pv-gsea-comparison-head",
            shiny::div(
              "DEP comparisons",
              class = "pv-gsea-section-title"
            ),
            shiny::span(
              shiny::textOutput(
                ns("dep_selected_count"),
                inline = TRUE
              ),
              class = "pv-gsea-selected-badge"
            )
          ),

          shiny::div(
            class = "pv-gsea-comparison-box",
            shiny::uiOutput(ns("dep_comparisons_ui"))
          ),

          shiny::div(
            class = "pv-gsea-comparison-actions",
            shiny::actionLink(
              ns("dep_select_all"),
              "Select all"
            ),
            shiny::actionLink(
              ns("dep_clear_all"),
              "Clear"
            ),
            shiny::actionLink(
              ns("dep_root_only"),
              "Root_VE only"
            )
          ),

          shiny::radioButtons(
            ns("archive_reproduction_source"), "GSEA method",
            choices = c("Study reproduction (B73/Y12)" = "figure_archive",
                        "Recalculate from loaded DEP" = "previous_dep"),
            selected = "figure_archive"
          ),

          shiny::selectInput(
            ns("focus_comparison"),
            "Focus comparison",
            choices = NULL
          ),

          shiny::selectizeInput(
            ns("archive_pathway"), "Pathway", multiple = TRUE,
            choices = c("Phenylpropanoid biosynthesis" = "map00940"),
            selected = "map00940",
            options = list(plugins = list("remove_button"), closeAfterSelect = FALSE)
          ),
          shiny::actionButton(ns("study_pairs"), "Select 6 study results"),
          shiny::helpText("Three pathways × two Shoot stages. Load the paired DEP results first. Other pathways require matching DEP proteins."),
          shiny::selectInput(ns("curve_key"), "View result", choices = NULL),

          shiny::conditionalPanel(
            condition =
              "input.archive_reproduction_source === 'figure_archive'",
            ns = ns,
            shiny::div(
              class = "alert alert-success py-2 small",
              shiny::tags$b("Built-in workflow data"),
              shiny::tags$br(),
              "Root_VE uses the archived curve only for map00940. ",
              "Shoot study pathways use B73 minus Y12 log2 fold change and 50,000 permutations. Positive ES favors B73, negative ES favors Y12. ",
              "Other combinations use the loaded DEP results."
            )
          ),

          shiny::conditionalPanel(
            condition =
              "input.archive_reproduction_source === 'previous_dep'",
            ns = ns,

            shiny::helpText(
              "Recalculation uses KEGG-annotated DEP proteins. The enrichment direction can differ from the study."
            ),
            shiny::selectInput(
              ns("archive_rank_metric"),
              "Ranking metric",
              choices = c(
                "Moderated t statistic (script method)" = "t",
                "log2 fold change" = "logFC",
                "Signed -log10(P-value)" = "signed_log10_p"
              ),
              selected = "t"
            ),

            shiny::radioButtons(
              ns("archive_filter_mode"),
              "Protein inclusion",
              choices = c(
                "All tested proteins (GSEA default)" = "all",
                "Custom thresholds" = "custom"
              ),
              selected = "all"
            ),

            shiny::tags$details(
              class = "pv-gsea-advanced",

              shiny::tags$summary(
                shiny::tagList(
                  shiny::icon("sliders"),
                  " Advanced settings"
                )
              ),

              shiny::div(
                class = "pv-gsea-advanced-body",

                shiny::conditionalPanel(
                  condition =
                    "input.archive_filter_mode === 'custom'",
                  ns = ns,

                  shiny::selectInput(
                    ns("archive_p_metric"),
                    "P-value filter",
                    choices = c(
                      "None" = "none",
                      "Raw P-value" = "P.Value",
                      "BH-adjusted P-value" = "adj.P.Val"
                    ),
                    selected = "none"
                  ),

                  shiny::numericInput(
                    ns("archive_p_cutoff"),
                    "P-value cutoff",
                    value = 0.05,
                    min = 0,
                    max = 1,
                    step = 0.01
                  ),

                  shiny::numericInput(
                    ns("archive_abs_logfc"),
                    "Minimum |log2FC|",
                    value = 0,
                    min = 0,
                    step = 0.1
                  )
                ),

                shiny::div(
                  class = "small text-muted",
                  "Script-method defaults: moderated t · all tested ",
                  "proteins · KEGG-annotated background intersection."
                )
              )
            )
          ),

          shiny::numericInput(
            ns("archive_seed"),
            "Random seed",
            value = 20260920,
            min = 1,
            max = .Machine$integer.max,
            step = 1
          )
        )
      ),

      shiny::actionButton(
        ns("run"),
        "Run Analysis",
        class = "btn-primary w-100 mt-2",
        icon = shiny::icon("play")
      ),
      shiny::hr(),

      shiny::downloadButton(
        ns("download_csv"),
        "Download Results CSV",
        class = "btn-success w-100"
      ),

      shiny::conditionalPanel(
        condition = "input.analysis_mode === 'standard'",
        ns = ns,
        shiny::downloadButton(
          ns("download_dotplot"),
          "Download Dotplot PDF",
          class = "btn-success w-100 mt-1"
        )
      ),

      shiny::downloadButton(
        ns("download_curve"),
        "Download Curve PDF",
        class = "btn-success w-100 mt-1"
      )
    ),

    gsea_css,

    shiny::conditionalPanel(
      condition = "input.analysis_mode === 'standard'",
      ns = ns,
      bslib::card(
        bslib::card_header("GSEA Results Table"),
        bslib::card_body(
          DT::DTOutput(ns("gsea_table"))
        )
      ),
      bslib::layout_columns(
        bslib::card(
          full_screen = TRUE,
          bslib::card_header("Top Pathways Dotplot"),
          bslib::card_body(
            shiny::plotOutput(ns("dotplot"), height = "600px")
          )
        ),
        bslib::card(
          full_screen = TRUE,
          bslib::card_header("Single Pathway Enrichment Curve"),
          bslib::card_body(
            shiny::plotOutput(ns("gsea_plot"), height = "600px")
          )
        )
      )
    ),

    shiny::conditionalPanel(
      condition = "input.analysis_mode === 'archived'",
      ns = ns,

      shiny::div(
        class = "pv-gsea-main",

        bslib::card(
          fill = FALSE,
          class = "pv-gsea-status-card",
          bslib::card_body(
            shiny::uiOutput(ns("archive_status"))
          )
        ),

        shiny::div(
          class = "pv-gsea-details",

          bslib::navset_card_tab(
            id = ns("archive_details_tab"),

            bslib::nav_panel(
              "Comparison summary",
              shiny::div(
                class = "pv-gsea-summary-table",
                DT::DTOutput(ns("archive_table"))
              )
            ),

            bslib::nav_panel(
              "Focus metadata",
              shiny::uiOutput(ns("archive_metadata_ui"))
            )
          )
        ),

        bslib::card(
          full_screen = TRUE,
          fill = FALSE,
          class = "pv-gsea-plot-card",

          bslib::card_header(
            shiny::uiOutput(ns("archive_curve_title"))
          ),

          bslib::card_body(
            shiny::uiOutput(ns("study_table_ui")),
            shiny::div(
              class = "pv-gsea-plot-wrap",
              shiny::plotOutput(
                ns("archive_curve"),
                height = "auto",
                width = "100%"
              )
            )
          )
        )
      )
    )
  )
}


.protvis_gsea_base36 <- function(x) {
  alphabet <- c(as.character(0:9), letters)
  decode_one <- function(value) {
    value <- as.character(value)
    sign <- 1L
    if (startsWith(value, "-")) {
      sign <- -1L
      value <- substring(value, 2L)
    }
    chars <- strsplit(tolower(value), "", fixed = TRUE)[[1L]]
    digits <- match(chars, alphabet) - 1L
    if (!length(digits) || anyNA(digits)) {
      stop("Invalid value in bundled GSEA reference data.", call. = FALSE)
    }
    powers <- rev(seq_along(digits) - 1L)
    sign * sum(digits * (36 ^ powers))
  }
  vapply(x, decode_one, numeric(1))
}


.protvis_gsea_archive_path <- function() {
  .protvis_data_file(
    "gsea", "proteome_root_ve",
    "Root_VE_phenylpropanoid.pvg"
  )
}


.protvis_gsea_load_archived_rootve <- function() {
  lines <- readLines(
    .protvis_gsea_archive_path(),
    warn = FALSE
  )
  get_field <- function(name) {
    prefix <- paste0(name, "=")
    hit <- lines[startsWith(lines, prefix)]
    if (!length(hit)) {
      stop(
        "Missing field in bundled GSEA reference data: ",
        name,
        call. = FALSE
      )
    }
    substring(hit[[1L]], nchar(prefix) + 1L)
  }

  scale <- as.numeric(get_field("scale"))
  n_expected <- as.integer(get_field("n"))
  deltas <- strsplit(
    get_field("rank_deltas"),
    ",",
    fixed = TRUE
  )[[1L]]
  delta_values <- .protvis_gsea_base36(deltas)

  ranks_int <- numeric(length(delta_values))
  ranks_int[[1L]] <- delta_values[[1L]]
  if (length(delta_values) > 1L) {
    for (i in 2:length(delta_values)) {
      ranks_int[[i]] <-
        ranks_int[[i - 1L]] - delta_values[[i]]
    }
  }
  rank_metric <- ranks_int / scale

  if (length(rank_metric) != n_expected) {
    stop(
      "Bundled GSEA ranked-list length failed validation.",
      call. = FALSE
    )
  }

  hit_tokens <- strsplit(
    get_field("hits"),
    ",",
    fixed = TRUE
  )[[1L]]
  hit_parts <- strsplit(
    hit_tokens,
    ":",
    fixed = TRUE
  )
  position_delta <- .protvis_gsea_base36(
    vapply(hit_parts, `[[`, character(1), 1L)
  )
  hit_position <- cumsum(position_delta)
  hit_id_token <- vapply(
    hit_parts,
    `[[`,
    character(1),
    2L
  )

  decode_id <- function(token) {
    prefix <- substring(token, 1L, 1L)
    suffix <- substring(token, 2L)
    if (identical(prefix, "P")) {
      return(
        paste0(
          "PZ00001a",
          sprintf(
            "%06d",
            as.integer(.protvis_gsea_base36(suffix))
          )
        )
      )
    }
    if (identical(prefix, "Z")) {
      return(
        paste0(
          "Zm00001d",
          sprintf(
            "%06d",
            as.integer(.protvis_gsea_base36(suffix))
          )
        )
      )
    }
    if (identical(prefix, "X")) {
      return(suffix)
    }
    stop("Unknown protein-ID token in bundled GSEA reference data.", call. = FALSE)
  }

  hit_id <- vapply(
    hit_id_token,
    decode_id,
    character(1)
  )
  hit_mask <- rep(FALSE, length(rank_metric))
  hit_mask[hit_position] <- TRUE

  list(
    stage = get_field("stage"),
    pathway = get_field("pathway"),
    term = get_field("term"),
    contrast = get_field("contrast"),
    rank_metric_name = get_field("rank_metric"),
    rank_metric = rank_metric,
    hit_position = as.integer(hit_position),
    hit_id = hit_id,
    hit_mask = hit_mask
  )
}


.protvis_gsea_prepare_archived <- function() {
  archive <- .protvis_gsea_load_archived_rootve()
  n_all <- length(archive$rank_metric)
  n_hit <- sum(archive$hit_mask)

  weights <- abs(archive$rank_metric)
  hit_weight <- sum(weights[archive$hit_mask])
  if (!is.finite(hit_weight) || hit_weight <= 0 ||
      n_all <= n_hit) {
    stop(
      "Bundled GSEA data cannot produce a weighted running score.",
      call. = FALSE
    )
  }

  increment <- ifelse(
    archive$hit_mask,
    weights / hit_weight,
    -1 / (n_all - n_hit)
  )
  running_es <- cumsum(increment)
  extreme_position <- which.max(abs(running_es))

  rank_tbl <- data.frame(
    position = seq_len(n_all),
    rank_metric = archive$rank_metric,
    in_pathway = archive$hit_mask,
    running_ES = running_es,
    stringsAsFactors = FALSE
  )
  rank_tbl$Protein_ID <- NA_character_
  rank_tbl$Protein_ID[archive$hit_position] <-
    archive$hit_id

  list(
    archive = archive,
    rank_tbl = rank_tbl,
    extreme_position = as.integer(extreme_position),
    extreme_es = running_es[[extreme_position]]
  )
}


.protvis_gsea_run_archived <- function(seed = 20260920L) {
  prepared <- .protvis_gsea_prepare_archived()
  archive <- prepared$archive

  ranked_ids <- sprintf(
    "rank_%05d",
    seq_along(archive$rank_metric)
  )
  stats <- archive$rank_metric
  names(stats) <- ranked_ids
  pathway_ids <- ranked_ids[archive$hit_mask]

  .protvis_require_optional(
    "fgsea",
    "GSEA computation"
  )
  set.seed(as.integer(seed))
  fgsea_result <- fgsea::fgseaMultilevel(
    pathways = stats::setNames(
      list(pathway_ids),
      archive$pathway
    ),
    stats = stats,
    minSize = 5,
    maxSize = 500,
    eps = 0
  )
  fgsea_result <- as.data.frame(fgsea_result)
  if ("leadingEdge" %in% names(fgsea_result)) {
    fgsea_result$leadingEdge <- vapply(
      fgsea_result$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }

  metadata <- data.frame(
    Comparison = "B73_Root_VE_vs_Y12_Root_VE",
    Stage = archive$stage,
    Group1 = "B73_Root_VE",
    Group2 = "Y12_Root_VE",
    Contrast = "B73 - Y12",
    Pathway = archive$pathway,
    KEGG_term = archive$term,
    Rank_metric = "B73 - Y12 limma moderated t statistic",
    Protein_filter = "proteins tested in the comparison with KEGG annotation",
    P_filter = "none",
    P_cutoff = NA_real_,
    Min_abs_log2FC = 0,
    Ranked_proteins = length(archive$rank_metric),
    Pathway_members = sum(archive$hit_mask),
    Weighted_ES_extreme = prepared$extreme_es,
    Extreme_ES = prepared$extreme_es,
    Extreme_position = prepared$extreme_position,
    Seed = as.integer(seed),
    minSize = 5L,
    maxSize = 500L,
    Historical_DEP_compatible = TRUE,
    Source = "Bundled Root_VE workflow data",
    Background_policy =
      "tested proteins intersected with the bundled KEGG annotation; map00940 hits",
    stringsAsFactors = FALSE
  )

  c(
    prepared,
    list(
      fgsea_result = fgsea_result,
      metadata = metadata
    )
  )
}


.protvis_gsea_stage <- function(comparison) {
  key <- sub("^B73_", "", sub("_vs_.*$", "", comparison))
  matched <- comparison == key | comparison == paste0("B73_",key,"_vs_Y12_",key)
  key[!matched] <- comparison[!matched]
  key <- sub("Leaf_VE.V1.V2", "Shoot_VE-V2", key, fixed = TRUE)
  sub("Leaf_V4.V6.V8", "Shoot_V4-V8", key, fixed = TRUE)
}

# The detailed DEP page can supply recommended fits under full contrast names.
# Only reconstruct the study fits from the verified normalized study matrix.
# The active object and the user's DEP results remain untouched.
.protvis_gsea_study_input <- function(dataset, comparisons) {
  if (is.null(dataset$expression_data)) return(NULL)
  m <- .pv_study_matrix(dataset)
  design <- .pv_pub_design()
  if (is.null(m) || is.null(rownames(m)) || !identical(dim(m), c(11050L,30L)) || !setequal(colnames(m),design$sample_id) ||
      !is.numeric(m) || any(!is.finite(m))) return(NULL)
  m <- m[order(rownames(m),method="radix"),design$sample_id,drop=FALSE]
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(c(charToRaw(paste(rownames(m),collapse="\n")),
             writeBin(as.integer(round(m*1e4)),raw(),endian="little")),path)
  if (tools::md5sum(path) != "14d9de71a08de263dd49a647f6847de0") return(NULL)
  m <- round(m * 1e4) / 1e4
  dep <- list(fits=list(),samples=list(),legacy=TRUE)
  for (stage in unique(.protvis_gsea_stage(comparisons))) {
    a <- design$sample_id[design$group==paste0("B73_",stage)]
    b <- design$sample_id[design$group==paste0("Y12_",stage)]
    # The verified S6 baseline of 1 marks exactly the missing S4 entries.
    keep <- rowSums(m[,c(a,b),drop=FALSE]!=1)>0L
    dep$samples[[stage]] <- c(a,b)
    dep$fits[[stage]] <- .protvis_dep_run_limma_archived(
      m[keep,,drop=FALSE],a,b,"B73","Y12",publication_prior=TRUE)
  }
  list(expression_data=m,analysis_results=list(differential_analysis=dep))
}

.protvis_gsea_pages <- function(results) {
  pages <- list()
  for (item in results) {
    if (isTRUE(item$archive$study)) {
      key <- item$archive$term
      pages[[key]][[item$archive$stage]] <- item
      stages <- intersect(c("Shoot_VE-V2","Shoot_V4-V8"),names(pages[[key]]))
      pages[[key]] <- pages[[key]][stages]
    } else pages[[length(pages)+1L]] <- list(item)
  }
  preferred <- match(c("M00039","M00137","map00940"),names(pages),nomatch=0L)
  pages[unique(c(preferred[preferred>0L],seq_along(pages)))]
}

.protvis_gsea_summary_panel <- function(results) {
  pages <- .protvis_gsea_pages(results)
  if (!all(lengths(pages[names(.pf_terms)])==2L)) return(NULL)
  bg <- c(map00940=369L,M00039=148L,M00137=58L)
  do.call(rbind,lapply(names(bg),function(id) {
    do.call(rbind,lapply(pages[[id]],function(z) {
      f <- z$fgsea_result
      data.frame(term=id,stage=z$archive$stage,background=unname(bg[id]),
                 hits=f$size,ES=f$ES,NES=f$NES,P=f$pval)
    }))
  }))
}

.protvis_gsea_focus <- function(run) {
  z <- run$results[[run$focus]]
  if (!isTRUE(z$archive$study)) return(list(z))
  .protvis_gsea_pages(run$results)[[z$archive$term]]
}

.protvis_gsea_dep_id_column <- function(x) {
  candidates <- c("ID", "Protein_ID", "protein_id", "Protein", "Gene")
  hit <- candidates[candidates %in% names(x)]
  if (!length(hit)) {
    stop("DEP result does not contain a protein ID column.", call. = FALSE)
  }
  hit[[1L]]
}


.protvis_gsea_rootve_comparison <- function(comparisons) {
  comparisons <- as.character(comparisons)
  if (!length(comparisons)) return(NA_character_)
  exact <- comparisons[
    comparisons == "B73_Root_VE_vs_Y12_Root_VE"
  ]
  if (length(exact)) return(exact[[1L]])
  root <- comparisons[
    grepl("B73_Root_VE", comparisons, fixed = TRUE) &
      grepl("Y12_Root_VE", comparisons, fixed = TRUE)
  ]
  if (length(root)) return(root[[1L]])
  comparisons[[1L]]
}


.protvis_gsea_dep_compatibility <- function(result) {
  result <- as.data.frame(
    result,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  get_unique <- function(column) {
    if (!column %in% names(result)) return(character())
    out <- unique(as.character(result[[column]]))
    out[!is.na(out) & nzchar(out)]
  }
  mode <- get_unique("analysis_mode")
  universe <- get_unique("protein_universe")
  matrix_source <- get_unique("matrix_source")
  test_method <- get_unique("test_method")

  exact <- length(mode) &&
    all(mode == "archived") &&
    length(universe) &&
    all(universe == "archived_any_detected") &&
    length(matrix_source) &&
    all(matrix_source == "Step6_data_normalization") &&
    length(test_method) &&
    all(test_method == "archived_eBayes")

  list(
    exact = isTRUE(exact),
    label = if (isTRUE(exact)) {
      "DEP is compatible with the built-in limma workflow"
    } else {
      paste0(
        "Loaded DEP does not use the built-in workflow settings; ",
        "GSEA remains valid with the loaded result."
      )
    }
  )
}


.protvis_gsea_prepare_dep_rank <- function(
    dep_result,
    rank_metric = c("t", "logFC", "signed_log10_p"),
    filter_mode = c("all", "custom"),
    p_metric = c("none", "P.Value", "adj.P.Val"),
    p_cutoff = 0.05,
    abs_logfc = 0) {
  rank_metric <- match.arg(rank_metric)
  filter_mode <- match.arg(filter_mode)
  p_metric <- match.arg(p_metric)

  df <- as.data.frame(
    dep_result,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  id_col <- .protvis_gsea_dep_id_column(df)
  ids <- trimws(as.character(df[[id_col]]))

  required <- switch(
    rank_metric,
    t = "t",
    logFC = "logFC",
    signed_log10_p = c("logFC", "P.Value")
  )
  missing <- setdiff(required, names(df))
  if (length(missing)) {
    stop(
      "Ranking metric requires missing DEP column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  if (identical(filter_mode, "custom")) {
    if (!"logFC" %in% names(df)) {
      stop("Custom filtering requires logFC.", call. = FALSE)
    }
    keep <- is.finite(suppressWarnings(as.numeric(df$logFC))) &
      abs(suppressWarnings(as.numeric(df$logFC))) >=
        as.numeric(abs_logfc)

    if (!identical(p_metric, "none")) {
      if (!p_metric %in% names(df)) {
        stop(
          "Custom filtering requires ", p_metric, ".",
          call. = FALSE
        )
      }
      pv <- suppressWarnings(as.numeric(df[[p_metric]]))
      keep <- keep & is.finite(pv) & pv <= as.numeric(p_cutoff)
    }
    df <- df[keep, , drop = FALSE]
    ids <- ids[keep]
  }

  metric <- switch(
    rank_metric,
    t = suppressWarnings(as.numeric(df$t)),
    logFC = suppressWarnings(as.numeric(df$logFC)),
    signed_log10_p = {
      lfc <- suppressWarnings(as.numeric(df$logFC))
      pv <- suppressWarnings(as.numeric(df$P.Value))
      sign(lfc) * -log10(pmax(pv, .Machine$double.xmin))
    }
  )

  keep <- !is.na(ids) & nzchar(ids) & is.finite(metric)
  df <- df[keep, , drop = FALSE]
  ids <- ids[keep]
  metric <- metric[keep]

  # DEP tables are complete comparison results. Keep one row per ID, then
  # perform the GSEA-specific ranking. This mirrors the source script's
  # distinct(Protein_ID) -> arrange(desc(t)) behavior.
  duplicate <- duplicated(ids)
  if (any(duplicate)) {
    df <- df[!duplicate, , drop = FALSE]
    ids <- ids[!duplicate]
    metric <- metric[!duplicate]
  }

  ord <- order(metric, decreasing = TRUE, na.last = NA)
  df <- df[ord, , drop = FALSE]
  ids <- ids[ord]
  metric <- metric[ord]

  rank_vector <- metric
  names(rank_vector) <- ids

  list(
    rank_vector = rank_vector,
    table = df,
    n_after_filter = length(rank_vector)
  )
}


.protvis_gsea_catalog <- function() {
  bg <- utils::read.delim(.protvis_data_file("backgrounds", "maize_teosinte",
    "maize_teosinte_KEGG_background.tsv.xz"), quote = "", colClasses = "character")
  bg$TERM <- paste0("map", bg$TERM)
  sets <- .pv_pub_sets(.pv_study_paths()[3L])
  modules <- sets[sets$term != "map00940", ]
  bg <- rbind(bg, data.frame(TERM = modules$term, GENE = modules$protein,
                              NAME = unname(.pf_terms[modules$term])))
  labels <- bg[!duplicated(bg$TERM), ]
  labels <- labels[order(labels$NAME), ]
  ids <- unique(c(names(.pf_terms), labels$TERM))
  choices <- stats::setNames(ids, paste0(labels$NAME[match(ids, labels$TERM)], " (", ids, ")"))
  list(background = bg, choices = choices, sets = sets)
}

# Use the study engine only with the corresponding paired publication fits.
.protvis_gsea_study_item <- function(dataset, stage, term, sets, draws = 50000L) {
  dep <- dataset$analysis_results$differential_analysis
  fit <- dep$fits[[stage]]
  mat <- as.matrix(dataset$expression_data)
  mat <- mat[rownames(mat) %in% fit$ID, dep$samples[[stage]], drop = FALSE]
  z <- .pv_pub_gsea(fit, sets[sets$term == term, ], stage, draws, mat)
  m <- mat + 1
  fc <- (m[,1] + m[,2] + m[,3])/3 - (m[,4] + m[,5] + m[,6])/3
  idx <- .pv_pub_order(fc)
  score <- z$curves[[term]]
  peak <- match(z$summary$ES, score)
  label <- unname(.pf_terms[[term]])
  list(
    archive = list(pathway = label, term = term, stage = stage, study = TRUE),
    extreme_position = peak, extreme_es = score[peak],
    rank_tbl = data.frame(position = seq_along(idx), Protein_ID = rownames(mat)[idx],
      rank_metric = unname(fc[idx]), in_pathway = seq_along(idx) %in% z$hits$rank,
      running_ES = score),
    fgsea_result = data.frame(pathway = label, ES = z$summary$ES, NES = z$summary$NES,
      pval = z$summary$P, padj = NA_real_, size = z$summary$hits),
    metadata = data.frame(Comparison = stage, Pathway = label, KEGG_term = term,
      Rank_metric = "B73 - Y12 logFC", Ranked_proteins = nrow(mat),
      Pathway_members = z$summary$hits, Extreme_position = peak, Extreme_ES = score[peak],
      Historical_DEP_compatible = TRUE, Seed = 42L,
      Source = paste("Study GSEA, historical nominal P,", draws, "permutations"))
  )
}

.protvis_gsea_kegg_pathway <- function(
    kegg_background,
    rank_vector,
    pathway_name = "Phenylpropanoid biosynthesis") {
  bg <- as.data.frame(
    kegg_background,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (!all(c("TERM", "GENE", "NAME") %in% names(bg))) {
    stop(
      "Built-in KEGG background must contain TERM, GENE and NAME.",
      call. = FALSE
    )
  }

  bg$TERM <- trimws(as.character(bg$TERM))
  bg$GENE <- trimws(as.character(bg$GENE))
  bg$NAME <- trimws(as.character(bg$NAME))
  bg <- bg[
    nzchar(bg$TERM) & nzchar(bg$GENE) & nzchar(bg$NAME),
    ,
    drop = FALSE
  ]

  pathway_rows <- bg[bg$TERM == pathway_name, , drop = FALSE]
  if (!nrow(pathway_rows)) {
    pathway_rows <- bg[tolower(bg$NAME) == tolower(pathway_name), , drop = FALSE]
  }
  if (!nrow(pathway_rows)) stop("Unknown KEGG pathway: ", pathway_name, call. = FALSE)

  term <- pathway_rows$TERM[[1L]]
  canonical_name <- pathway_rows$NAME[[1L]]
  annotated_ids <- unique(bg$GENE)
  background_ids <- intersect(
    names(rank_vector),
    annotated_ids
  )
  rank_vector <- sort(
    rank_vector[background_ids],
    decreasing = TRUE
  )
  pathway_genes <- intersect(
    unique(bg$GENE[bg$TERM == term]),
    names(rank_vector)
  )

  if (length(pathway_genes) < 5L) {
    stop(
      "Fewer than five pathway proteins overlap the tested ",
      "GSEA background; check the DEP source and protein IDs.",
      call. = FALSE
    )
  }

  list(
    term = term,
    name = canonical_name,
    rank_vector = rank_vector,
    pathway_genes = pathway_genes,
    background_size = length(rank_vector)
  )
}


.protvis_gsea_run_dep_comparison <- function(
    dep_result,
    comparison,
    kegg_background,
    pathway_name = "Phenylpropanoid biosynthesis",
    rank_metric = "t",
    filter_mode = "all",
    p_metric = "none",
    p_cutoff = 0.05,
    abs_logfc = 0,
    seed = 20260920L) {
  ranked <- .protvis_gsea_prepare_dep_rank(
    dep_result,
    rank_metric = rank_metric,
    filter_mode = filter_mode,
    p_metric = p_metric,
    p_cutoff = p_cutoff,
    abs_logfc = abs_logfc
  )

  pathway <- .protvis_gsea_kegg_pathway(
    kegg_background,
    ranked$rank_vector,
    pathway_name = pathway_name
  )
  rank_vector <- pathway$rank_vector
  pathway_genes <- pathway$pathway_genes
  if (length(pathway_genes) > 500L) {
    stop("More than 500 ranked proteins overlap this pathway.", call. = FALSE)
  }

  .protvis_require_optional(
    "fgsea",
    "GSEA computation"
  )
  set.seed(as.integer(seed))
  fgsea_result <- fgsea::fgseaMultilevel(
    pathways = stats::setNames(
      list(pathway_genes),
      pathway$name
    ),
    stats = rank_vector,
    minSize = 5,
    maxSize = 500,
    eps = 0
  )
  fgsea_result <- as.data.frame(fgsea_result)
  if ("leadingEdge" %in% names(fgsea_result)) {
    fgsea_result$leadingEdge <- vapply(
      fgsea_result$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }

  hit <- names(rank_vector) %in% pathway_genes
  n_all <- length(rank_vector)
  n_hit <- sum(hit)
  weights <- abs(as.numeric(rank_vector))
  hit_weight <- sum(weights[hit])
  if (!is.finite(hit_weight) || hit_weight <= 0 ||
      n_all <= n_hit) {
    stop(
      "The selected DEP result cannot produce a weighted GSEA curve.",
      call. = FALSE
    )
  }

  increment <- ifelse(
    hit,
    weights / hit_weight,
    -1 / (n_all - n_hit)
  )
  running_es <- cumsum(increment)
  extreme_position <- which.max(abs(running_es))

  rank_tbl <- data.frame(
    position = seq_len(n_all),
    Protein_ID = names(rank_vector),
    rank_metric = as.numeric(rank_vector),
    in_pathway = hit,
    running_ES = running_es,
    stringsAsFactors = FALSE
  )

  result_df <- as.data.frame(
    dep_result,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  group1 <- if ("Group1" %in% names(result_df)) {
    unique(as.character(result_df$Group1))
  } else {
    character()
  }
  group2 <- if ("Group2" %in% names(result_df)) {
    unique(as.character(result_df$Group2))
  } else {
    character()
  }
  group1 <- group1[!is.na(group1) & nzchar(group1)]
  group2 <- group2[!is.na(group2) & nzchar(group2)]
  group1 <- if (length(group1)) group1[[1L]] else "Group1"
  group2 <- if (length(group2)) group2[[1L]] else "Group2"

  compatibility <- .protvis_gsea_dep_compatibility(dep_result)
  metadata <- data.frame(
    Comparison = comparison,
    Group1 = group1,
    Group2 = group2,
    Pathway = pathway$name,
    KEGG_term = pathway$term,
    Rank_metric = rank_metric,
    Protein_filter = filter_mode,
    P_filter = p_metric,
    P_cutoff = if (identical(p_metric, "none")) {
      NA_real_
    } else {
      as.numeric(p_cutoff)
    },
    Min_abs_log2FC = as.numeric(abs_logfc),
    Ranked_proteins = length(rank_vector),
    Pathway_members = n_hit,
    Extreme_position = as.integer(extreme_position),
    Extreme_ES = running_es[[extreme_position]],
    Seed = as.integer(seed),
    Historical_DEP_compatible = compatibility$exact,
    Source = "Loaded previous DEP",
    Background_policy = "KEGG-annotated tested-protein intersection",
    stringsAsFactors = FALSE
  )

  list(
    archive = list(
      stage = .protvis_dep_stage_label(group1, group2),
      pathway = pathway$name,
      term = pathway$term,
      contrast = paste(group1, "-", group2),
      rank_metric_name = rank_metric
    ),
    rank_tbl = rank_tbl,
    extreme_position = as.integer(extreme_position),
    extreme_es = running_es[[extreme_position]],
    fgsea_result = fgsea_result,
    metadata = metadata,
    compatibility = compatibility
  )
}


.protvis_gsea_combined_summary <- function(results) {
  if (!length(results)) return(data.frame())

  meta_value <- function(meta, column, default = NA) {
    if (!column %in% names(meta) || !nrow(meta)) {
      return(default)
    }
    meta[[column]][[1L]]
  }

  rows <- lapply(names(results), function(comparison) {
    item <- results[[comparison]]
    fg <- item$fgsea_result
    meta <- item$metadata
    comparison <- meta_value(meta, "Comparison", comparison)
    source <- as.character(
      meta_value(meta, "Source", "Loaded previous DEP")
    )
    compatible <- isTRUE(
      meta_value(meta, "Historical_DEP_compatible", FALSE)
    )

    if (is.null(fg) || !nrow(fg)) {
      return(data.frame(
        Comparison = comparison,
        Source = source,
        Pathway = as.character(
          meta_value(meta, "Pathway", NA_character_)
        ),
        ES = NA_real_,
        NES = NA_real_,
        pval = NA_real_,
        padj = NA_real_,
        size = as.integer(
          meta_value(meta, "Pathway_members", NA_integer_)
        ),
        Ranked_proteins = as.integer(
          meta_value(meta, "Ranked_proteins", NA_integer_)
        ),
        Historical_DEP_compatible = compatible,
        stringsAsFactors = FALSE
      ))
    }

    data.frame(
      Comparison = comparison,
      Source = source,
      Pathway = as.character(fg$pathway[[1L]]),
      ES = as.numeric(fg$ES[[1L]]),
      NES = as.numeric(fg$NES[[1L]]),
      pval = as.numeric(fg$pval[[1L]]),
      padj = as.numeric(fg$padj[[1L]]),
      size = as.integer(fg$size[[1L]]),
      Ranked_proteins = as.integer(
        meta_value(meta, "Ranked_proteins", NA_integer_)
      ),
      Historical_DEP_compatible = compatible,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}


# Cache scope excludes GSEA's own appended run, but includes the actual
# project, active matrix, sample metadata, DEP run records and fit values.
.protvis_gsea_dep_context <- function(state) {
  d <- state$dataset
  history <- d$process_info$history %||% list()
  history <- Filter(function(x) any(grepl("differential|^DEP$", x$stage %||% "",
                                        ignore.case = TRUE)), history)
  list(workdir = state$workdir, project = d$metadata$project_key,
       matrix = d$expression_data, samples = d$sample_info,
       active_run = d$metadata$workflow$active_matrix_run_id,
       dep = d$analysis_results$DEP, differential = d$analysis_results$differential_analysis,
       shared_dep = state$dep_results, history = history)
}

.protvis_gsea_selected <- function(input, available) {
  intersect(input %||% character(), available)
}

#' GSEA module server

#' GSEA module server
#' @import shiny
#' @name gsea_server
#' @export
#'
gsea_server <- function(id, shared_state = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    gsea_res_val <- shiny::reactiveVal()
    top_df_val <- shiny::reactiveVal()
    saved_run <- shiny::reactiveVal()
    archived_val <- function(value) {
      if (!missing(value)) return(saved_run(value))
      run <- saved_run()
      if (!is.null(run) && isTRUE(input$curve_key %in% names(run$results))) run$focus <- input$curve_key
      run
    }
    catalog <- shiny::reactive(tryCatch(.protvis_gsea_catalog(), error = function(e) {
      shiny::showNotification(conditionMessage(e), type = "error", duration = NULL)
      NULL
    }))
    shiny::observeEvent(TRUE, {
      shiny::updateSelectizeInput(session, "archive_pathway", choices = shiny::req(catalog())$choices,
                                  selected = "map00940")
    }, once = TRUE)
    previous_dep_val <- shiny::reactiveVal(
      list(
        results = list(),
        provenance = list(),
        source = NULL
      )
    )

    load_previous_dep_results <- function() {
      dataset <- shared_state$dataset
      # A session-level list can outlive a project switch. Prefer results
      # attached to the current object, not the unowned shared list.
      results <- list()
      provenance <- list()
      source <- NULL

      if (!length(results) &&
          inherits(dataset, "ProtVis_dataset")) {
        dep <- dataset$analysis_results$DEP %||% list()
        results <- dep$results %||% list()
        provenance <- dep$provenance %||% list()
        if (length(results)) {
          source <- "Current ProtVis_dataset"
        }
      }

      if (!length(results) && inherits(dataset, "ProtVis_dataset")) {
        results <- dataset$analysis_results$differential_analysis$fits %||% list()
        if (length(results)) source <- "Active differential analysis"
      }
      if (!length(results)) {
        workdir <- as.character(shared_state$workdir %||% "")
        step7 <- if (nzchar(workdir)) {
          file.path(
            workdir,
            "Step7_differential_analysis.rda"
          )
        } else {
          ""
        }
        if (nzchar(step7) && file.exists(step7)) {
          dataset7 <- .protvis_load_stage_dataset(step7)
          same_project <- is.null(dataset) ||
            (!is.null(dataset7) && identical(dataset7$expression_data, dataset$expression_data) &&
             identical(dataset7$sample_info, dataset$sample_info) &&
             identical(dataset7$metadata$project_key, dataset$metadata$project_key))
          if (!is.null(dataset7) && same_project) {
            dep <- dataset7$analysis_results$DEP %||% list()
            results <- dep$results %||% list()
            provenance <- dep$provenance %||% list()
            if (length(results)) {
              source <- "Step7_differential_analysis.rda"
            }
          }
        }
      }

      if (!length(results)) {
        stop(
          "No previous DEP results were found. Run Differential ",
          "Analysis first or load a project containing ",
          "Step7_differential_analysis.rda.",
          call. = FALSE
        )
      }

      list(
        results = results,
        provenance = provenance,
        source = source %||% "Previous DEP results"
      )
    }

    previous_context <- shiny::reactiveVal()
    shiny::observe({
      context <- .protvis_gsea_dep_context(shared_state)
      old <- shiny::isolate(previous_context())
      if (!identical(context, old)) {
        previous_context(context)
        previous_dep_val(list(results = list(), provenance = list(), source = NULL))
        archived_val(NULL)
        gsea_res_val(NULL)
        top_df_val(NULL)
        shiny::updateSelectInput(session, "focus_comparison", choices = character(), selected = character())
        shiny::updateSelectInput(session, "curve_key", choices = character(), selected = character())
      }
    }, priority = 100)

    # A new ranking must never be shown with the preceding run's curve.
    shiny::observeEvent(list(input$archive_reproduction_source, input$archive_rank_metric,
                             input$archive_filter_mode, input$archive_p_metric, input$archive_p_cutoff,
                             input$archive_abs_logfc, input$archive_seed,
                             input$archive_pathway, input$dep_comparisons), {
      archived_val(NULL)
    }, ignoreInit = TRUE, priority = 10)

    shiny::observeEvent(list(input$analysis_mode, input$expr_file, input$group_file,
                             input$ko_file, input$minGSSize, input$maxGSSize), {
      gsea_res_val(NULL)
      top_df_val(NULL)
      archived_val(NULL)
    }, ignoreInit = TRUE, priority = 10)

    shiny::observeEvent(input$load_previous_dep, {
      bundle <- tryCatch(
        load_previous_dep_results(),
        error = function(e) e
      )
      if (inherits(bundle, "error")) {
        previous_dep_val(list(
          results = list(),
          provenance = list(),
          source = NULL
        ))
        archived_val(NULL)
        shiny::showNotification(
          conditionMessage(bundle),
          type = "error",
          duration = 8
        )
        return()
      }

      previous_dep_val(bundle)
      comparisons <- names(bundle$results)
      if (isTRUE(.pv_figure4d_source(shared_state$dataset))) {
        shiny::updateRadioButtons(session, "archive_reproduction_source", selected = "figure_archive")
      } else {
        shiny::updateRadioButtons(session, "archive_reproduction_source", selected = "previous_dep")
      }
      rootve <- .protvis_gsea_rootve_comparison(comparisons)

      shiny::updateSelectInput(
        session,
        "focus_comparison",
        choices = comparisons,
        selected = rootve
      )

      shiny::updateCheckboxGroupInput(session, "dep_comparisons",
                                      choices = comparisons, selected = comparisons)
      archived_val(NULL)
      shiny::showNotification(
        paste0(
          "Loaded ", length(comparisons),
          " DEP comparison(s). Root_VE is selected as the focus when available."
        ),
        type = "message",
        duration = 5
      )
    }, ignoreInit = TRUE)

    output$dep_load_status <- shiny::renderUI({
      bundle <- previous_dep_val()
      results <- bundle$results %||% list()
      exact_focus <- identical(
        input$archive_reproduction_source %||% "figure_archive",
        "figure_archive"
      )

      if (!length(results)) {
        return(
          shiny::div(
            class = "small mt-2",
            shiny::span(
              if (exact_focus) {
                "Load DEP results from the verified study before reproduction."
              } else {
                "No previous DEP results loaded."
              },
              class = if (exact_focus) {
                "text-success"
              } else {
                "text-muted"
              }
            )
          )
        )
      }

      rootve <- .protvis_gsea_rootve_comparison(names(results))
      root_status <- .protvis_gsea_dep_compatibility(
        results[[rootve]]
      )

      shiny::div(
        class = "small mt-2",
        shiny::span(
          class = "text-success fw-semibold",
          paste0(
            "✓ ", length(results),
            " comparison(s) loaded"
          )
        ),
        shiny::tags$br(),
        shiny::span(
          bundle$source %||% "Previous DEP results",
          class = "text-muted"
        ),
        shiny::tags$br(),
        if (exact_focus) {
          shiny::span(
            paste0(
              "Verified study data are required for archived curves. Select a loaded DEP comparison."
            ),
            class = "text-success"
          )
        } else {
          shiny::span(
            root_status$label,
            class = if (isTRUE(root_status$exact)) {
              "text-success"
            } else {
              "text-warning"
            }
          )
        }
      )
    })


    output$dep_comparisons_ui <- shiny::renderUI({
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      if (!length(comparisons)) {
        return(
          shiny::helpText(
            "Load previous DEP results to list comparisons."
          )
        )
      }
      selected <- isolate(input$dep_comparisons)
      selected <- intersect(
        selected %||% comparisons,
        comparisons
      )

      shiny::checkboxGroupInput(
        session$ns("dep_comparisons"),
        label = NULL,
        choices = comparisons,
        selected = selected,
        inline = FALSE
      )
    })

    output$dep_selected_count <- shiny::renderText({
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      selected <- intersect(
        input$dep_comparisons %||% character(),
        comparisons
      )
      paste0(length(selected), " selected")
    })

    shiny::observeEvent(input$study_pairs, {
      available <- names(previous_dep_val()$results)
      if (!isTRUE(.pv_figure4d_source(shared_state$dataset))) {
        shiny::showNotification("The study shortcut requires verified B73/Y12 study values.", type = "warning")
        return()
      }
      stages <- c("Shoot_VE-V2", "Shoot_V4-V8")
      key <- .protvis_gsea_stage(available)
      pairs <- available[match(stages, key)]
      if (length(pairs) != 2L || anyNA(pairs)) {
        shiny::showNotification("Load both Shoot DEP comparisons first.", type = "warning")
        return()
      }
      archived_val(NULL)
      shiny::updateCheckboxGroupInput(session, "dep_comparisons", selected = pairs)
      shiny::updateSelectizeInput(session, "archive_pathway", selected = names(.pf_terms))
      shiny::updateRadioButtons(session, "archive_reproduction_source", selected = "figure_archive")
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$dep_root_only, {
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      if (!length(comparisons)) return()

      rootve <- .protvis_gsea_rootve_comparison(
        comparisons
      )
      if (is.na(rootve) || !nzchar(rootve)) return()

      shiny::updateCheckboxGroupInput(
        session,
        "dep_comparisons",
        choices = comparisons,
        selected = rootve,
        inline = FALSE
      )
      shiny::updateSelectInput(
        session,
        "focus_comparison",
        choices = rootve,
        selected = rootve
      )
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$dep_select_all, {
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      shiny::updateCheckboxGroupInput(
        session,
        "dep_comparisons",
        choices = comparisons,
        selected = comparisons,
        inline = FALSE
      )
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$dep_clear_all, {
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      shiny::updateCheckboxGroupInput(
        session,
        "dep_comparisons",
        choices = comparisons,
        selected = character(),
        inline = FALSE
      )
    }, ignoreInit = TRUE)

    shiny::observe({
      comparisons <- names(
        previous_dep_val()$results %||% list()
      )
      if (!length(comparisons)) return()

      selected <- intersect(
        input$dep_comparisons %||% character(),
        comparisons
      )

      if (!length(selected)) {
        shiny::updateSelectInput(session, "focus_comparison", choices = character(), selected = character())
        return()
      }
      current <- input$focus_comparison %||% ""
      rootve <- .protvis_gsea_rootve_comparison(selected)
      focus <- if (current %in% selected) {
        current
      } else {
        rootve
      }

      shiny::updateSelectInput(
        session,
        "focus_comparison",
        choices = selected,
        selected = focus
      )
    })

    shiny::observeEvent(input$run, {
      mode <- input$analysis_mode %||% "standard"
      archived_val(NULL)
      gsea_res_val(NULL)
      top_df_val(NULL)

      if (identical(mode, "archived")) {
        bundle <- previous_dep_val()
        dep_results <- bundle$results %||% list()
        source_mode <- input$archive_reproduction_source %||%
          "figure_archive"

        if (!length(dep_results) &&
            !identical(source_mode, "figure_archive")) {
          shiny::showNotification(
            "Load previous DEP results first.",
            type = "error",
            duration = 7
          )
          return()
        }

        available <- names(dep_results)
        root_name <- "B73_Root_VE_vs_Y12_Root_VE"
        selected <- .protvis_gsea_selected(input$dep_comparisons, available)
        if (!length(selected)) {
          shiny::showNotification(
            "Select at least one DEP comparison.",
            type = "error",
            duration = 6
          )
          return()
        }

        focus <- input$focus_comparison %||%
          .protvis_gsea_rootve_comparison(selected)
        if (!focus %in% selected) {
          focus <- .protvis_gsea_rootve_comparison(selected)
        }

        seed <- suppressWarnings(
          as.integer(input$archive_seed %||% 20260920L)
        )
        if (!is.finite(seed) || seed < 1L) {
          seed <- 20260920L
        }

        pathways <- unique(input$archive_pathway)
        if (!length(pathways)) {
          shiny::showNotification("Select at least one pathway.", type = "warning")
          return()
        }
        built_in <- shiny::req(catalog())
        dataset <- shared_state$dataset
        if (identical(source_mode, "figure_archive") &&
            !isTRUE(.pv_figure4d_source(dataset))) {
          archived_val(NULL)
          shiny::showNotification("Study reproduction requires verified B73/Y12 study values. Select recalculation from loaded DEP for user data.",
                                  type = "error", duration = 8)
          return()
        }
        dep <- dataset$analysis_results$differential_analysis
        shoots <- selected[.protvis_gsea_stage(selected) %in% c("Shoot_VE-V2","Shoot_V4-V8")]
        study_input <- NULL
        if (identical(source_mode,"figure_archive") && length(shoots) &&
            any(pathways %in% names(.pf_terms)) && !is.null(dataset$expression_data)) {
          study_input <- tryCatch(.protvis_gsea_study_input(dataset,shoots),
            error = function(e) e)
          if (inherits(study_input,"error")) {
            archived_val(NULL)
            shiny::showNotification(conditionMessage(study_input),type="error")
            return()
          }
        }
        results <- list()
        errors <- character()
        for (comparison in selected) for (term in pathways) {
          key <- paste(comparison, term, sep = " / ")
          bundled <- identical(source_mode, "figure_archive")
          use_exact_root <- bundled && identical(comparison, root_name) && term == "map00940"
          stage <- .protvis_gsea_stage(comparison)
          verified <- comparison %in% shoots && !is.null(study_input) && term %in% names(.pf_terms)
          item <- if (use_exact_root) {
            tryCatch(.protvis_gsea_run_archived(seed = seed), error = function(e) e)
          } else if (verified) {
            tryCatch({
              z <- .protvis_gsea_study_item(study_input, stage, term, built_in$sets)
              z$metadata$Comparison <- comparison
              z
            }, error = function(e) e)
          } else if (bundled && comparison %in% shoots && term %in% names(.pf_terms)) {
            simpleError("Study matrix not verified. Load normalized Maxquant_Export.xlsx or select Recalculate from loaded DEP result.")
          } else if (comparison %in% names(dep_results)) {
            tryCatch(
              .protvis_gsea_run_dep_comparison(
                dep_result = dep_results[[comparison]],
                comparison = comparison,
                kegg_background = built_in$background,
                pathway_name = term,
                rank_metric =
                  input$archive_rank_metric %||% "t",
                filter_mode =
                  input$archive_filter_mode %||% "all",
                p_metric =
                  input$archive_p_metric %||% "none",
                p_cutoff =
                  input$archive_p_cutoff %||% 0.05,
                abs_logfc =
                  input$archive_abs_logfc %||% 0,
                seed = seed
              ),
              error = function(e) e
            )
          } else {
            structure(
              list(
                message = paste0(
                  "No loaded DEP result is available for ",
                  comparison, "."
                ),
                call = NULL
              ),
              class = c("simpleError", "error", "condition")
            )
          }

          if (!inherits(item, "error") && !nrow(item$fgsea_result)) {
            item <- simpleError("No eligible gene set for this comparison.")
          }
          if (inherits(item, "error")) {
            errors[[key]] <- conditionMessage(item)
          } else {
            results[[key]] <- item
          }
        }

        if (!length(results)) {
          archived_val(NULL)
          shiny::showNotification(
            paste(
              "GSEA failed for all selected comparisons:",
              paste(
                paste0(names(errors), ": ", errors),
                collapse = " | "
              )
            ),
            type = "error",
            duration = 10
          )
          return()
        }

        preferred <- names(results)[startsWith(names(results), paste0(focus, " / "))]
        focus <- if (length(preferred)) preferred[[1L]] else names(results)[[1L]]
        # Each ordinary fgsea call tests one set. Adjust across selected
        # sets within a comparison, excluding historical nominal P values.
        for (comparison in selected) {
          keys <- names(results)[vapply(results, function(x)
            identical(x$metadata$Comparison[[1L]], comparison) &&
              !is.na(x$fgsea_result$padj[[1L]]), logical(1))]
          if (length(keys) < 2L) next
          p <- vapply(results[keys], function(x) x$fgsea_result$pval[[1L]], numeric(1))
          adjusted <- stats::p.adjust(p, method = "BH")
          for (k in keys) results[[k]]$fgsea_result$padj <- adjusted[[k]]
        }
        summary <- .protvis_gsea_combined_summary(results)
        summary$Term <- sub("^.*/ ", "", names(results))
        shiny::updateSelectInput(session, "curve_key",
          choices = stats::setNames(names(results), paste(names(results), summary$Pathway)),
          selected = focus)
        archived_val(list(
          results = results,
          summary = summary,
          focus = focus,
          source = if (identical(
            source_mode,
            "figure_archive"
          )) {
            "Built-in study and loaded DEP"
          } else {
            bundle$source
          },
          errors = errors,
          reproduction_source = source_mode
        ))

        focus_result <- results[[focus]]
        .protvis_record_shared_run(
          shared_state,
          module = "gsea",
          method = if (identical(
            source_mode,
            "figure_archive"
          )) {
            "selected_study_and_DEP_GSEA"
          } else {
            "previous_DEP_weighted_GSEA"
          },
          category = "enrichment",
          parameters = list(
            comparisons = selected,
            focus_comparison = focus,
            reproduction_source = source_mode,
            pathway = pathways,
            rank_metric =
              focus_result$metadata$Rank_metric[[1L]],
            weighted_p = 1,
            seed = seed,
            study_seed = 42L, study_permutations = 50000L,
            minSize = 5L,
            maxSize = 500L,
            eps = 0
          ),
          tables = list(
            gsea_summary = summary,
            focus_gsea_results =
              focus_result$fgsea_result,
            focus_metadata =
              focus_result$metadata,
            focus_ranked_background =
              focus_result$rank_tbl
          ),
          plot_data = list(
            focus_enrichment_curve =
              focus_result$rank_tbl
          ),
          plot_config = list(
            focus_comparison = focus,
            reproduction_source = source_mode,
            extreme_position =
              focus_result$extreme_position,
            left_label = if (isTRUE(focus_result$archive$study)) "B73" else "Up",
            right_label = if (isTRUE(focus_result$archive$study)) "Y12" else "Down"
          )
        )

        if (length(errors)) {
          shiny::showNotification(
            paste0(
              "Completed ", length(results),
              " result(s); ",
              length(errors),
              " result(s) failed."
            ),
            type = "warning",
            duration = 7
          )
        }
        return()
      }

      shiny::req(
        input$expr_file,
        input$group_file,
        input$ko_file
      )

      expr <- data.table::fread(
        input$expr_file$datapath
      )
      group <- data.table::fread(
        input$group_file$datapath
      )
      ko <- data.table::fread(
        input$ko_file$datapath
      )

      mat <- base::as.matrix(expr[, -1])
      base::rownames(mat) <- expr$ID
      group_df <- base::data.frame(
        row.names = group$Sample,
        condition = group$Group
      )

      dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = mat,
        colData = group_df,
        design = ~ condition
      )
      dds <- DESeq2::DESeq(dds)
      res <- DESeq2::results(dds)
      res <- res[!is.na(res$log2FoldChange), ]

      gene_ranks <- res$log2FoldChange
      base::names(gene_ranks) <- base::rownames(res)
      gene_ranks <- base::sort(
        gene_ranks,
        decreasing = TRUE
      )

      term2gene <- data.table::rbindlist(
        base::lapply(
          seq_len(base::nrow(ko)),
          function(i) {
            genes <- base::unlist(
              base::strsplit(
                ko[i, 3][[1]],
                ";"
              )
            )
            data.table::data.table(
              term = ko[i, 1][[1]],
              gene = genes
            )
          }
        )
      )

      .protvis_require_optional(
        "clusterProfiler",
        "GSEA analysis"
      )
      gsea_res <- clusterProfiler::GSEA(
        geneList = gene_ranks,
        TERM2GENE = term2gene,
        pvalueCutoff = 1,
        minGSSize = input$minGSSize,
        maxGSSize = input$maxGSSize
      )
      gsea_res_val(gsea_res)

      df <- gsea_res@result
      if (isTRUE(input$sig_only)) {
        df <- df[df$p.adjust < 0.05, , drop = FALSE]
      }
      if (identical(input$sort_by, "NES")) {
        df <- df[order(-abs(df$NES)), , drop = FALSE]
      } else {
        df <- df[order(df$p.adjust), , drop = FALSE]
      }
      top_df <- df[
        seq_len(min(nrow(df), input$plot_top_x)),
        ,
        drop = FALSE
      ]
      top_df_val(top_df)

      if (nrow(top_df) > 0) {
        shiny::updateSelectInput(
          session,
          "pathway",
          choices = top_df$Description
        )
      }

      .protvis_record_shared_run(
        shared_state,
        module = "gsea",
        method = "clusterProfiler_GSEA",
        category = "enrichment",
        parameters = list(
          minGSSize = input$minGSSize,
          maxGSSize = input$maxGSSize,
          significant_only = isTRUE(input$sig_only),
          sort_by = input$sort_by,
          top_n = input$plot_top_x
        ),
        tables = list(
          gsea_results =
            as.data.frame(gsea_res@result),
          top_pathways =
            as.data.frame(top_df),
          gene_ranks = data.frame(
            gene = names(gene_ranks),
            rank = as.numeric(gene_ranks),
            stringsAsFactors = FALSE
          )
        ),
        plot_data = list(
          top_pathways = as.data.frame(top_df)
        ),
        plot_config = list(
          selected_pathway =
            input$pathway %||% NA_character_
        )
      )
    })

    output$gsea_table <- DT::renderDT({
      top_df_val()
    })

    output$dotplot <- shiny::renderPlot({
      gsea_res <- gsea_res_val()
      top_df <- top_df_val()
      shiny::req(gsea_res, top_df)
      if (nrow(top_df) > 0) {
        sub_res <- gsea_res
        sub_res@result <- top_df
        .protvis_require_optional(
          "clusterProfiler",
          "GSEA dot plot"
        )
        print(
          clusterProfiler::dotplot(
            sub_res,
            showCategory = nrow(top_df)
          )
        )
      }
    })

    output$gsea_plot <- shiny::renderPlot({
      .protvis_require_optional(
        "GseaVis",
        "GSEA enrichment-curve visualization"
      )
      gsea_res <- gsea_res_val()
      shiny::req(gsea_res, input$pathway)
      print(
        GseaVis::gseaNb(
          object = gsea_res,
          geneSetID = input$pathway,
          subPlot = 3
        )
      )
    })

    output$archive_status <- shiny::renderUI({
      run <- archived_val()
      bundle <- previous_dep_val()

      if (is.null(run)) {
        loaded <- length(
          bundle$results %||% list()
        )
        return(
          shiny::div(
            class = "pv-gsea-status-wrap",
            shiny::div(
              if (loaded) {
                paste0(
                  "✓ ", loaded,
                  " previous DEP comparison(s) loaded"
                )
              } else {
                "Load previous DEP results to start GSEA."
              },
              class = "pv-gsea-status-title"
            ),
            if (loaded) {
              shiny::div(
                "Select comparisons and run GSEA. ",
                "Root_VE is used as the default focus.",
                class = "text-muted small"
              )
            }
          )
        )
      }

      focus <- run$focus
      result <- run$results[[focus]]
      fg <- result$fgsea_result

      nes <- if (nrow(fg)) {
        signif(fg$NES[[1L]], 4)
      } else {
        NA_real_
      }
      padj <- if (nrow(fg)) {
        signif(fg$padj[[1L]], 4)
      } else {
        NA_real_
      }

      compatible <- isTRUE(
        result$metadata$
          Historical_DEP_compatible[[1L]]
      )

      shiny::div(
        class = "pv-gsea-status-wrap",

        shiny::div(
          paste0(
            "✓ GSEA completed · focus: ",
            focus
          ),
          class = "pv-gsea-status-title"
        ),

        shiny::div(
          class = "pv-gsea-kpis",

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span("Results"),
            shiny::tags$strong(
              length(run$results)
            )
          ),

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span("Rank metric"),
            shiny::tags$strong(
              result$metadata$Rank_metric[[1L]]
            )
          ),

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span("Proteins"),
            shiny::tags$strong(
              format(
                nrow(result$rank_tbl),
                big.mark = ","
              )
            )
          ),

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span("Pathway hits"),
            shiny::tags$strong(
              sum(result$rank_tbl$in_pathway)
            )
          ),

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span("NES"),
            shiny::tags$strong(
              if (is.finite(nes)) nes else "—"
            )
          ),

          shiny::span(
            class = "pv-gsea-kpi",
            shiny::span(if (is.na(padj)) "Nominal P" else "padj"),
            shiny::tags$strong(
              if (is.finite(padj)) padj else signif(fg$pval[[1L]], 4)
            )
          ),

          shiny::span(
            class = paste(
              "pv-gsea-kpi",
              if (compatible) {
                "pv-gsea-kpi-success"
              } else {
                "pv-gsea-kpi-warning"
              }
            ),
            shiny::span("Built-in"),
            shiny::tags$strong(
              if (compatible) {
                "exact"
              } else {
                "different DEP"
              }
            )
          )
        ),

        if (length(run$errors)) {
          shiny::div(
            paste0(
              "Failed results: ",
              paste(names(run$errors), run$errors, sep = ": ", collapse = " | ")
            ),
            class = "text-warning small"
          )
        }
      )
    })

    output$archive_table <- DT::renderDT({
      run <- archived_val()
      shiny::req(run)

      DT::datatable(
        run$summary,
        rownames = FALSE,
        extensions = "Buttons",
        class = "compact stripe hover",
        options = list(
          dom = "Btip",
          buttons = c("copy", "csv"),
          paging = FALSE,
          searching = FALSE,
          info = FALSE,
          scrollX = TRUE,
          autoWidth = TRUE
        )
      )
    })

    output$archive_metadata_ui <- shiny::renderUI({
      run <- archived_val()
      shiny::req(run)

      result <- run$results[[run$focus]]
      meta <- result$metadata

      field_map <- c(
        Comparison = "Comparison",
        Group1 = "Group 1",
        Group2 = "Group 2",
        Pathway = "Pathway",
        KEGG_term = "KEGG term",
        Rank_metric = "Ranking metric",
        Protein_filter = "Protein filter",
        P_filter = "P filter",
        P_cutoff = "P cutoff",
        Min_abs_log2FC = "Minimum |log2FC|",
        Ranked_proteins = "Ranked proteins",
        Pathway_members = "Pathway members",
        Extreme_position = "Extreme position",
        Extreme_ES = "Extreme ES",
        Seed = "Random seed",
        Historical_DEP_compatible =
          "Built-in DEP workflow compatible",
        Source = "Source",
        Background_policy = "Background policy"
      )

      available <- intersect(
        names(field_map),
        names(meta)
      )

      format_meta_value <- function(field, value) {
        if (!length(value) || is.na(value[[1L]])) {
          return("—")
        }

        value <- value[[1L]]

        if (is.logical(value)) {
          return(if (isTRUE(value)) "TRUE" else "FALSE")
        }

        if (is.numeric(value)) {
          if (field %in% c(
            "Extreme_ES",
            "P_cutoff",
            "Min_abs_log2FC"
          )) {
            return(
              format(
                signif(value, 5),
                scientific = FALSE,
                trim = TRUE
              )
            )
          }

          if (field %in% c(
            "Ranked_proteins",
            "Pathway_members",
            "Extreme_position",
            "Seed"
          )) {
            return(
              format(
                value,
                big.mark = ",",
                scientific = FALSE,
                trim = TRUE
              )
            )
          }
        }

        as.character(value)
      }

      cells <- lapply(
        available,
        function(field) {
          shiny::tagList(
            shiny::div(
              field_map[[field]],
              class = "pv-gsea-meta-label"
            ),
            shiny::div(
              format_meta_value(
                field,
                meta[[field]]
              ),
              class = "pv-gsea-meta-value"
            )
          )
        }
      )

      shiny::div(
        class = "pv-gsea-meta-grid",
        cells
      )
    })

    output$archive_curve_title <- shiny::renderUI({
      run <- archived_val()
      if (is.null(run)) {
        return(
          "GSEA · selected pathway"
        )
      }
      result <- run$results[[run$focus]]
      if (isTRUE(result$archive$study)) return(paste(result$archive$pathway,
        "· Study GSEA · B73 (+) / Y12 (−) · Historical nominal P (exploratory)"))
      shiny::tags$span(
        paste0(
          result$archive$pathway,
          " · ",
          run$focus, " · ", result$metadata$Rank_metric[[1L]],
          " · ", nrow(result$rank_tbl), " ranked proteins"
        )
      )
    })

    study_table <- shiny::reactive({
      run <- shiny::req(archived_val())
      .protvis_gsea_summary_panel(run$results)
    })
    output$study_table_ui <- shiny::renderUI({
      if (!is.null(study_table()))
        shiny::plotOutput(session$ns("study_table"),height="auto")
    })
    plot_width <- function(id) session$clientData[[paste0("output_",session$ns(id),"_width")]] %||% 980
    output$study_table <- shiny::renderPlot({
      .pf_draw_table(shiny::req(study_table()))
    },height=function() max(120,plot_width("study_table")*184/980),res=96)
    focus_items <- shiny::reactive(.protvis_gsea_focus(shiny::req(archived_val())))
    output$archive_curve <- shiny::renderPlot({
      items <- focus_items()
      .pf_gsea_plot(items,isTRUE(items[[1]]$archive$study))
    },height=function() {
      items <- focus_items()
      ratio <- if(length(items)==1L) 370/655 else if(items[[1]]$archive$term=="map00940") 419/980 else 323/980
      max(240,plot_width("archive_curve")*ratio)
    },res=96)

    output$download_csv <- shiny::downloadHandler(
      filename = function() {
        if (identical(
          input$analysis_mode,
          "archived"
        )) {
          return(
            paste0(
              "GSEA_previous_DEP_summary_",
              base::Sys.Date(),
              ".csv"
            )
          )
        }
        paste0(
          "GSEA_result_",
          base::Sys.Date(),
          ".csv"
        )
      },
      content = function(file) {
        if (identical(
          input$analysis_mode,
          "archived"
        )) {
          run <- archived_val()
          shiny::req(run)
          utils::write.csv(
            run$summary,
            file,
            row.names = FALSE
          )
          return()
        }

        res <- gsea_res_val()
        shiny::req(res)
        utils::write.csv(
          res@result,
          file,
          row.names = FALSE
        )
      }
    )

    output$download_dotplot <- shiny::downloadHandler(
      filename = function() {
        paste0(
          "dotplot_",
          base::Sys.Date(),
          ".pdf"
        )
      },
      content = function(file) {
        gsea_res <- gsea_res_val()
        top_df <- top_df_val()
        shiny::req(gsea_res, top_df)
        sub_res <- gsea_res
        sub_res@result <- top_df
        .protvis_require_optional(
          "clusterProfiler",
          "GSEA dot plot export"
        )
        grDevices::pdf(
          file,
          width = 8,
          height = 6
        )
        print(
          clusterProfiler::dotplot(
            sub_res,
            showCategory = nrow(top_df)
          )
        )
        grDevices::dev.off()
      }
    )

    output$download_curve <- shiny::downloadHandler(
      filename = function() {
        if (identical(
          input$analysis_mode,
          "archived"
        )) {
          return(
            paste0(
              "GSEA_selected_pathways_",
              base::Sys.Date(),
              ".pdf"
            )
          )
        }
        paste0(
          "gsea_curve_",
          base::Sys.Date(),
          ".pdf"
        )
      },
      content = function(file) {
        if (identical(
          input$analysis_mode,
          "archived"
        )) {
          run <- archived_val()
          shiny::req(run)
          grDevices::pdf(file,width=8.2,height=3.85,useDingbats=FALSE)
          on.exit(grDevices::dev.off(), add = TRUE)
          tab <- .protvis_gsea_summary_panel(run$results)
          if (!is.null(tab)) .pf_draw_table(tab)
          for (items in .protvis_gsea_pages(run$results))
            .pf_gsea_plot(items,isTRUE(items[[1]]$archive$study))
          return()
        }

        .protvis_require_optional(
          "GseaVis",
          "GSEA enrichment-curve export"
        )
        gsea_res <- gsea_res_val()
        shiny::req(
          gsea_res,
          input$pathway
        )
        grDevices::pdf(
          file,
          width = 8,
          height = 6
        )
        print(
          GseaVis::gseaNb(
            object = gsea_res,
            geneSetID = input$pathway,
            subPlot = 3
          )
        )
        grDevices::dev.off()
      }
    )
  })
}
