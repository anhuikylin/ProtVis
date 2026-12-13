# Explicit mappings for lower-level evidence and project-level joins.
.pv_ids <- function(x, label, unique_ids = FALSE) {
  x <- trimws(as.character(x))
  if (!length(x) || anyNA(x) || any(!nzchar(x))) stop("Missing ", label)
  if (unique_ids && anyDuplicated(x)) stop("Duplicate ", label, ". Resolve ambiguous mappings first.")
  x
}

.pv_evidence <- function(data, level, protein, feature, sample, intensity,
                         method = c("sum", "mean"), source = "User-defined matrix",
                         sample_info = NULL, q_column = "", threshold = .01, collapse_equal = FALSE) {
  method <- match.arg(method)
  level <- match.arg(level, c("PSM", "Precursor", "Peptide", "Protein group"))
  if (!all(c(protein, feature, sample, intensity) %in% names(data)) ||
      length(unique(c(protein, sample, intensity))) != 3L) stop("Specify distinct protein, sample and intensity columns.")
  if (!length(feature) || (level != "Protein group" && any(feature %in% c(protein, sample, intensity))))
    stop("Select the original evidence ID.")
  keep <- rep(TRUE, nrow(data))
  if (nzchar(q_column)) {
    q <- data[[q_column]]
    if (!is.numeric(q) || any(q < 0 | q > 1, na.rm = TRUE) || !is.finite(threshold) ||
        threshold < 0 || threshold > 1) stop("Invalid q-values or threshold.")
    keep <- is.finite(q) & q <= threshold
  }
  z <- data[keep, , drop = FALSE]
  p <- .pv_ids(z[[protein]], "protein ID")
  s <- .pv_ids(z[[sample]], "sample ID")
  keys <- lapply(z[feature], .pv_ids, label = "feature ID")
  f <- do.call(paste, c(unname(lapply(keys, function(k) paste0(nchar(k), ":", k))), sep = "|"))
  v <- z[[intensity]]
  if (!is.numeric(v) || any(is.infinite(v)) || any(v < 0, na.rm = TRUE) ||
      !any(is.finite(v))) stop("Use finite, non-negative linear intensities and NA for missing data.")
  if (isTRUE(collapse_equal)) {
    # A fragment report may repeat the same higher-level quantity per transition.
    repeated <- duplicated(data.frame(s, f, p, v))
    keep[which(keep)[repeated]] <- FALSE
    p <- p[!repeated]
    s <- s[!repeated]
    f <- f[!repeated]
    v <- v[!repeated]
  }
  if (anyDuplicated(data.frame(s, f))) stop("Repeated sample/evidence pair. Resolve shared or duplicate evidence first.")
  tab <- stats::aggregate(list(value = v), list(protein = p, sample = s),
    function(a) if (all(is.na(a))) NA_real_ else if (method == "mean") mean(a, na.rm = TRUE) else sum(a, na.rm = TRUE))
  x <- matrix(NA_real_, length(unique(p)), length(unique(s)), dimnames = list(unique(p), unique(s)))
  x[cbind(match(tab$protein, rownames(x)), match(tab$sample, colnames(x)))] <- tab$value
  if (!is.null(sample_info) && !setequal(.pv_ids(sample_info$sample_id, "sample_id", TRUE), colnames(x)))
    stop("Sample sheet must match retained sample IDs exactly.")
  params <- list(source = source, level = level, protein = protein, feature = feature,
                 sample = sample, intensity = intensity, method = method, q_column = q_column,
                 threshold = threshold, collapse_equal = collapse_equal)
  original <- colnames(x)
  clean <- .protvis_clean_sample_name(original)
  if (anyDuplicated(clean)) stop("Sample names collide after normalization.")
  if (!is.null(sample_info)) {
    sample_info <- sample_info[match(original, sample_info$sample_id), , drop = FALSE]
    sample_info$sample_id <- clean
  }
  object <- create_protvis_dataset(x, sample_info = sample_info, metadata = list(
    source = source, raw_rows = nrow(data), retained_rows = sum(keep), data_level = level))
  if (ncol(object$expression_data) != length(original)) stop("Sample column conflicts with an ID field.")
  object$metadata$sample_mapping <- data.frame(original = original, sample_id = colnames(object$expression_data))
  if (level != "Protein group")
    object <- register_protvis_assay(object, tolower(level), data, source)
  add_protvis_run(object, "evidence_import", method, parameters = params,
    tables = list(evidence = if (level == "Protein group") data else NULL,
                  retention = data.frame(row = seq_along(keep), retained = keep)))
}

.pv_align <- function(left, right, left_id, right_id, mapping = NULL) {
  a <- .pv_ids(left[[left_id]], "protein ID", TRUE)
  b <- .pv_ids(right[[right_id]], "omics ID", TRUE)
  key <- a
  if (!is.null(mapping)) {
    from <- .pv_ids(mapping$protein_id, "mapping protein_id", TRUE)
    to <- .pv_ids(mapping$omics_id, "mapping omics_id", TRUE)
    key <- to[match(a, from)]
  }
  idx <- match(key, b)
  ok <- !is.na(idx)
  if (!any(ok)) stop("No shared IDs. Supply a protein_id / omics_id mapping.")
  x <- left[ok, setdiff(names(left), left_id), drop = FALSE]
  y <- right[idx[ok], setdiff(names(right), right_id), drop = FALSE]
  common <- intersect(names(x), names(y))
  names(x) <- paste0("protein.", names(x))
  names(y) <- paste0("omics.", names(y))
  list(matched = data.frame(ID = a[ok], x, y, check.names = FALSE, row.names = NULL),
       mapping = data.frame(protein_id = a[ok], omics_id = key[ok]),
       protein_only = data.frame(ID = a[!ok]), omics_only = data.frame(ID = setdiff(b, key)),
       shared_columns = data.frame(name = common))
}

.pv_pathway <- function(reactions, ids, pathway, measurements = NULL) {
  required <- c("pathway", "protein_id", "enzyme", "reaction_id", "substrate", "product")
  if (!all(required %in% names(reactions))) stop("Required columns: ", paste(required, collapse = ", "))
  found <- reactions[reactions$pathway %in% pathway & reactions$protein_id %in% ids, , drop = FALSE]
  if (!nrow(found)) stop("No reactions for the selected proteins and pathway.")
  products <- unique(.pv_ids(found$product, "product"))
  matched <- rep(NA_integer_, length(products))
  if (!is.null(measurements))
    matched <- match(products, .pv_ids(measurements$product, "measured product", TRUE))
  candidates <- data.frame(product = products,
    status = ifelse(is.na(matched), "Candidate for validation", "In measurement table"))
  if (!is.null(measurements) && ncol(measurements) > 1L) {
    extra <- measurements[matched, setdiff(names(measurements), "product"), drop = FALSE]
    names(extra) <- paste0("measurement.", names(extra))
    candidates <- data.frame(candidates, extra, row.names = NULL)
  }
  list(reactions = found, products = candidates,
       unmapped = data.frame(protein_id = setdiff(ids, found$protein_id)))
}

.pv_read <- function(file) {
  if (is.null(file)) return(NULL)
  protvis_read_table(file$datapath, filename = file$name)
}

.pv_import_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(sidebar = bslib::sidebar(width = 345,
    shiny::selectInput(ns("source"), "Data source", protvis_supported_sources()$source),
    shiny::radioButtons(ns("mode"), NULL, c("Built-in examples" = "demo", "Upload" = "upload"), inline = TRUE),
    shiny::conditionalPanel("input.mode == 'demo'", ns = ns,
      shiny::selectInput(ns("demo_level"), "Data level", NULL),
      shiny::selectInput(ns("demo_file"), "Example file", NULL),
      shiny::actionButton(ns("demo_load"), "Load demo data", class = "btn-primary"),
      shiny::downloadButton(ns("demo_download"), "Download example"),
      shiny::uiOutput(ns("provenance"))),
    shiny::conditionalPanel("input.mode == 'upload'", ns = ns,
    shiny::selectInput(ns("level"), "Data level", c("Native / wide protein matrix",
      "PSM", "Precursor", "Peptide", "Protein group")),
    shiny::fileInput(ns("file"), "Quantitative table"),
    shiny::fileInput(ns("samples"), "Optional sample sheet (sample_id, group, accession, tissue, stage, …)"),
    shiny::uiOutput(ns("columns")),
    shiny::actionButton(ns("validate"), "Validate and preview")),
    shiny::actionButton(ns("commit"), "Start new project with preview", class = "btn-primary")),
    shiny::h4("Import and harmonize"),
    shiny::p("Use Search for mzML + FASTA. Convert instrument files externally. Native mode uses the source adapter. Other levels require long tables with one unique feature per sample and linear intensities."),
    shiny::p("Resolve decoys, contaminants and shared evidence upstream for mapped long tables. Raw records and filtering decisions are retained."),
    shiny::verbatimTextOutput(ns("report")), DT::DTOutput(ns("preview")),
    shiny::downloadButton(ns("csv"), "Import report"))
}

.pv_import_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    raw <- shiny::reactive(.pv_read(shiny::req(input$file)))
    output$columns <- shiny::renderUI({
      if (input$level == "Native / wide protein matrix") return(NULL)
      cols <- names(raw())
      shiny::tagList(lapply(c("protein", "feature", "sample", "intensity", "q_column"), function(k)
        shiny::selectInput(session$ns(k), k, if (k == "q_column") c("No q filter" = "", cols) else cols,
                           multiple = k == "feature")),
        shiny::checkboxInput(session$ns("collapse"), "Count identical repeated quantities once per sample and feature", FALSE),
        shiny::helpText("Select multiple feature fields for a composite ID, e.g. modified sequence and charge. Conflicting quantities require review."),
        shiny::numericInput(session$ns("cutoff"), "Maximum q-value", .01, 0, 1),
        shiny::selectInput(session$ns("method"), "Protein aggregation", c("sum", "mean")))
    })
    catalog <- .pv_demo_catalog()
    demos <- shiny::reactive(catalog[catalog$source == shiny::req(input$source), , drop = FALSE])
    shiny::observeEvent(input$source, {
      levels <- unique(demos()$level)
      shiny::updateSelectInput(session, "demo_level", choices = levels, selected = levels[1])
      if (!length(levels)) shiny::updateRadioButtons(session, "mode", selected = "upload")
    })
    shiny::observeEvent(list(input$source, input$demo_level), {
      files <- demos()$file[demos()$level %in% input$demo_level]
      shiny::updateSelectInput(session, "demo_file", choices = files, selected = files[1])
    })
    choice <- shiny::reactive({
      x <- demos()
      row <- x[x$level %in% input$demo_level & x$file %in% input$demo_file, , drop = FALSE]
      shiny::req(nrow(row) == 1L)
      row
    })
    output$provenance <- shiny::renderUI({
      if (!nrow(demos())) return(shiny::p("Upload your own matrix for this source."))
      row <- choice()
      shiny::tagList(shiny::h5("Data provenance"), shiny::p(row$citation),
        shiny::a("Original source", href = row$reference, target = "_blank", rel = "noopener"),
        if (row$mapped) shiny::p("Feature ID: ", row$feature, ". Quantity: ", row$intensity,
          if (row$collapse) ". Identical repeated quantities counted once." else "."))
    })
    output$demo_download <- shiny::downloadHandler(function() choice()$file, function(file) {
      if (!file.copy(.pv_demo_path(choice()), file, overwrite = TRUE)) stop("Cannot copy example.")
    })
    settings <- shiny::reactive(list(input$mode, input$demo_level, input$demo_file, input$file, input$samples, input$source, input$level,
      input$protein, input$feature, input$sample, input$intensity, input$q_column, input$cutoff, input$method, input$collapse))
    preview <- shiny::reactiveVal()
    shiny::observeEvent(settings(), preview(NULL), priority = 10)
    shiny::observeEvent(input$demo_load, .pv_try({
      preview(NULL)
      preview(.pv_load_demo(choice()))
    }))
    shiny::observeEvent(input$validate, .pv_try({
      shiny::req(input$file)
      sheet <- .pv_read(input$samples)
      d <- if (input$level == "Native / wide protein matrix") {
        candidate <- import_protvis(input$file$datapath, input$source, filename = input$file$name,
                                    auto_export = FALSE)
        if (!is.null(sheet)) {
          if (!setequal(.pv_ids(sheet$sample_id, "sample_id", TRUE), candidate$sample_info$sample_id))
            stop("Match sample_id to the preview column names.")
          candidate <- import_protvis(input$file$datapath, input$source, sample_info = sheet,
            filename = input$file$name, auto_export = FALSE)
        }
        candidate
      } else .pv_evidence(raw(), input$level, input$protein, input$feature, input$sample,
                          input$intensity, input$method, input$source, sheet, input$q_column, input$cutoff, isTRUE(input$collapse))
      validate_protvis_dataset(d)
      report <- data.frame(filename = input$file$name, md5 = unname(tools::md5sum(input$file$datapath)),
        source = input$source, level = input$level, rows = d$metadata$raw_rows,
        retained = d$metadata$retained_rows, proteins = nrow(d$expression_data),
        samples = ncol(d$expression_data), missing = sum(is.na(d$expression_data)))
      d$metadata$import_report <- report
      preview(d)
    }))
    output$preview <- DT::renderDT(protvis_expression_matrix(shiny::req(preview())), options = list(scrollX = TRUE))
    output$report <- shiny::renderPrint(print(t(shiny::req(preview())$metadata$import_report)))
    output$csv <- shiny::downloadHandler(function() "import_report.csv", function(path)
      utils::write.csv(shiny::req(preview())$metadata$import_report, path, row.names = FALSE))
    shiny::observeEvent(input$commit, .pv_try({
      d <- shiny::req(preview())
      dir <- tempfile("project-", tmpdir = protvis_output_directory(state$workdir))
      dir <- protvis_output_directory(dir)
      d$metadata$output_directory <- dir
      d <- .pv_snapshot(d, dir, "import")
      .protvis_save_stage_dataset(d, file.path(dir, "Step1_project_init.rda"))
      .protvis_save_stage_dataset(d, file.path(dir, "Step2_remove_unreliable_peptide.rda"))
      state$workdir <- dir
      state$data_source <- input$source
      state$dep_results <- list()
      state$dataset_history <- list()
      .protvis_ui_sync_state(d, state)
      shiny::showNotification(paste("Project created in", dir))
    }))
  })
}
