# Select an existing run once, then pass a frozen table to another module.
.pv_project_tables <- function(d, run_id, dep = list()) {
  if (identical(run_id, "current")) {
    tables <- list(Abundance = protvis_expression_matrix(d), Features = d$variable_info)
    tables <- c(tables, d$analysis_results$assays)
    for (key in names(dep)) if (is.data.frame(dep[[key]])) tables[[paste("DEP", key)]] <- dep[[key]]
    for (key in c("differential_analysis", "enrichment", "network")) {
      item <- d$analysis_results[[key]]
      if (is.list(item) && is.data.frame(item$table)) tables[[key]] <- item$table
    }
    return(tables)
  }
  result <- protvis_result(d, run_id)$results
  out <- list()
  collect <- function(x, path) {
    if (is.matrix(x) || is.data.frame(x)) {
      if (is.matrix(x) || (startsWith(path, "matrices/") && !"ID" %in% names(x)))
        x <- data.frame(ID = rownames(x) %||% seq_len(nrow(x)), x, check.names = FALSE)
      if (ncol(x)) out[[path]] <<- x
    } else if (is.list(x)) {
      for (i in seq_along(x)) collect(x[[i]], paste(path, names(x)[i] %||% i, sep = "/"))
    }
  }
  collect(result$tables, "tables")
  collect(result$matrices, "matrices")
  out
}

.pv_transfer_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(sidebar = bslib::sidebar(width = 360,
    shiny::selectInput(ns("run"), "Run", "current"),
    shiny::selectInput(ns("table"), "Source table", NULL),
    shiny::selectInput(ns("id"), "Protein / feature ID", NULL),
    shiny::selectizeInput(ns("values"), "Numeric columns to send", NULL, multiple = TRUE),
    shiny::helpText("Select rows to restrict the list. Empty selection uses every row."),
    shiny::actionButton(ns("save"), "Save candidates"),
    shiny::actionButton(ns("protein"), "Open first ID in Protein Workbench"),
    shiny::actionButton(ns("send"), "Use numeric selection in multi-omics"),
    shiny::downloadButton(ns("source_csv"), "Selected rows")),
    bslib::navset_card_tab(
      bslib::nav_panel("Source", DT::DTOutput(ns("source"))),
      bslib::nav_panel("Additional omics",
        shiny::selectInput(ns("type"), "Type", c("Transcriptomics","Metabolomics","Genomics","Epigenomics")),
        shiny::fileInput(ns("omics"), "Feature table (first column = ID)"),
        shiny::fileInput(ns("map"), "Optional 1:1 mapping (protein_id, omics_id)"),
        shiny::selectInput(ns("match"), "Alignment", c("Feature statistics", "Paired samples")),
        shiny::helpText("Paired samples require identical selected sample names. Check the direction of both statistics before combining contrasts."),
        shiny::actionButton(ns("join"), "Align, save and send to multi-omics"),
        shiny::actionButton(ns("co"), "Use source and uploaded enrichment tables in Co-enrichment"),
        shiny::verbatimTextOutput(ns("match_info")), DT::DTOutput(ns("matched")),
        shiny::downloadButton(ns("joined_csv"), "Aligned table")),
      bslib::nav_panel("Candidate pathway",
        shiny::fileInput(ns("reactions"), "Reaction table (pathway, protein_id, enzyme, reaction_id, substrate, product)"),
        shiny::selectInput(ns("path"), "Pathway", NULL),
        shiny::fileInput(ns("measured"), "Optional measurement table (unique product column)"),
        shiny::actionButton(ns("trace"), "Trace selected proteins and save"),
        shiny::h5("Enzymes and reactions"), DT::DTOutput(ns("enzymes")),
        shiny::h5("Products to measure"), shiny::helpText("Reaction membership alone does not imply a change in concentration or flux."),
        DT::DTOutput(ns("products")), shiny::downloadButton(ns("product_csv"), "Products"),
        shiny::downloadButton(ns("reaction_csv"), "Reactions"))))
}

.pv_transfer_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    d <- shiny::reactive(shiny::req(state$dataset))
    shiny::observeEvent(d(), {
      r <- protvis_result_registry(d())
      shiny::updateSelectInput(session, "run", choices = c("Active project" = "current",
        stats::setNames(r$run_id, paste(r$module, r$run_id))), selected = input$run %||% "current")
    })
    tables <- shiny::reactive(.pv_project_tables(d(), shiny::req(input$run), state$dep_results))
    shiny::observeEvent(tables(), shiny::updateSelectInput(session, "table",
      choices = names(tables()), selected = intersect(input$table, names(tables())) %||% names(tables())[1]))
    source <- shiny::reactive(shiny::req(tables()[[shiny::req(input$table)]]))
    shiny::observeEvent(source(), {
      x <- source()
      shiny::updateSelectInput(session, "id", choices = names(x))
      numeric <- names(x)[vapply(x, is.numeric, logical(1))]
      shiny::updateSelectizeInput(session, "values", choices = numeric,
        selected = if (input$table == "Abundance") numeric else character())
    })
    output$source <- DT::renderDT(source(), options = list(scrollX = TRUE))
    rows <- shiny::reactive({
      x <- source()
      x[input$source_rows_selected %||% seq_len(nrow(x)), , drop = FALSE]
    })
    ids <- function() .pv_ids(rows()[[shiny::req(input$id)]], "selected ID")
    values <- function() data.frame(ID = .pv_ids(ids(), "selected ID", TRUE),
      rows()[, shiny::req(input$values), drop = FALSE], check.names = FALSE)
    record <- function(module, result, params = list()) {
      .protvis_record_shared_run(state, module, method = "project_selection",
        parameters = c(list(source_run = input$run, table = input$table, id = input$id,
                            columns = input$values), params), tables = result,
        dependencies = if (input$run != "current") input$run else NULL)
      shiny::showNotification("Saved in the project run registry.")
    }
    shiny::observeEvent(input$save, .pv_try(record("candidate_proteins",
        list(candidates = rows(), ids = data.frame(protein_id = unique(ids()))))))
    shiny::observeEvent(input$protein, .pv_try({
      state$candidate_query <- ids()[1]
      bslib::nav_select("protvis_nav", "candidate_protein", session = session$rootScope())
    }))
    shiny::observeEvent(input$send, .pv_try({
      state$omics_matrix <- values()
      shiny::showNotification("Choose Use project selection in K-means, WGCNA or Nine Quadrant.")
    }))
    joined <- shiny::reactiveVal()
    shiny::observeEvent(input$join, .pv_try({
      a <- values()
      b <- .pv_read(shiny::req(input$omics))
      mapping <- .pv_read(input$map)
      if (input$match == "Paired samples") {
        if (!setequal(names(a)[-1], names(b)[-1])) stop("Sample names do not match.")
        b <- b[c(names(b)[1], names(a)[-1])]
      }
      z <- .pv_align(a, b, "ID", names(b)[1], mapping)
      record("omics_alignment", z, list(type = input$type, match = input$match,
        file = input$omics$name, md5 = unname(tools::md5sum(input$omics$datapath))))
      joined(z)
      state$omics_matrix <- z$matched
    }))
    shiny::observeEvent(input$co, .pv_try({
      state$co_tables <- list(.pv_read(shiny::req(input$omics)), rows())
      shiny::showNotification("Review column mappings in Co-enrichment.")
    }))
    output$match_info <- shiny::renderPrint(print(vapply(shiny::req(joined()), nrow, integer(1))))
    output$matched <- DT::renderDT(shiny::req(joined())$matched, options = list(scrollX = TRUE))
    reactions <- shiny::reactive(.pv_read(shiny::req(input$reactions)))
    shiny::observeEvent(reactions(), shiny::updateSelectInput(session, "path", choices = unique(reactions()$pathway)))
    pathway <- shiny::reactiveVal()
    shiny::observeEvent(input$trace, .pv_try({
      z <- .pv_pathway(reactions(), ids(), input$path, .pv_read(input$measured))
      record("candidate_pathway", z, list(pathway = input$path, file = input$reactions$name,
        md5 = unname(tools::md5sum(input$reactions$datapath))))
      pathway(z)
    }))
    output$enzymes <- DT::renderDT(shiny::req(pathway())$reactions, options = list(scrollX = TRUE))
    output$products <- DT::renderDT(shiny::req(pathway())$products)
    download <- function(name, f) shiny::downloadHandler(function() paste0(name, ".csv"),
      function(path) utils::write.csv(f(), path, row.names = FALSE))
    output$source_csv <- download("selection", rows)
    output$joined_csv <- download("aligned", function() shiny::req(joined())$matched)
    output$product_csv <- download("products", function() shiny::req(pathway())$products)
    output$reaction_csv <- download("reactions", function() shiny::req(pathway())$reactions)
    shiny::observeEvent(state$workdir, {
      joined(NULL)
      pathway(NULL)
      state$omics_matrix <- state$co_tables <- state$candidate_query <- NULL
    })
  })
}

.pv_selected_matrix <- function(state, min_columns = 2L) {
  x <- state$omics_matrix
  shiny::validate(shiny::need(!is.null(x), "Send a selection from Results & candidates first."))
  y <- x[, -1, drop = FALSE]
  shiny::validate(shiny::need(ncol(y) >= min_columns && all(vapply(y, is.numeric, logical(1))),
    "Select numeric columns in Results & candidates."))
  rownames(y) <- x[[1]]
  y
}
