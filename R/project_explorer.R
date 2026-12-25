.pv_explorer_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(sidebar = bslib::sidebar(width = 355,
    shiny::h4("Inspect · read only"),
    shiny::selectInput(ns("snapshot"), "Saved stage", NULL),
    shiny::actionButton(ns("refresh"), "Refresh"),
    shiny::actionButton(ns("inspect"), "Inspect"),
    shiny::actionButton(ns("clear"), "View active"),
    shiny::downloadButton(ns("export"), "Download dataset (.rds)"),
    shiny::downloadButton(ns("portable"), "Project with stage history (.rds)"),
    shiny::downloadButton(ns("csv"), "Download table"),
    shiny::hr(), shiny::h4("Resume or revise"),
    shiny::helpText("Use the inspected state or active data. Execution starts in a new directory. Open a saved RDS in Project init → Save and restore."),
    shiny::selectInput(ns("stage"), "Analysis step", protvis_stage_order()),
    shiny::textAreaInput(ns("params"), "Node settings (JSON)", "{}", rows = 5),
    shiny::verbatimTextOutput(ns("plan")),
    shiny::actionButton(ns("resume"), "Resume"),
    shiny::actionButton(ns("revise"), "Revise completed steps"),
    shiny::actionButton(ns("activate"), "Activate inspected version")),
    shiny::h4(shiny::textOutput(ns("label"))),
    shiny::selectInput(ns("view"), "Dataset section", c("Samples", "Features", "Abundance",
      "Annotations", "Results", "History", "Workflow", "Compare with active")),
    shiny::uiOutput(ns("annotation")),
    DT::DTOutput(ns("preview")),
    shiny::h5("Settings and history"),
    shiny::verbatimTextOutput(ns("settings")))
}

.pv_explorer_server <- function(id, state, inspected) {
  shiny::moduleServer(id, function(input, output, session) {
    current <- shiny::reactive(shiny::req(state$dataset))
    directory <- shiny::reactive(state$workdir %||% current()$checkpoint_info$directory %||% getwd())
    selected <- shiny::reactive(inspected() %||% current())
    shiny::observeEvent(list(input$refresh, state$workdir, state$dataset$checkpoint_info$latest_path), {
      dir <- directory()
      files <- unique(c(unlist(state$dataset$checkpoint_info$lineage),
                        .protvis_checkpoint_files(dir)))
      files <- files[file.exists(files)]
      files <- files[order(file.info(files)$mtime, decreasing = TRUE)]
      shiny::updateSelectInput(session, "snapshot", choices = stats::setNames(files, basename(files)))
    })
    shiny::observeEvent(state$workdir, inspected(NULL), ignoreNULL = FALSE)
    shiny::observeEvent(input$inspect, .pv_try({
      path <- shiny::req(input$snapshot)
      if (!path %in% c(unlist(state$dataset$checkpoint_info$lineage), .protvis_checkpoint_files(directory())))
        stop("Select a project checkpoint.")
      inspected(restore_protvis_checkpoint(path))
    }))
    shiny::observeEvent(input$clear, inspected(NULL))
    shiny::observeEvent(list(input$stage, selected()), {
      settings <- .pv_saved_params(selected())[[shiny::req(input$stage)]]
      shiny::updateTextAreaInput(session, "params", value = if (length(settings))
        as.character(jsonlite::toJSON(settings, auto_unbox = TRUE, pretty = TRUE, digits = NA)) else "{}")
    })
    output$plan <- shiny::renderText({
      done <- protvis_workflow_status(selected())
      paste("Affected completed nodes:", paste(intersect(.pv_affected(shiny::req(input$stage)),
        done$stage[done$status == "complete"]), collapse = ", "))
    })
    output$label <- shiny::renderText(paste(if (is.null(inspected())) "Active" else "Read only",
        protvis_dataset_name(selected()), selected()$checkpoint_info$stage, sep = " · "))
    output$annotation <- shiny::renderUI({
      if (input$view == "Annotations") shiny::selectInput(session$ns("anno"), "Annotation", names(selected()$annotation))
    })
    display <- shiny::reactive({
      d <- selected()
      switch(input$view, Samples = d$sample_info, Features = d$variable_info,
        Abundance = protvis_expression_matrix(d),
        Annotations = d$annotation[[shiny::req(input$anno)]] %||% data.frame(),
        Results = protvis_result_registry(d), History = protvis_history(d),
        Workflow = protvis_workflow_status(d),
        "Compare with active" = .pv_compare(d, current()))
    })
    output$preview <- DT::renderDT(display(), options = list(scrollX = TRUE, pageLength = 12))
    output$settings <- shiny::renderPrint(str(selected()$process_info$parameters, max.level = 3))
    output$csv <- shiny::downloadHandler(function() "dataset_section.csv", function(file)
      utils::write.csv(display(), file, row.names = FALSE))
    output$export <- shiny::downloadHandler(function() "ProtVis_dataset.rds", function(file)
      saveRDS(selected(), file))
    output$portable <- shiny::downloadHandler(function() "ProtVis_project.rds", function(file)
      saveRDS(.pv_portable(selected()), file))
    switch_to <- function(value) {
      validate_protvis_dataset(value)
      if (!is.null(state$dataset)) save_protvis_checkpoint(current(), directory(), "before_switch")
      state$workdir <- value$checkpoint_info$directory
      state$dep_results <- list()
      inspected(NULL)
      .protvis_ui_sync_state(value, state)
      shiny::showNotification(paste("Active project:", state$workdir))
    }
    shiny::observeEvent(input$activate, .pv_try({
      d <- shiny::req(inspected())
      switch_to(.pv_snapshot(d, tempfile("active-", tmpdir = directory()), "activated"))
    }))
    shiny::observeEvent(input$resume, .pv_try({
      d <- selected()
      dir <- protvis_output_directory(tempfile("resume-", tmpdir = directory()))
      d <- .pv_snapshot(d, dir, "resume_input")
      switch_to(resume_protvis_pipeline(d, params = .pv_saved_params(d),
        checkpoint_dir = dir, stop_on_error = TRUE))
    }))
    shiny::observeEvent(input$revise, .pv_try({
      params <- jsonlite::fromJSON(input$params)
      if (!is.list(params) || (length(params) && is.null(names(params)))) stop("Use a JSON object.")
      switch_to(.pv_revise(selected(), input$stage, params, directory(), stop_on_error = TRUE))
    }))
  })
}
