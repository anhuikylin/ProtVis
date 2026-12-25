#' Raw Data Upload and mzML Conversion Module UI
#' @description
#' Provides a user interface for uploading vendor LC-MS raw files (.raw, .d,
#' .wiff) or mzML spectra, inspecting detected raw-to-mzML converters
#' (ThermoRawFileParser / ProteoWizard msconvert), previewing reproducible
#' conversion commands, and running mzML conversion.
#' @param id A character string representing the Shiny module namespace ID.
#' @return A Shiny UI tag list containing upload, conversion controls, and metadata output.
#' @import shiny
#' @name Raw_ui
#' @export
Raw_ui <- function(id) {
  ns <- NS(id)
  shiny::tagList(
    protvis_data_input_style(),
    bslib::layout_sidebar(
      class = "pv-mq-shell",
      sidebar = bslib::sidebar(
        width = 340,
        shiny::div(
          class = "pv-sidebar-card",
          shiny::fileInput(
            ns("file"),
            "Upload raw or mzML file",
            multiple = FALSE,
            accept = c(".raw", ".wiff", ".mzML", ".mzXML")
          ),
          shiny::uiOutput(ns("converter_status")),
          shiny::selectInput(
            ns("converter"),
            "Raw-to-mzML converter",
            choices = c(
              "Auto-detect" = "auto",
              "ThermoRawFileParser (.raw)" = "ThermoRawFileParser",
              "ProteoWizard msconvert (.raw/.d/.wiff)" = "msconvert"
            ),
            selected = "auto"
          ),
          shiny::textInput(
            ns("executable"),
            "Converter executable (optional)",
            value = "",
            placeholder = "Leave blank to detect from PATH"
          ),
          shiny::textInput(
            ns("output_dir"),
            "Output directory for mzML",
            value = file.path(tempdir(), "protvis_mzml")
          ),
          shiny::actionButton(
            ns("preview_convert"),
            "Preview conversion command",
            icon = bsicons::bs_icon("terminal"),
            class = "btn btn-outline-primary w-100 mb-2"
          ),
          shiny::actionButton(
            ns("run_convert"),
            "Convert raw to mzML",
            icon = bsicons::bs_icon("arrow-repeat"),
            class = "btn btn-primary w-100 fw-bold"
          )
        )
      ),
      bslib::card(
        class = "pv-preview-card",
        bslib::card_header(
          class = "pv-card-header",
          shiny::div(
            shiny::tags$h4("Raw data & mzML conversion", class = "pv-card-title"),
            shiny::tags$p("Inspect uploaded spectrum metadata and convert vendor raw files to mzML.", class = "pv-card-subtitle")
          )
        ),
        bslib::card_body(
          shiny::verbatimTextOutput(ns("file_info")),
          shiny::tags$hr(),
          shiny::uiOutput(ns("conversion_banner")),
          shiny::verbatimTextOutput(ns("conversion_output"))
        )
      )
    )
  )
}

#' Raw Data Upload and mzML Conversion Module Server
#' @description
#' Handles raw file uploads, converter detection, dry-run command previews, and
#' raw-to-mzML conversion via \code{protvis_convert_raw_to_mzml()}. Returns a
#' reactive list containing the active file path and name.
#' @param id A character string representing the Shiny module namespace ID.
#' @return A reactive expression returning a list with \code{path}, \code{name},
#'   and optional \code{mzml_files}.
#' @import shiny
#' @importFrom tools file_ext
#' @name Raw_server
#' @export
Raw_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    conversion_rv <- shiny::reactiveVal(NULL)

    converter_info <- shiny::reactive({
      protvis_detect_raw_converter(executable = input$executable %||% "")
    })

    output$converter_status <- shiny::renderUI({
      info <- converter_info()
      if (isTRUE(info$available)) {
        shiny::div(
          class = "pv-status pv-status-ready",
          paste0("Converter detected: ", info$converter)
        )
      } else {
        shiny::div(
          class = "pv-status pv-status-empty",
          "No converter on PATH (command preview available; install ThermoRawFileParser or msconvert to execute)."
        )
      }
    })

    output$file_info <- shiny::renderPrint({
      shiny::req(input$file)
      base::cat("Raw data file uploaded:\n")
      base::cat("Name:", input$file$name, "\n")
      base::cat("Size:", base::format(input$file$size, units = "auto"), "\n")
      base::cat("Type:", tools::file_ext(input$file$name), "\n")
    })

    run_conversion <- function(dry_run) {
      if (is.null(input$file)) {
        conversion_rv(list(
          status = "warning",
          message = "Upload a vendor raw file (.raw, .d, or .wiff) first.",
          commands = character(),
          output_files = character()
        ))
        return(invisible(NULL))
      }
      ext <- tolower(tools::file_ext(input$file$name))
      if (ext %in% c("mzml", "mzxml")) {
        conversion_rv(list(
          status = "info",
          message = paste0(input$file$name, " is already an open MS spectrum format (.", ext, "); no conversion needed."),
          commands = character(),
          output_files = input$file$datapath
        ))
        return(invisible(NULL))
      }
      target_input <- if (isTRUE(dry_run)) input$file$name else input$file$datapath
      res <- tryCatch(
        protvis_convert_raw_to_mzml(
          input_files = target_input,
          output_dir = input$output_dir %||% file.path(tempdir(), "protvis_mzml"),
          converter = input$converter %||% "auto",
          executable = input$executable %||% "",
          dry_run = dry_run
        ),
        error = function(e) {
          list(
            status = "error",
            message = conditionMessage(e),
            commands = character(),
            output_files = character()
          )
        }
      )
      conversion_rv(res)
    }

    shiny::observeEvent(input$preview_convert, {
      run_conversion(dry_run = TRUE)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$run_convert, {
      run_conversion(dry_run = FALSE)
    }, ignoreInit = TRUE)

    output$conversion_banner <- shiny::renderUI({
      res <- conversion_rv()
      if (is.null(res)) return(NULL)
      alert_cls <- switch(
        res$status %||% "info",
        success = "alert-success",
        planned = "alert-info",
        info = "alert-info",
        warning = "alert-warning",
        "alert-danger"
      )
      shiny::div(class = paste("alert", alert_cls, "mb-2"), res$message)
    })

    output$conversion_output <- shiny::renderPrint({
      res <- conversion_rv()
      shiny::req(res)
      if (length(res$commands)) {
        base::cat("Reproducible conversion command(s):\n")
        base::cat(paste(res$commands, collapse = "\n"), "\n")
      }
      if (length(res$output_files)) {
        base::cat("\nExpected / generated mzML output(s):\n")
        base::cat(paste(res$output_files, collapse = "\n"), "\n")
      }
      if (length(res$logs) && any(nzchar(res$logs))) {
        base::cat("\nConverter log:\n")
        base::cat(paste(res$logs, collapse = "\n"), "\n")
      }
    })

    shiny::reactive({
      shiny::req(input$file)
      res <- conversion_rv()
      base::list(
        path = input$file$datapath,
        name = input$file$name,
        mzml_files = if (!is.null(res) && identical(res$status, "success")) res$output_files else character()
      )
    })
  })
}
