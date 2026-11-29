# Optional raw conversion adapters. Commands are passed as argv, never a shell.
.protvis_conversion_plan <- function(sample_info, directory, output_directory) {
  checked <- .protvis_validate_mzml_files(sample_info, directory)
  if (!checked$valid) stop(checked$message, call. = FALSE)
  paths <- checked$manifest$path
  if (any(!tolower(tools::file_ext(paths)) %in% c("raw", "d")))
    stop("Conversion accepts vendor .raw files or .d directories.", call. = FALSE)
  stems <- tools::file_path_sans_ext(basename(paths))
  if (anyDuplicated(tolower(stems))) stop("Output mzML names would collide.", call. = FALSE)
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(output_directory, winslash = "/", mustWork = TRUE)
  if (identical(out, normalizePath(directory, winslash = "/", mustWork = TRUE)))
    stop("Choose an output directory separate from the raw inputs.", call. = FALSE)
  data.frame(sample_id = checked$manifest$sample_id, input = paths,
             output = file.path(out, paste0(stems, ".mzML")),
             status = "pending", stringsAsFactors = FALSE)
}

.protvis_conversion_valid <- function(path) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0)
    return(FALSE)
  tryCatch({
    # SAX parsing avoids loading multi-gigabyte mzML binary arrays into memory.
    root <- NULL; spectra <- 0L; ms2 <- FALSE; in_spectrum <- FALSE
    XML::xmlEventParse(path, saxVersion = 2L, useTagName = FALSE,
      handlers = list(
        startElement = function(name, attrs, ...) {
          name <- sub("^.*:", "", name)
          if (is.null(root)) root <<- name
          if (name == "spectrum") { spectra <<- spectra + 1L; in_spectrum <<- TRUE }
          if (in_spectrum && name == "cvParam" &&
              identical(unname(attrs["accession"]), "MS:1000511") &&
              identical(unname(attrs["value"]), "2")) ms2 <<- TRUE
        },
        endElement = function(name, ...) {
          if (sub("^.*:", "", name) == "spectrum") in_spectrum <<- FALSE
        }
      ))
    root %in% c("mzML", "indexedmzML") && spectra > 0L && ms2
  }, error = function(e) FALSE)
}

.protvis_conversion_command <- function(path, output, backend, executable, picking,
                                        container_name) {
  picking <- match.arg(picking, c("vendor", "cwt", "no"))
  args <- c("--mzML", "--64", "--zlib", "--outfile", basename(output))
  if (picking != "no") args <- c(args, "--filter", paste("peakPicking", picking, "1-"))
  if (backend == "massconverter") {
    if (.Platform$OS.type == "windows") stop("Use native msconvert on Windows.")
    if (!requireNamespace("massconverter", quietly = TRUE))
      stop("Install optional package: remotes::install_github('tidymass/massconverter').")
    parameter <- massconverter::create_msconvert_parameter(
      output_format = "mzML", binary_encoding_precision = "64", zlib = TRUE,
      peak_picking_algorithm = picking, subset_polarity = "any",
      subset_mslevels = c(1, NA))
    image <- "chambm/pwiz-skyline-i-agree-to-the-vendor-licenses"
    # Keep upstream parameter creation and provenance, replacing its unsafe shell runner.
    list(command = unname(Sys.which("docker")), parameters = parameter,
         version = as.character(utils::packageVersion("massconverter")),
         args = c("run", "--rm", "--name", container_name, "-e", "WINEDEBUG=-all",
                  "-v", paste0(dirname(path), ":/data:ro"),
                  "-v", paste0(dirname(output), ":/outpath"), image,
                  "wine", "msconvert", paste0("/data/", basename(path)),
                  args, "-o", "/outpath"))
  } else {
    if (!file.exists(executable)) executable <- unname(Sys.which(executable))
    list(command = executable, parameters = list(peak_picking = picking),
         args = c(path, args, "-o", dirname(output)))
  }
}

raw_conversion_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::tags$hr(), shiny::tags$h5("RAW → mzML"),
    shiny::tags$p("Uses the selected LC-MS directory and sample table. Preserve all MS levels and polarities for Sage."),
    shiny::selectInput(ns("backend"), "Conversion backend",
      c("Native ProteoWizard" = "native", "massconverter / Docker (Linux/macOS)" = "massconverter")),
    shiny::textInput(ns("executable"), "Native msconvert executable", "msconvert"),
    shiny::textInput(ns("output"), "Output directory (absolute path)"),
    shiny::selectInput(ns("picking"), "Peak picking", c("vendor", "cwt", "no")),
    shiny::checkboxInput(ns("licenses"), "I accept the vendor licenses required by the Docker image", FALSE),
    shiny::actionButton(ns("start"), "Convert RAW files"),
    shiny::actionButton(ns("cancel"), "Cancel conversion"),
    shiny::actionButton(ns("use"), "Use completed mzML files for Sage"),
    shiny::verbatimTextOutput(ns("status")), shiny::tableOutput(ns("manifest")),
    shiny::verbatimTextOutput(ns("log"))
  )
}

raw_conversion_server <- function(id, shared_state) {
  shiny::moduleServer(id, function(input, output, session) {
    rv <- shiny::reactiveValues(plan = NULL, running = FALSE, message = "Ready", log = "")
    job <- NULL; current <- NULL; config <- NULL; container <- NULL
    persist <- function() {
      if (!is.null(config) && !is.null(rv$plan)) saveRDS(
        list(manifest = rv$plan, configuration = config, message = rv$message, updated = Sys.time()),
        file.path(config$output, "ProtVis_conversion.rds"))
    }
    stop_job <- function() {
      if (!is.null(container) && nzchar(Sys.which("docker"))) {
        try(processx::run("docker", c("rm", "-f", container),
                         timeout = 5000, error_on_status = FALSE), silent = TRUE)
      }
      if (!is.null(job)) try(job$kill_tree(), silent = TRUE)
      job <<- NULL; container <<- NULL
    }
    session$onSessionEnded(stop_job)
    shiny::observeEvent(input$start, {
      if (rv$running) return()
      tryCatch({
        for (pkg in c("processx", "XML")) if (!requireNamespace(pkg, quietly = TRUE))
          stop("Install optional package: ", pkg)
        if (input$backend == "massconverter" && !isTRUE(input$licenses))
          stop("Accept the Docker image vendor licenses before starting.")
        out <- trimws(input$output)
        if (!grepl("^(/|[A-Za-z]:[/\\\\])", out)) stop("Output directory must be an absolute path.")
        plan <- .protvis_conversion_plan(shared_state$raw_sample_info %||% shared_state$sample_info,
                                         shared_state$raw_directory, out)
        # Never silently reuse or overwrite outputs from a different conversion.
        if (any(file.exists(plan$output))) stop("Output files already exist. Choose a new output directory.")
        config <<- list(output = dirname(plan$output[[1L]]), backend = input$backend,
                        executable = input$executable, picking = input$picking,
                        sample_info = shared_state$raw_sample_info %||% shared_state$sample_info,
                        started = Sys.time(), protvis_version = tryCatch(as.character(utils::packageVersion("ProtVis")), error = function(e) "development"))
        current <<- NULL
        rv$plan <- plan; rv$log <- ""; rv$running <- TRUE; rv$message <- "Converting"; persist()
      }, error = function(e) { rv$message <- conditionMessage(e) })
    })
    shiny::observe({
      shiny::invalidateLater(500, session)
      if (!rv$running) return()
      tryCatch({
        if (!is.null(job)) {
          lines <- c(job$read_output_lines(), job$read_error_lines())
          if (length(lines)) cat(paste0(lines, "\n"), file = file.path(config$output, "conversion.log"), append = TRUE)
          rv$log <- paste(tail(c(strsplit(rv$log, "\n", fixed = TRUE)[[1L]], lines), 100L), collapse = "\n")
          if (job$is_alive()) return()
          ok <- identical(job$get_exit_status(), 0L) && .protvis_conversion_valid(rv$plan$output[current])
          rv$plan$status[current] <- if (ok) "completed" else "failed"
          job <<- NULL; container <<- NULL; persist()
        }
        pending <- which(rv$plan$status == "pending")
        if (!length(pending)) { rv$running <- FALSE; rv$message <- "Finished; review per-file status."; persist(); return() }
        current <<- pending[[1L]]
        container <<- if (config$backend == "massconverter") paste0("protvis-", Sys.getpid(), "-", basename(tempfile())) else NULL
        cmd <- .protvis_conversion_command(rv$plan$input[current], rv$plan$output[current],
          config$backend, config$executable, config$picking, container)
        if (!nzchar(cmd$command)) stop("Conversion executable not found. Install/start Docker or select msconvert.")
        saveRDS(cmd, file.path(config$output, paste0("conversion-", current, "-command.rds")))
        job <<- processx::process$new(cmd$command, cmd$args, stdout = "|", stderr = "|", cleanup_tree = TRUE)
        rv$plan$status[current] <- "running"; persist()
      }, error = function(e) {
        stop_job(); rv$running <- FALSE; rv$message <- conditionMessage(e)
        if (!is.null(current)) rv$plan$status[current] <- "failed"
        persist()
      })
    })
    shiny::observeEvent(input$cancel, {
      if (!rv$running) return()
      stop_job(); rv$running <- FALSE
      rv$plan$status[rv$plan$status %in% c("pending", "running")] <- "cancelled"
      rv$message <- "Cancelled. Partial outputs are not handed to Sage."; persist()
    })
    shiny::observeEvent(input$use, {
      tryCatch({
        if (rv$running || is.null(rv$plan) || !all(rv$plan$status == "completed"))
          stop("Complete every sample conversion before handing files to Sage.")
        if (!all(vapply(rv$plan$output, .protvis_conversion_valid, logical(1))))
          stop("Output validation failed; mzML must be readable and contain MS2 spectra.")
        info <- shared_state$raw_sample_info %||% shared_state$sample_info
        if (!identical(info, config$sample_info)) stop("Sample table changed; reload the original table.")
        ids <- rv$plan$sample_id
        # Reject stale mappings if the sample table changed during conversion.
        col <- which(tolower(names(info)) %in% c("sample_id", "sample", "sample.name"))[1L]
        if (is.na(col) || !identical(as.character(info[[col]]), ids)) stop("Sample table changed; reload the original table.")
        info$mzml_file <- basename(rv$plan$output)
        checked <- .protvis_validate_mzml_files(info, config$output)
        if (!checked$valid) stop(checked$message)
        shared_state$raw_sample_info <- info; shared_state$sample_info <- info
        shared_state$raw_directory <- config$output
        shared_state$raw_manifest <- checked$manifest; shared_state$raw_check <- checked
        shared_state$raw_conversion <- list(manifest = rv$plan, configuration = config)
        rv$message <- "mzML files registered. Initialize the Raw project, then run Search → Sage."
      }, error = function(e) { rv$message <- conditionMessage(e) })
    })
    output$status <- shiny::renderText(rv$message)
    output$manifest <- shiny::renderTable(rv$plan)
    output$log <- shiny::renderText(rv$log)
  })
}
