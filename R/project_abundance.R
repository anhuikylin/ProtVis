# One row per protein group. No replacement of missing intensities with zero.
.pv_groups <- function(info, fields) {
  if (!length(fields) || !all(fields %in% names(info))) stop("Choose grouping fields.")
  values <- lapply(info[fields], function(x) trimws(as.character(x)))
  if (any(vapply(values, function(x) anyNA(x) || any(!nzchar(x)), logical(1))))
    stop("Grouping fields contain missing labels.")
  labels <- do.call(paste, c(values, sep = " / "))
  split(seq_along(labels), factor(labels, levels = unique(labels)))
}

.pv_summary_input <- function(matrix, info) {
  x <- as.matrix(matrix)
  if (!is.numeric(x) || !nrow(x) || !ncol(x) || is.null(rownames(x)) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x)) ||
      is.null(colnames(x)) || anyDuplicated(info$sample_id) ||
      !setequal(colnames(x), info$sample_id)) stop("Unique aligned feature and sample IDs required.")
  info[match(colnames(x), info$sample_id), , drop = FALSE]
}

protvis_group_counts <- function(matrix, info, fields = "group", minimum = 1L,
                                 zero_missing = TRUE,
                                 statistic = c("minimum", "maximum", "mean", "median")) {
  statistic <- match.arg(statistic)
  if (statistic != "minimum") minimum <- 1L
  info <- .pv_summary_input(matrix, info)
  groups <- .pv_groups(info, fields)
  if (length(minimum) != 1 || !is.finite(minimum) || minimum < 1 ||
      minimum != floor(minimum) || any(lengths(groups) < minimum))
    stop("Minimum detections must be an integer within every group size.")
  ok <- is.finite(as.matrix(matrix))
  if (zero_missing) ok <- ok & as.matrix(matrix) != 0
  do.call(rbind, lapply(names(groups), function(g) {
    i <- groups[[g]]
    n <- colSums(ok[, i, drop = FALSE])
    count <- switch(statistic,
      minimum = sum(rowSums(ok[, i, drop = FALSE]) >= minimum),
      maximum = max(n), mean = mean(n), median = stats::median(n))
    data.frame(group = g, samples = length(i), statistic = statistic,
               minimum = if (statistic == "minimum") minimum else NA_integer_,
               proteins = count,
               peak_samples = paste(names(n)[n == max(n)], collapse = ";"),
               info[i[1], fields[fields != "group"], drop = FALSE],
               row.names = NULL, check.names = FALSE)
  }))
}

protvis_cumulative_abundance <- function(matrix, info, fields = "group",
                                          scale = c("linear", "log2"),
                                          aggregation = c("mean", "sum")) {
  info <- .pv_summary_input(matrix, info)
  groups <- .pv_groups(info, fields)
  x <- as.matrix(matrix)
  scale <- match.arg(scale)
  aggregation <- match.arg(aggregation)
  if (any(is.infinite(x))) stop("Remove infinite intensities.")
  if (scale == "log2") x <- 2^x
  if (any(x < 0, na.rm = TRUE) || any(is.infinite(x)))
    stop("Select linear or unshifted log2 intensities. Check the input range.")
  do.call(rbind, lapply(names(groups), function(g) {
    block <- x[, groups[[g]], drop = FALSE]
    a <- if (aggregation == "mean") rowMeans(block, na.rm = TRUE) else rowSums(block, na.rm = TRUE)
    i <- which(is.finite(a) & a > 0)
    i <- i[order(-a[i], rownames(x)[i])]
    total <- sum(a[i])
    if (!is.finite(total) || total <= 0) stop("No finite positive total for ", g)
    data.frame(group = g, rank = seq_along(i), protein_id = rownames(x)[i],
               observed = rowSums(is.finite(block))[i], abundance = a[i],
               fraction = a[i] / total, cumulative = cumsum(a[i]) / total,
               row.names = NULL)
  }))
}

.pv_abundance_plots <- function(counts, curves, label) {
  theme <- ggplot2::theme_classic(base_size = 8) +
    ggplot2::theme(legend.position = "bottom", text = ggplot2::element_text(colour = "black"))
  counts$group <- factor(counts$group, levels = rev(counts$group))
  list(counts = ggplot2::ggplot(counts, ggplot2::aes(x = proteins, y = group)) +
         ggplot2::geom_col(fill = "#78acbf", width = .75) +
         ggplot2::geom_text(ggplot2::aes(label = round(proteins, 1)), hjust = -.15, size = 2.6) +
         ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .2))) +
         ggplot2::labs(x = label, y = NULL) + theme,
       curves = ggplot2::ggplot(curves, ggplot2::aes(x = rank, y = cumulative,
                                                     colour = group, group = group)) +
         ggplot2::geom_line(linewidth = .5) +
         ggplot2::coord_cartesian(ylim = c(0, 1)) +
         ggplot2::labs(x = "Proteins ranked high to low", y = "Cumulative abundance",
                       colour = NULL) + theme)
}

# Digitized coordinates are reference data only. They contain no protein IDs.
.pv_read_curve_reference <- function(path) {
  a <- utils::read.csv(path, check.names=FALSE, stringsAsFactors=FALSE)
  required <- c("Curve_ID","Accession","Line_Style","Rank","Cumulative_Abundance")
  if (!all(required %in% names(a)) || !nrow(a) || anyDuplicated(names(a)))
    stop("Expected columns: ",paste(required,collapse=", "))
  a <- a[required]
  if (anyNA(a) || !is.numeric(a$Rank) || !is.numeric(a$Cumulative_Abundance) ||
      any(!is.finite(a$Rank) | a$Rank < 0 | a$Rank > 10000) ||
      any(!is.finite(a$Cumulative_Abundance) | a$Cumulative_Abundance < 0 |
          a$Cumulative_Abundance > 1) || !setequal(a$Accession,c("B73","Y12")) ||
      any(a$Line_Style != ifelse(a$Accession=="B73","solid","dashed")))
    stop("Check accession, line style, rank and cumulative fraction.")
  ids <- unique(a$Curve_ID)
  if (length(ids)!=30L || any(!nzchar(trimws(ids)))) stop("Expected 30 curve IDs.")
  parts <- split(a,factor(a$Curve_ID, levels=ids))
  good <- vapply(parts,function(p) length(unique(p$Accession))==1L && nrow(p)>1L &&
    all(diff(p$Rank)>0) && all(diff(p$Cumulative_Abundance)>=0),logical(1))
  if (!all(good) || sum(vapply(parts,function(p) p$Accession[1]=="B73",logical(1)))!=15)
    stop("Expected 15 monotone paths per accession, with increasing ranks.")
  coords <- lapply(parts,function(p) list(p$Accession[1],p$Rank,p$Cumulative_Abundance))
  first <- vapply(coords,function(p) which(vapply(coords,identical,logical(1),p))[1],integer(1))
  audit <- do.call(rbind,lapply(seq_along(parts),function(i) {
    p <- parts[[i]]
    y <- stats::approx(p$Rank,p$Cumulative_Abundance,xout=c(1000,2000))$y
    data.frame(Curve_ID=ids[i],Accession=p$Accession[1],First_matching_ID=ids[first[i]],
               Points=nrow(p),End_rank=max(p$Rank),Rank_1000=y[1],Rank_2000=y[2])
  }))
  list(data=data.frame(group=a$Accession,curve=a$Curve_ID,rank=a$Rank,
       cumulative=a$Cumulative_Abundance),audit=audit,distinct=length(unique(first)))
}

.pv_sample_curves <- function(curves,info) {
  curves$curve <- curves$group
  curves$group <- info$genotype[match(curves$curve,info$sample_id)]
  curves
}

.pv_abundance_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(sidebar = bslib::sidebar(width = 340,
    shiny::selectInput(ns("source"), "Measurement source", c("Active matrix", "Before imputation", "Inspected checkpoint")),
    shiny::helpText("Use a pre-imputation matrix. Centered or row-shifted values cannot recover abundance shares."),
    shiny::selectizeInput(ns("fields"), "Count by", NULL, multiple = TRUE),
    shiny::selectInput(ns("statistic"), "Count statistic", c("Detected in at least N replicates" = "minimum",
      "Maximum sample count" = "maximum", "Mean sample count" = "mean", "Median sample count" = "median")),
    shiny::numericInput(ns("minimum"), "Minimum detected replicates", 1, min = 1, step = 1),
    shiny::checkboxInput(ns("zeros"), "Treat zero as missing", TRUE),
    shiny::checkboxInput(ns("identified"), "Input represents identification evidence", FALSE),
    shiny::selectizeInput(ns("pool"), "Rank by", NULL, multiple = TRUE),
    shiny::selectInput(ns("scale"), "Intensity scale", c("Counts only" = "counts", "Linear" = "linear",
                                                        "Unshifted log2" = "log2")),
    shiny::selectInput(ns("agg"), "Across samples", c("Observed mean" = "mean", "Sum" = "sum")),
    shiny::actionButton(ns("run"), "Calculate · active runs saved", class = "btn-primary")),
    shiny::textOutput(ns("origin")),
    bslib::navset_card_tab(
      bslib::nav_panel("Protein counts",
        shiny::plotOutput(ns("counts"),height="420px"),
        shiny::downloadButton(ns("counts_csv"), "Count table"),
        shiny::downloadButton(ns("samples_csv"), "Per-sample counts"),
        shiny::downloadButton(ns("count_pdf"), "Download PDF")),
      bslib::nav_panel("Cumulative abundance",
        shiny::textOutput(ns("curve_note")),
        shiny::plotOutput(ns("curves"),height="420px"),
        shiny::tableOutput(ns("shares")),
        shiny::downloadButton(ns("curves_csv"), "Ranked proteins"),
        shiny::downloadButton(ns("curve_pdf"), "Calculated PDF"),
        shiny::tags$details(
          shiny::tags$summary("Figure 4D reference · PDF coordinates"),
          shiny::fileInput(ns("reference"),"Import extracted curve CSV",accept=".csv"),
          shiny::textOutput(ns("reference_note")),
          shiny::conditionalPanel("output.reference_note",ns=ns,
            shiny::plotOutput(ns("reference_plot"),height="420px"),
            shiny::downloadButton(ns("reference_pdf"),"Reference PDF"),
            shiny::downloadButton(ns("reference_audit"),"Path audit"))))),
    shiny::downloadButton(ns("pdf"), "Export plots (PDF)"))
}

.pv_abundance_server <- function(id, state, inspected) {
  shiny::moduleServer(id, function(input, output, session) {
    source_data <- shiny::reactive({
      if (identical(input$source, "Inspected checkpoint")) shiny::req(inspected())
      else if (identical(input$source,"Before imputation")) {
        d <- shiny::req(state$dataset)
        a <- d$analysis_results$noise_correction
        if (!is.null(a$corrected)) d <- .pv_set_matrix(d,a$corrected)
        else if (!is.null(a$result_table)) {
          vals <- a$result_table
          names(vals)[1] <- "ID"
          d <- .protvis_update_expression(d,vals)
        } else shiny::validate(shiny::need(FALSE,"Run within-group processing first."))
        d
      } else shiny::req(state$dataset)
    })
    shiny::observeEvent(state$dataset$analysis_results$noise_correction$corrected,{
      shiny::updateSelectInput(session,"source",selected="Before imputation")
      shiny::updateSelectInput(session,"scale",selected="linear")
      if (.pv_example(state$dataset)) {
        shiny::updateCheckboxInput(session,"identified",value=TRUE)
        shiny::updateCheckboxInput(session,"zeros",value=FALSE)
        shiny::updateSelectizeInput(session,"fields",selected="group")
        shiny::updateSelectizeInput(session,"pool",selected="genotype")
      }
    })
    shiny::observeEvent(source_data()$sample_info, {
      fields <- names(source_data()$sample_info)
      for (key in c("fields", "pool")) {
        selected <- intersect(shiny::isolate(input[[key]]), fields)
        if (!length(selected)) selected <- if (key == "pool") {
          candidates <- intersect(c("genotype", "accession", "condition"), fields)
          info <- source_data()$sample_info
          choices <- candidates[vapply(info[candidates], function(v) !anyNA(v) && length(unique(v)) > 1, logical(1))]
          if (length(choices)) choices[1] else "group"
        } else "group"
        shiny::updateSelectizeInput(session, key, choices = fields, selected = selected)
      }
    })
    result <- shiny::reactiveVal()
    # Recording a run changes metadata, but must not erase the plot just computed.
    inputs <- shiny::reactive({
      d <- source_data()
      list(state$workdir, input$source, d$metadata$project_key, d$expression_data, d$sample_info)
    })
    shiny::observeEvent(inputs(), {
      if (!identical(inputs(), result()$inputs)) result(NULL)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$scale, {
      if (identical(input$scale, "log2")) shiny::updateCheckboxInput(session, "zeros", value = FALSE)
    })
    shiny::observeEvent(input$run, .pv_try({
      result(NULL)
      d <- source_data()
      if (!nzchar(input$scale)) stop("Specify the original intensity scale.")
      x <- as.matrix(d$expression_data)
      info <- d$sample_info
      statistic <- input$statistic %||% "minimum"
      counts <- protvis_group_counts(x, info, input$fields, input$minimum, input$zeros, statistic)
      samples <- protvis_group_counts(x, info, "sample_id", 1L, input$zeros)
      samples <- data.frame(info, proteins = samples$proteins[match(info$sample_id, samples$group)])
      if (input$zeros) x[x == 0 & is.finite(x)] <- NA_real_
      curves <- if (input$scale == "counts") NULL else
        protvis_cumulative_abundance(x, info, input$pool, input$scale, input$agg)
      label <- if (input$identified) "Identified proteins" else "Quantified proteins"
      params <- shiny::reactiveValuesToList(input)[c("source","fields","minimum","zeros","identified","pool","scale","agg")]
      params$statistic <- statistic
      params$stage <- d$checkpoint_info$stage %||% d$process_info$active_stage
      params$object <- protvis_dataset_name(d)
      params$checkpoint <- d$checkpoint_info$latest_path
      example <- .pv_example(d) && identical(input$source,"Before imputation")
      panel <- if (example && identical(input$fields,"group") && isTRUE(input$identified) &&
                   statistic=="minimum" && input$minimum==1) .pf_count_data(counts)
      per_sample <- example && !is.null(curves) && identical(input$pool,"sample_id")
      paired <- per_sample || (example && !is.null(curves) && identical(input$pool,"genotype"))
      display <- if (per_sample) .pv_sample_curves(curves,info) else curves
      plots <- .pv_abundance_plots(counts, curves, label)
      if (is.null(curves)) plots$curves <- NULL
      if (identical(input$source, "Active matrix")) {
        .protvis_record_shared_run(state, "protein_abundance_summary", "group_counts_and_rank",
          parameters = params, tables = Filter(Negate(is.null),
            list(counts = counts, curves = curves, samples = samples)))
      }
      result(list(samples = samples, counts = counts, curves = curves, plots = plots,
        panel = panel, paired = paired, display = display, inputs = inputs(),
        origin = paste(params$source, params$object, params$stage, label, statistic, input$scale, input$agg,
          if (input$source != "Active matrix") "Read-only preview" else "Saved run", sep = " · ")))
    }))
    output$origin <- shiny::renderText(shiny::req(result())$origin)
    for (name in c("counts", "curves")) local({
      key <- name
      output[[key]] <- shiny::renderPlot({
        z <- shiny::req(result())
        if (key=="counts" && !is.null(z$panel)) .pf_count_panel(z$panel)
        else if (key=="curves" && z$paired) .pf_curve_panel(z$display)
        else print(shiny::req(z$plots[[key]]))
      })
      output[[paste0(key, "_csv")]] <- shiny::downloadHandler(
        function() paste0(key, ".csv"), function(file) utils::write.csv(shiny::req(result())[[key]], file, row.names = FALSE))
    })
    output$curve_note <- shiny::renderText({
      z <- shiny::req(result())
      if (is.null(z$curves)) "Choose Linear or Unshifted log2 and calculate again."
      else if (z$paired) "Calculated from reporter intensities. Use Rank by = sample_id for individual curves or genotype for pooled curves. Neither reproduces the historical PDF paths."
    })
    output$shares <- shiny::renderTable({
      curves <- shiny::req(result()$curves)
      do.call(rbind,lapply(split(curves,curves$group),function(z) {
        ranks <- vapply(c(.5,.8,.9),function(cut) z$rank[which(z$cumulative >= cut)[1]],numeric(1))
        data.frame(Group=z$group[1], Proteins_50=ranks[1], Proteins_80=ranks[2], Proteins_90=ranks[3])
      }))
    },digits=0)
    reference <- shiny::reactive({
      upload <- shiny::req(input$reference)
      tryCatch(.pv_read_curve_reference(upload$datapath),
               error=function(e) shiny::validate(shiny::need(FALSE,conditionMessage(e))))
    })
    output$reference_note <- shiny::renderText({
      a <- reference()
      sprintf("PDF coordinates only. %d paths, %d distinct coordinate sequences. No sample or protein IDs. Excluded from analysis and ranked tables.",
              nrow(a$audit),a$distinct)
    })
    output$reference_plot <- shiny::renderPlot(.pf_curve_panel(reference()$data,reference=TRUE))
    output$reference_pdf <- shiny::downloadHandler(function() "Fig4D_reference.pdf",
      function(file) .pf_curve_pdf(file,reference()$data,reference=TRUE))
    output$reference_audit <- shiny::downloadHandler(function() "Fig4D_path_audit.csv",
      function(file) utils::write.csv(reference()$audit,file,row.names=FALSE))
    output$curve_pdf <- shiny::downloadHandler(function() "cumulative_abundance.pdf",function(file) {
      z <- shiny::req(result())
      shiny::req(z$curves)
      if (z$paired) return(.pf_curve_pdf(file,z$display))
      ggplot2::ggsave(file,z$plots$curves,device="pdf",width=160,height=95,units="mm")
    })
    output$count_pdf <- shiny::downloadHandler(function() "protein_counts.pdf",function(file) {
      z <- shiny::req(result())
      if (!is.null(z$panel)) return(.pf_abundance_pdf(file,z$panel))
      ggplot2::ggsave(file,z$plots$counts,device="pdf",width=160,height=95,units="mm")
    })
    output$samples_csv <- shiny::downloadHandler(function() "sample_counts.csv", function(file)
      utils::write.csv(shiny::req(result())$samples, file, row.names = FALSE))
    output$pdf <- shiny::downloadHandler(function() "protein_abundance.pdf", function(file) {
      z <- shiny::req(result())
      if (!is.null(z$panel) && (z$paired || is.null(z$curves)))
        return(.pf_abundance_pdf(file,z$panel,z$display))
      plots <- z$plots
      if (capabilities("cairo")) grDevices::cairo_pdf(file, width = 160/25.4, height = 85/25.4)
      else grDevices::pdf(file, width = 160/25.4, height = 85/25.4, useDingbats = FALSE)
      on.exit(grDevices::dev.off())
      grid::grid.newpage()
      if (length(plots) == 1L) print(plots$counts) else for (i in 1:2) print(plots[[i]], vp = grid::viewport(x = (2*i-1)/4, width = .49))
    })
  })
}
