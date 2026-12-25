.pv_pub_files <- c("Maxquant_Export.xlsx", "Enrichmentdb2.xlsx", "gsea_genesets_used.gmt")

.pv_study_paths <- function() {
  paths <- vapply(.pv_pub_files, function(name)
    ProtVisDatabase::protvis_database_path("extdata", "studies", "B73_Y12", name,
                                         must_work = FALSE), "", USE.NAMES = FALSE)
  if (!all(file.exists(paths))) stop("Install ProtVisDatabase 0.1.6 or later for the bundled study.")
  expected <- c("6c9f596c37b0ca1aaf9365707a250e62","990912ef1f09d90279e29b43dee0c288",
                "36edae900de0470bf0c864b5f2880abd")
  if (!identical(unname(tools::md5sum(paths)), expected))
    stop("Bundled B73/Y12 inputs differ from the study files. Reinstall ProtVisDatabase.")
  paths
}

.pv_pub_plots <- function(x, page) {
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  palette <- c("#326DA3", "#23866F", "#B65F37")
  if (page == "counts") {
    graphics::par(mar = c(4, 9, 2, 1))
    graphics::barplot(t(as.matrix(x$S9[,c("B73","Y12")])), beside = TRUE,
      horiz = TRUE, names.arg = x$S9$stage, las = 1, col = palette[1:2],
      border = NA, xlab = "Proteins", legend.text = c("B73", "Y12"),
      args.legend = list(x = "topright", bty = "n"), xlim = c(0, max(x$S9$B73,x$S9$Y12)*1.25))
  } else if (page == "pca") {
    graphics::par(mfrow = c(1,2), mar = c(4,4,3,1))
    for (tissue in names(x$PCA)) {
      obj <- x$PCA[[tissue]]
      v <- obj$scores
      meta <- x$samples[match(v$sample_id, x$samples$sample_id), ]
      labs <- sprintf("PC%d (%.1f%%)",1:2,100*obj$variance_explained[1:2,2])
      graphics::plot(v$PC1,v$PC2, pch = ifelse(meta$genotype=="B73",16,17),
        col = palette[match(meta$stage,unique(meta$stage))], main = tissue,
        xlab = labs[1], ylab = labs[2], ylim = range(v$PC2)+c(0,diff(range(v$PC2))*.4))
      graphics::legend("topright", c("B73","Y12",unique(meta$stage)), bty="n",
        pch=c(16,17,rep(15,length(unique(meta$stage)))), cex=.75,
        col=c("black","black",palette[seq_along(unique(meta$stage))]))
    }
  } else {
    graphics::par(mfrow = c(1,2), mar=c(4,4,3,1))
    for (v in x$GSEA) {
      graphics::matplot(v$curves, type="l", lty=1, col=palette, lwd=1.5,
        main=v$summary$stage[1], xlab="Rank by log2 fold change", ylab="Running ES",
        ylim=c(-.6,.6))
      graphics::abline(h=0,col="grey75")
      graphics::legend("topright", names(v$curves), col=palette, lty=1, bty="n", cex=.8)
    }
  }
}

.pv_pub_export <- function(x, file) {
  d <- tempfile("publication-")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  csv <- function(name, obj) {
    if (is.matrix(obj)) obj <- data.frame(ID=rownames(obj),obj,check.names=FALSE)
    utils::write.csv(obj,file.path(d,paste0(name,".csv")),row.names=FALSE)
  }
  for (key in c("samples","S4","S5","S6","S7","S9","ORA","significant")) csv(key,x[[key]])
  for (key in names(x$S8)) csv(paste0("S8_",key),x$S8[[key]])
  for (key in names(x$PCA)) csv(paste0("PCA_",key),x$PCA[[key]]$scores)
  for (key in names(x$GSEA)) csv(paste0("running_ES_",key),x$GSEA[[key]]$curves)
  csv("GSEA_summary",do.call(rbind,lapply(x$GSEA, "[[", "summary")))
  csv("GSEA_hits",do.call(rbind,lapply(x$GSEA, "[[", "hits")))
  saveRDS(x,file.path(d,"analysis.rds"))
  saveRDS(x$dataset,file.path(d,"ProtVis_dataset.rds"))
  writeLines(c("Historical B73/Y12 reconstruction. Fixed baseline contrasts are not measured ratios.",
               "B is native limma. B_fixed_prior uses the publication script prior variance 4 for S8 only.",
               "NES uses same-sign scores. P uses all draws (one-sided), R PCG64 seed 42 per test.",
               "Input MD5 order: MaxQuant, KEGG, membership.",utils::capture.output(print(x$provenance))),
             file.path(d,"README.txt"))
  grDevices::pdf(file.path(d,"Summary.pdf"), width=10,height=5)
  tryCatch(for (page in c("counts","pca","curves")) .pv_pub_plots(x,page),
           finally=grDevices::dev.off())
  zip::zipr(file,files=list.files(d,full.names=TRUE))
}

.pv_pub_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(style="max-width:1150px;margin:24px auto;padding:12px;",
    shiny::h2("B73 and Y12 seedling proteomes"),
    shiny::p("Run the five manuscript comparisons from 30 corrected reporter channels. Includes filtering, imputation, normalization, PCA, limma, KEGG and GSEA. Existing projects remain unchanged."),
    shiny::div(class="alert alert-warning",
      "Historical baseline = 1. Single-group contrasts are not measured abundance ratios. Genotype and labeling system are confounded. B_fixed_prior reconstructs the table separately from limma B. GSEA uses R PCG64 seed 42 and all draws for historical P. Selecting the tail from the observed sign can inflate false positives. Use for historical comparison only."),
    shiny::fluidRow(shiny::column(4,
      shiny::radioButtons(ns("source"),"Input",c("Bundled B73/Y12 data"="bundled",
          if (nzchar(Sys.getenv("PROTVIS_STUDY_DIR"))) c("Study folder"="study"),
          "Upload study files"="upload"), selected="bundled"),
      shiny::conditionalPanel("input.source == 'bundled'",ns=ns,
        shiny::helpText("ProtVisDatabase 0.1.6+ · MaxQuant reporters, KEGG background and GMT. No upload required.")),
      shiny::conditionalPanel("input.source == 'upload'",ns=ns,
        shiny::fileInput(ns("mq"),"MaxQuant export",accept=".xlsx"),
        shiny::fileInput(ns("bg"),"KEGG background",accept=".xlsx"),
        shiny::fileInput(ns("sets"),"Study gene sets (GMT)",accept=".gmt")),
      shiny::conditionalPanel("input.source == 'study'",ns=ns,
        shiny::helpText("Uses the three files in PROTVIS_STUDY_DIR.")),
      shiny::checkboxInput(ns("nulls"),"Compute NES and P (50,000 permutations)",TRUE),
      shiny::actionButton(ns("run"),"Run workflow",class="btn-primary"),
      shiny::textOutput(ns("status")),
      shiny::uiOutput(ns("save")),
      shiny::hr(),
      shiny::h4("Figure export"),
      shiny::helpText("Run the study for Figures 4, 5, S2 and S3. Optional study sheets add trait, pathway and metabolite plots, even without running the proteome workflow."),
      shiny::fileInput(ns("supplement"),"Supplemental tables (optional .xlsx)",accept=".xlsx"),
      shiny::checkboxInput(ns("embed"),"Include UMAP (4I)",TRUE),
      shiny::textOutput(ns("panel_status")),
      shiny::uiOutput(ns("panel_save"))),
      shiny::column(8,shiny::tableOutput(ns("counts")),
        shiny::radioButtons(ns("view"),NULL,c("Differential abundance"="counts","PCA"="pca",
          "Enrichment curves"="curves"),inline=TRUE),
        shiny::plotOutput(ns("plot"),height="360px"))),
    shiny::div(style="overflow:auto;",shiny::tableOutput(ns("scores"))))
}

.pv_pub_server <- function(id) {
  shiny::moduleServer(id,function(input,output,session) {
    result <- shiny::reactiveVal(NULL)
    status <- shiny::reactiveVal("Ready")
    shiny::observeEvent(list(input$source,input$mq,input$bg,input$sets,input$nulls),{
      result(NULL)
      status("Ready")
    },ignoreInit=TRUE,priority=10)
    shiny::observeEvent(input$run,{
      result(NULL)
      tryCatch({
        paths <- if (identical(input$source,"bundled")) {
          .pv_study_paths()
        } else if (identical(input$source,"study")) {
          root <- Sys.getenv("PROTVIS_STUDY_DIR")
          if (!nzchar(root)) stop("Study folder is not configured. Choose Upload files.")
          file.path(root,.pv_pub_files)
        } else c(input$mq$datapath,input$bg$datapath,input$sets$datapath)
        if(length(paths)!=3L || !all(file.exists(paths))) stop("Provide all three input files.")
        x <- shiny::withProgress(message="Reconstructing proteomes and pathways",value=.3,
          expr=protvis_reproduce(paths[1],paths[2],paths[3],if(isTRUE(input$nulls)) 50000L else 0L))
        result(x)
        status(sprintf("Completed. %s proteins, %s comparisons, %s enriched categories.",
                       nrow(x$S6),nrow(x$S9),nrow(x$significant)))
      },error=function(e) status(paste("Run failed.",conditionMessage(e))))
    })
    extra <- shiny::reactive({
      if (is.null(input$supplement)) return(NULL)
      tryCatch(.pf_sheets(input$supplement$datapath),error=function(e) e)
    })
    output$panel_status <- shiny::renderText({
      s <- extra()
      if (inherits(s,"error")) return(paste("Workbook:",conditionMessage(s)))
      panels <- c(if(!is.null(result())) "4, 5, S2, S3",intersect(c("S4","S5","S6"),names(s)),unique(s$stats$panel))
      if (length(panels)) paste("Available:",paste(panels,collapse=", ")) else "No data selected."
    })
    output$panel_save <- shiny::renderUI({
      shiny::req(!inherits(extra(),"error"),!is.null(result()) || !is.null(extra()))
      shiny::downloadButton(session$ns("figures"),"Download figures + data")
    })
    output$figures <- shiny::downloadHandler("ProtVis_Figures.zip",function(file) {
      s <- extra()
      shiny::req(!inherits(s,"error"),!is.null(result()) || !is.null(s))
      shiny::withProgress(message="Drawing panels and writing source tables",value=.3,
        expr=.pf_zip(result(),file,s,isTRUE(input$embed)))
    },contentType="application/zip")
    output$status <- shiny::renderText(status())
    output$counts <- shiny::renderTable({shiny::req(result());result()$S9},digits=0)
    output$scores <- shiny::renderTable({
      shiny::req(result())
      do.call(rbind,lapply(result()$GSEA,"[[","summary"))
    },digits=5)
    output$plot <- shiny::renderPlot({shiny::req(result());.pv_pub_plots(result(),input$view)})
    output$save <- shiny::renderUI({shiny::req(result())
      shiny::downloadButton(session$ns("download"),"Download results")})
    output$download <- shiny::downloadHandler("ProtVis_B73_Y12.zip",function(file){
      shiny::req(result())
      .pv_pub_export(result(),file)
    },contentType="application/zip")
    result
  })
}
