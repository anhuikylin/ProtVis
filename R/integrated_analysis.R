# The bundled input is an ordinary dataset. Stage results live on their own
# nodes so that upstream edits invalidate dependent results.
.pv_examples <- function() {
  a <- protvis_builtin_datasets()
  row <- a[1,,drop=FALSE]
  row$file <- "Maxquant_Export.xlsx"
  row$path <- "studies/B73_Y12/Maxquant_Export.xlsx"
  row$description <- "Maize seedling TMT reporters, five matched comparisons. Historical missing-value baseline 1 and all-draw nominal P are for reproduction only."
  row$reference <- "https://github.com/anhuikylin/ProtVisDatabase/tree/main/inst/extdata/studies/B73_Y12"
  rbind(row,a)
}

.pv_reporters <- function() {
  paths <- .pv_study_paths()
  raw <- .pv_read_reporters(paths)
  parsed <- .protvis_parse_maxquant(raw,protvis_preprocessing_defaults("MaxQuant")$filtering$flags)
  .pv_reporter_dataset(parsed,nrow(raw),unname(tools::md5sum(paths)))
}

.pv_read_reporters <- function(paths) {
  as.data.frame(readxl::read_excel(paths[1],guess_max=13000))
}

.pv_reporter_dataset <- function(parsed,rows,inputs) {
  design <- .pv_pub_design()
  design$tissue <- sub("_.*","",design$stage)
  df <- parsed$expression[,c("ID",design$channel)]
  names(df)[-1] <- design$sample_id
  create_protvis_dataset(df,sample_info=design,metadata=list(source="MaxQuant",
    expression_scale="linear",input_rows=rows,removed=parsed$removed_by_flag,
    reporter_example=TRUE,inputs=inputs))
}

.pv_example <- function(d) isTRUE(d$metadata$reporter_example)

.pv_defaults <- function(d,stage,p) {
  if (!.pv_example(d)) return(p)
  defaults <- switch(stage,
    noise_correction=list(method="replicate_correction"),
    transformation=list(method="maxquant_log2",multiplier=1e7),
    imputation=list(method="knn",seed=12345L),
    normalization=list(method="median_shift_baseline"),
    dimensionality_reduction=list(split="tissue",umap=TRUE),
    differential_analysis=list(method="archived_limma",fdr=.05,logfc=1),
    enrichment=list(permutations=50000L),list())
  utils::modifyList(defaults,p)
}

.pv_set_matrix <- function(d,m) {
  .protvis_update_expression(d,data.frame(ID=rownames(m),m,check.names=FALSE))
}

.pv_reporter_imputation <- function(full) {
  keep <- !startsWith(rownames(full), "REV__")
  m <- full[keep, , drop = FALSE]
  list(matrix = round(m, 4),
       details = list(correlation = stats::cor(m), excluded = rownames(full)[!keep]))
}

.pv_reporter_normalize <- function(m, r) {
  raw <- r$noise_correction$corrected
  if (is.null(r$imputation$correlation) || is.null(raw) ||
      !identical(dimnames(m), dimnames(raw))) stop("Run correction and imputation first.")
  y <- sweep(m, 2, apply(m, 2, stats::median))
  y <- y + abs(apply(y, 1, min)) + 5
  y[is.na(raw)] <- 1
  round(y * 1e4) / 1e4
}

.pv_stage <- function(d,stage,p) {
  example <- .pv_example(d)
  info <- d$sample_info
  m <- as.matrix(d$expression_data)
  r <- d$analysis_results
  if (stage=="noise_correction" && example) {
    if (!identical(colnames(m),.pv_pub_design()$sample_id))
      stop("Reporter metadata changed. Reimport before using matched contrasts.")
    df <- correct_values(data.frame(ID=rownames(m),m,check.names=FALSE))
    m <- as.matrix(df[,-1])
    rownames(m) <- df$ID
    m <- m[rowSums(!is.na(m))>0,,drop=FALSE]
    m <- m[order(rownames(m),method="radix"),,drop=FALSE]
    d <- .pv_set_matrix(d,m)
    d$analysis_results[[stage]] <- list(corrected=m[!startsWith(rownames(m),"REV__"),,drop=FALSE]*1e7)
    return(d)
  }
  if (stage=="transformation" && example) {
    if (is.null(r$noise_correction$corrected)) stop("Run Noise correction before transformation.")
    d <- .protvis_transformation(d,p)
    d$metadata$expression_scale <- "log2"
    d$analysis_results[[stage]] <- list(observed=as.matrix(d$expression_data))
    return(d)
  }
  if (stage=="imputation" && example) {
    if (is.null(r$transformation$observed)) stop("Run log2 transformation before imputation.")
    d <- .protvis_imputation(d,p)
    imputed <- .pv_reporter_imputation(as.matrix(d$expression_data))
    d <- .pv_set_matrix(d, imputed$matrix)
    d$analysis_results[[stage]] <- imputed$details
    return(d)
  }
  if (stage=="normalization" && identical(p$method,"median_shift_baseline")) {
    return(.protvis_replace_expression(d, .pv_reporter_normalize(m, r)))
  }
  if (stage=="dimensionality_reduction") {
    if (!is.null(rownames(m)) && any(startsWith(rownames(m), "REV__"))) {
      keep <- !startsWith(rownames(m), "REV__")
      m <- m[keep, , drop = FALSE]
      d$expression_data <- d$expression_data[keep, , drop = FALSE]
      d$variable_info <- d$variable_info[keep, , drop = FALSE]
    }
    d <- .protvis_dimensionality_reduction(d,p)
    z <- d$analysis_results[[stage]]
    if (!is.null(p$split) && nzchar(p$split)) {
      if (!p$split %in% names(info)) stop("Unknown PCA grouping field.")
      groups <- split(info$sample_id,info[[p$split]])
      z$subsets <- lapply(groups,function(ids) {
        .protvis_dimensionality_reduction(list(expression_data=m[,ids,drop=FALSE],
          sample_info=info),list())$analysis_results$dimensionality_reduction
      })
    }
    if (nrow(m)>1L && ncol(m)>1L) z$correlation <- r$imputation$correlation %||% suppressWarnings(stats::cor(m,use="pairwise.complete.obs"))
    if (isTRUE(p$umap)) {
      z$embedding <- tryCatch({
        if (example) .pf_embed(list(S4=r$noise_correction$corrected)) else {
          if (ncol(m)<4L) stop("UMAP requires at least four samples.")
          cfg <- umap::umap.defaults
          cfg$n_neighbors <- min(15L,ncol(m)-1L)
          cfg$random_state <- 10086L
          u <- umap::umap(t(.protvis_matrix_with_medians(m)),config=cfg)$layout
          data.frame(sample_id=colnames(m),UMAP1=u[,1],UMAP2=u[,2])
        }
      },error=function(e) list(error=conditionMessage(e)))
    }
    d$analysis_results[[stage]] <- z
    return(d)
  }
  if (stage=="differential_analysis" && (p$method %||% "") %in% c("archived_limma","limma")) {
    .protvis_require_log2_scale(d)
    legacy <- identical(p$method,"archived_limma") && example
    if (legacy) {
      if (is.null(r$normalization$result_table)) stop("Run normalization first.")
      contrasts <- stats::setNames(lapply(unique(info$stage),function(s) paste(c("B73","Y12"),s,sep="_")),unique(info$stage))
    } else {
      contrasts <- p$contrasts %||% list(contrast=c(p$group1,p$group2))
    }
    fits <- counts <- samples <- list()
    for (key in names(contrasts)) {
      pair <- contrasts[[key]]
      if (length(unique(pair))!=2L || !all(pair %in% info$group)) stop("Select two different sample groups.")
      a <- info$sample_id[info$group==pair[1]]
      b <- info$sample_id[info$group==pair[2]]
      if (min(length(a),length(b))<2L) stop("limma needs replicated groups.")
      if (legacy) {
        pre <- r$transformation$observed[rownames(m),,drop=FALSE]
        ids <- .protvis_dep_shared_ids(pre,a,b,mode="archived_any_detected")
        fit <- .protvis_dep_run_limma_archived(m[ids,,drop=FALSE],a,b,"B73","Y12",publication_prior=TRUE)
        fit$B73_retained <- is.finite(pre[fit$ID,a[1]])
        fit$Y12_retained <- is.finite(pre[fit$ID,b[1]])
      } else fit <- .protvis_dep_run_limma_recommended(m,a,b,pair[1],pair[2])
      fit <- .protvis_dep_classify(fit,logfc=p$logfc %||% 1,cutoff=p$fdr %||% .05,p_metric="adj.P.Val")
      fits[[key]] <- fit
      samples[[key]] <- c(a,b)
      up <- sum(fit$regulation=="Upregulated",na.rm=TRUE)
      down <- sum(fit$regulation=="Downregulated",na.rm=TRUE)
      counts[[key]] <- data.frame(stage=key,tested=nrow(fit),up,down,total=up+down)
    }
    counts <- do.call(rbind,counts)
    if (legacy) names(counts)[3:4] <- c("B73","Y12")
    table <- do.call(rbind,lapply(names(fits),function(k) data.frame(contrast=k,fits[[k]])))
    table$protein_id <- table$ID
    table$log2FC <- table$logFC
    table$adj_p_value <- table$adj.P.Val
    table$significant <- table$regulation %in% c("Upregulated","Downregulated")
    d$analysis_results[[stage]] <- list(status="success",table=table,fits=fits,counts=counts,
      samples=samples,contrasts=contrasts,legacy=legacy)
    return(d)
  }
  if (stage %in% c("enrichment", "gsea") && (example || !is.null(p$sets) || !is.null(p$background) || !is.null(tryCatch(.pv_study_paths(), error = function(e) NULL)))) {
    return(.pv_enrich_active(d,p))
  }
  .protvis_base_stage(d,stage,p)
}

.pv_read_gmt <- function(path) {
  lines <- readLines(path,warn=FALSE)
  fields <- strsplit(lines[nzchar(lines)],"\t",fixed=TRUE)
  if (!length(fields) || any(lengths(fields)<3L)) stop("Use a tab-delimited GMT with term, description and IDs.")
  sets <- unique(do.call(rbind,lapply(fields,function(x)
    data.frame(term=trimws(x[1]),protein=trimws(x[-(1:2)])))))
  if (any(!nzchar(sets$term)) || any(!nzchar(sets$protein))) stop("Empty term or feature ID.")
  sets
}

.pv_enrich_active <- function(d,p) {
  dep <- d$analysis_results$differential_analysis
  if (is.null(dep$table)) stop("Run differential analysis before enrichment.")
  m <- as.matrix(d$expression_data)
  bundled <- .pv_example(d)
  legacy <- isTRUE(dep$legacy) && is.null(p$sets)
  sets <- p$sets
  bg <- p$background
  previous <- d$analysis_results$enrichment
  only_ora <- identical(p$branch,"enrichment")
  only_gsea <- identical(p$branch,"gsea")
  paths <- tryCatch(.pv_study_paths(), error = function(e) NULL); if (!is.null(paths)) {
    
    if (!only_gsea && is.null(bg)) bg <- .pv_pub_background(paths[2])
    if (!only_ora && is.null(sets)) sets <- .pv_pub_sets(paths[3])
  }
  draws <- as.integer(p$permutations %||% 1000L)
  if (!is.finite(draws) || draws<0L || draws>50000L) stop("Choose 0 to 50000 permutations.")
  fits <- dep$fits
  if (is.null(fits)) {
    a <- dep$table
    fits <- list(contrast=data.frame(ID=a$protein_id, logFC=a$log2FC,adj.P.Val=a$adj_p_value,
      regulation=ifelse(a$significant,ifelse(a$log2FC>0,"Upregulated","Downregulated"),"NS")))
  }
  ora <- gsea <- list()
  skipped <- character()
  for (k in names(fits)) {
    f <- fits[[k]]
    if (!is.null(bg)) {
      labels <- if (isTRUE(dep$legacy)) c("B73","Y12") else c("Up","Down")
      ora[[k]] <- rbind(.pv_pub_ora(f$ID[which(f$regulation=="Upregulated")],bg,k,labels[1]),
                        .pv_pub_ora(f$ID[which(f$regulation=="Downregulated")],bg,k,labels[2]))
    }
    if (is.null(sets) || (legacy && !startsWith(k,"Shoot"))) next
    if (legacy) {
      gsea[[k]] <- .pv_pub_gsea(f,sets,k,draws,m[rownames(m)%in%f$ID,dep$samples[[k]],drop=FALSE])
    } else {
      f <- f[is.finite(f$logFC),]
      valid <- vapply(split(sets$protein,sets$term),function(ids) {
        mask <- f$ID %in% ids
        any(mask) && !all(mask) && sum(abs(f$logFC[mask]))>0
      },logical(1))
      if (!all(valid)) skipped <- c(skipped,paste("No informative matches:",k,names(valid)[!valid]))
      if (!any(valid)) next
      gsea[[k]] <- .pv_rank_scores(f,sets[sets$term %in% names(valid)[valid],],k,draws,
        f$ID,f$logFC,seq_len(nrow(f)),FALSE)
    }
  }
  hits <- do.call(rbind,ora)
  d$analysis_results$enrichment <- list(status="success",table=hits,
    significant=if(nrow(as.data.frame(hits))) hits[hits$adjusted<.05,,drop=FALSE] else data.frame(),
    GSEA=gsea,custom_background=if (!is.null(p$background)) TRUE, skipped=skipped,permutations=draws,
    tail=if(legacy) "Historical observed tail / all draws (exploratory)" else "Two-sided absolute ES / all draws")
  if (only_gsea || only_ora) {
    keep <- if (only_gsea) c("table","significant","custom_background") else
      c("GSEA","skipped","permutations","tail")
    for (field in keep) d$analysis_results$enrichment[[field]] <- previous[[field]]
  }
  d
}

.pv_tables <- function(d,stage) {
  z <- d$analysis_results[[stage]]
  if (is.null(z)) return(list())
  if (stage=="dimensionality_reduction" && .pv_example(d) && !is.null(z$correlation))
    z$correlation <- .pf_corr_order(z$correlation)
  a <- switch(stage,
    dimensionality_reduction=c(list(PCA=z$scores,Variance=z$variance_explained,
      UMAP=z$embedding,Pearson=z$correlation),lapply(z$subsets,function(v) v$scores)),
    differential_analysis=c(list(Counts=z$counts),z$fits,list(Results=z$table)),
    network=list(Edges=z$edges,Nodes=z$nodes),
    enrichment=list(Enrichment=z$table,Significant=z$significant),
    gsea=list(),
    list(Matrix=z$result_table))
  Filter(function(x) is.data.frame(x)||is.matrix(x),a)
}

.pv_validate_contrast_method <- function(engine, has_csv = FALSE, has_queue = FALSE) {
  if (identical(engine, "welch") && (isTRUE(has_csv) || isTRUE(has_queue)))
    stop("Welch supports one comparison at a time. Clear the comparison queue and remove the contrasts CSV, or explicitly select limma.", call. = FALSE)
  invisible(TRUE)
}

.pv_pipeline_args <- function(input,d) {
  study <- .pv_example(d)
  args <- stats::setNames(lapply(protvis_stage_order(),function(s)
    .protvis_ui_dataset_parameters(input,s)),protvis_stage_order())
  if (study) {
    for (s in protvis_stage_order()[1:4]) args[[s]] <- list()
  }
  if (identical(input$engine,"limma")) args$differential_analysis$method <- "limma"
  if (identical(input$engine,"welch")) args$differential_analysis$method <- "welch"
  if (!is.null(input$contrasts)) {
    .pv_validate_contrast_method(input$engine, has_csv = TRUE)
    pairs <- utils::read.csv(input$contrasts$datapath,colClasses="character")
    if (!all(c("contrast","numerator","reference") %in% names(pairs)) ||
        !nrow(pairs) || anyNA(pairs) || any(!nzchar(pairs$contrast)) || anyDuplicated(pairs$contrast))
      stop("Provide unique contrast names, numerator and reference columns.")
    args$differential_analysis$method <- "limma"
    args$differential_analysis$contrasts <- stats::setNames(lapply(seq_len(nrow(pairs)),
      function(i) c(pairs$numerator[i],pairs$reference[i])),pairs$contrast)
  }
  args$differential_analysis$logfc <- input$fold %||% 1
  args$dimensionality_reduction <- list(umap=isTRUE(input$embed),
    split=if (identical(input$split_by,"auto")) {
      if (study) "tissue" else ""
    } else input$split_by %||% if (study) "tissue" else "")
  args$enrichment <- list(permutations=input$permutations %||% 50000L)
  if (!is.null(input$gmt)) args$enrichment$sets <- .pv_read_gmt(input$gmt$datapath)
  if (!is.null(input$background)) args$enrichment$background <- .pv_pub_background(input$background$datapath)
  args
}

.pv_node_tables <- function(d,stage) {
  r <- d$analysis_results
  if (stage=="gsea") {
    g <- r$enrichment$GSEA
    if (!length(g)) return(list())
    return(c(list(Scores=do.call(rbind,lapply(g,"[[","summary")),
      Hits=do.call(rbind,lapply(g,"[[","hits"))),lapply(g,function(x) x$curves)))
  }
  if (stage=="noise_correction" && !is.null(r$noise_correction$corrected))
    return(list(Intensities=r$noise_correction$corrected))
  .pv_tables(d,stage)
}

.pv_stage_title <- function(stage) switch(stage,
  noise_correction="Noise correction", transformation="Transformation",
  imputation="Imputation", normalization="Normalization",
  dimensionality_reduction="PCA, UMAP and correlation",
  differential_analysis="Differential analysis", enrichment="KEGG enrichment",
  gsea="GSEA", network="Correlation network")

.pv_stage_controls <- function(stage,ns) {
  selector <- function(id,label,choices) shiny::selectInput(ns(id),label,choices)
  number <- function(id,label,value,min,max,step) shiny::numericInput(ns(id),label,value,min,max,step)
  controls <- switch(stage,
    noise_correction=number("max_missing","Maximum missing fraction",.5,0,.99,.05),
    transformation=selector("transform_method","Transformation",c("log2","log10","ln","none")),
    imputation=selector("imputation_method","Imputation",c("median","min","knn","zero","none")),
    normalization=selector("normalization_method","Normalization",c("median","mean","quantile","zscore","none")),
    dimensionality_reduction=shiny::tagList(
      selector("split_by","PCA subsets",c("Auto"="auto","All samples"="")),
      shiny::checkboxInput(ns("embed"),"Calculate UMAP",TRUE)),
    differential_analysis=shiny::tagList(
      selector("engine","Differential method",c("Dataset default"="auto","limma"="limma","Welch"="welch")),
     selector("first_group","Numerator",NULL),
      selector("second_group","Reference",NULL),
      shiny::div(
        style="display:flex;flex-wrap:wrap;gap:6px;margin-bottom:8px;",
        shiny::actionButton(ns("add_contrast"),"Add comparison",class="btn-sm btn-default"),
        shiny::actionButton(ns("add_demo_contrasts"),"Add B73 vs Y12 stages",class="btn-sm btn-default"),
        shiny::actionButton(ns("clear_contrasts"),"Clear comparisons",class="btn-sm btn-default")
      ),
      shiny::uiOutput(ns("selected_contrasts_ui")),
      shiny::helpText("Queued and CSV comparisons use limma. For Welch, clear comparisons and select one numerator/reference pair."),
      shiny::fileInput(ns("contrasts"),"Optional limma contrasts CSV (contrast, numerator, reference)",accept=".csv"),
      number("fold","Absolute log2 fold change",1,0,Inf,.1),
      number("fdr","FDR threshold",.05,.0001,1,.01)),
    enrichment=shiny::fileInput(ns("background"),"KEGG workbook (t2g.kegg, t2n.kegg)",accept=".xlsx"),
    gsea=shiny::tagList(
      shiny::fileInput(ns("gmt"),"Gene sets (GMT)",accept=".gmt"),
      number("permutations","Permutations per set",50000,0,50000,1000)),
    network=shiny::tagList(number("threshold","Minimum absolute correlation",.8,0,1,.05),
                          number("max_nodes","Maximum nodes",100,2,1000,1)))
  if (stage %in% protvis_stage_order()[1:4])
    controls <- shiny::conditionalPanel("output.example !== 'yes'",ns=ns,controls)
  shiny::div(class = "pv-stage-card",
    shiny::uiOutput(ns("settings")), shiny::div(class = "pv-controls-grid", controls),
    shiny::div(class = "pv-action-bar", shiny::actionButton(ns("compute"), paste("Run", .pv_stage_title(stage)), class = "btn-primary pv-run-button"),
    shiny::textOutput(ns("message"))), shiny::uiOutput(ns("panel")))
}

.pv_results_ui <- function(stage,ui=NULL) {
  ns <- shiny::NS(paste0("results_",stage))
  shiny::tagList(
    shiny::conditionalPanel("output.active === 'yes'",ns=ns,.pv_stage_controls(stage,ns)),
    if (!is.null(ui)) shiny::tagList(
      shiny::conditionalPanel("output.active === 'yes'",ns=ns,
        shiny::checkboxInput(ns("advanced"),"Show additional analysis tools",TRUE)),
      shiny::conditionalPanel("output.active !== 'yes' || input.advanced",ns=ns,ui))
    else shiny::conditionalPanel("output.active !== 'yes'",ns=ns,
      shiny::p("Load a dataset in Project init.")))
}

.pv_run_page <- function(stage,input,state,queued_contrasts=NULL) {
  d <- shiny::req(state$dataset)
  node <- if (stage=="gsea") "enrichment" else stage
  directory <- state$workdir %||% d$checkpoint_info$directory %||% getwd()
  if (node %in% protvis_stage_order()[1:4] && !is.null(d$checkpoint_info$lineage[[node]]))
    d <- .pv_parent(d,node,directory)
  p <- .pv_pipeline_args(input,d)[[node]]
  if (stage=="differential_analysis" && is.null(input$contrasts) &&
      !is.null(queued_contrasts) && nrow(queued_contrasts) > 0L) {
    .pv_validate_contrast_method(input$engine, has_queue = TRUE)
    p$contrasts <- stats::setNames(lapply(seq_len(nrow(queued_contrasts)), function(i) c(as.character(queued_contrasts$numerator[i]), as.character(queued_contrasts$reference[i]))), as.character(queued_contrasts$contrast))
    demo_stages <- c("Root_VE", "Root_V1-V2", "Root_V4", "Shoot_VE-V2", "Shoot_V4-V8")
    demo_num <- paste0("B73_", demo_stages)
    demo_ref <- paste0("Y12_", demo_stages)
    is_demo_five <- .pv_example(d) && identical(input$engine, "auto") &&
      nrow(queued_contrasts) == length(demo_stages) &&
      setequal(paste(queued_contrasts$numerator, queued_contrasts$reference, sep="::"),
               paste(demo_num, demo_ref, sep="::"))
    p$method <- if (is_demo_five) "archived_limma" else "limma"
  }
  if (stage=="network") p <- list(threshold=input$threshold,max_nodes=input$max_nodes)
  if (node=="enrichment") {
    p$branch <- stage
    if (stage=="gsea" && is.null(p$sets) && is.null(tryCatch(.pv_study_paths(), error = function(e) NULL))) stop("Choose a GMT file first.")
    if (stage=="enrichment" && is.null(p$background) && is.null(tryCatch(.pv_study_paths(), error = function(e) NULL)))
      stop("Choose a KEGG workbook first.")
  }
  if (.pv_example(d)) {
    parent <- protvis_stage_dependencies()[[node]]
    if (length(parent) && is.null(d$analysis_results[[parent]]))
      stop("First run ",.pv_stage_title(parent),".")
  }
  result <- run_protvis_step(d,node,params=p,checkpoint_dir=directory,stop_on_error=TRUE)
  .protvis_ui_sync_state(result,state)
  dep <- result$analysis_results$differential_analysis
  state$dep_results <- dep$fits %||% if (is.data.frame(dep$table)) list(contrast=dep$table) else list()
  event <- .protvis_last_event(result)
  if (identical(event$status,"error")) return(paste("Check output directory:",event$error))
  z <- result$analysis_results[[node]]
  if (identical(z$status,"skipped")) return(z$message)
  if (stage=="enrichment" && !nrow(as.data.frame(z$table))) return("Completed. No matching KEGG terms.")
  if (stage=="gsea" && !length(z$GSEA)) return("Completed. No informative gene sets.")
  paste(.pv_stage_title(stage),"completed.")
}

.pv_node_server <- function(id,state) {
  stage <- force(id)
  shiny::moduleServer(paste0("results_",stage),function(input,output,session) {
    output$active <- shiny::renderText(if (is.null(state$dataset)) "no" else "yes")
    output$example <- shiny::renderText(if (.pv_example(state$dataset)) "yes" else "no")
    for (key in c("active","example")) shiny::outputOptions(output,key,suspendWhenHidden=FALSE)
    output$settings <- shiny::renderUI({
      d <- shiny::req(state$dataset)
      text <- if (.pv_example(d)) switch(stage,
        noise_correction="Retain groups with at least two detected replicates.",
        transformation="Log2 transformation with the reporter intensity scale factor.",
        imputation="KNN, seed 12345. Rows with over 50% missing values use the mean.",
        normalization="Sample median centering, row shift and historical missing baseline 1.",
        dimensionality_reduction="Auto splits PCA by tissue. Pearson uses unrounded imputed values.",
        differential_analysis="Dataset default runs five matched limma comparisons. Select a method for a single contrast or upload a contrast sheet.",
        enrichment="Uses the bundled KEGG background unless you supply a workbook.",
        gsea="Bundled sets use the historical observed-tail P for matched contrasts. This can overstate significance. Custom sets use a two-sided test.",
        NULL) else switch(stage, differential_analysis="Default: Welch. A contrast sheet selects limma.", enrichment="Uses the bundled ProtVisDatabase KEGG background by default unless a custom workbook is uploaded.", gsea="Uses the bundled ProtVisDatabase GSEA gene sets by default unless a custom GMT file is uploaded.", NULL)
      shiny::tagList(shiny::strong(sprintf("%s proteins · %s samples",nrow(d$expression_data),ncol(d$expression_data))),
        if (length(text)) shiny::p(text))
    })
    design <- shiny::reactive(state$dataset$sample_info)
    shiny::observeEvent(design(),{
      info <- design()
      if (stage=="dimensionality_reduction")
        shiny::updateSelectInput(session,"split_by",choices=c("Auto"="auto","All samples"="",names(info)),selected="auto")
      if (stage=="differential_analysis") {
        groups <- setdiff(unique(info$group),c(NA,"","Unassigned"))
        for (i in 1:2) shiny::updateSelectInput(session,c("first_group","second_group")[i],
          choices=groups,selected=if(length(groups)>=i) groups[i] else character())
      }
    })
    message <- shiny::reactiveVal("")
    output$message <- shiny::renderText(message())
    queued_contrasts <- shiny::reactiveVal(data.frame(
      contrast=character(0), numerator=character(0), reference=character(0),
      stringsAsFactors=FALSE
    ))
    if (stage=="differential_analysis") {
      shiny::observeEvent(input$add_contrast, {
        if (identical(input$engine, "welch")) {
          shiny::showNotification("Welch uses one comparison without a queue.", type = "warning")
          return()
        }
        num <- input$first_group; ref <- input$second_group
        shiny::req(nzchar(num), nzchar(ref))
        if (identical(num, ref)) {
          shiny::showNotification("Numerator and reference must be different.", type="warning")
          return()
        }
        cur <- queued_contrasts()
        key <- paste0(num, "_vs_", ref)
        if (key %in% cur$contrast) {
          shiny::showNotification("Comparison already added.", type="message")
          return()
        }
        row <- data.frame(contrast=key, numerator=num, reference=ref, stringsAsFactors=FALSE)
        queued_contrasts(rbind(cur, row))
      }, ignoreInit=TRUE)
      shiny::observeEvent(input$add_demo_contrasts, {
        if (identical(input$engine, "welch")) {
          shiny::showNotification("Select limma or Dataset default to queue study comparisons.", type = "warning")
          return()
        }
        info <- state$dataset$sample_info
        grps <- unique(as.character(info$group))
        b73 <- grps[grepl("^B73_", grps)]
        pairs <- lapply(b73, function(g) {
          st <- sub("^B73_", "", g)
          ref <- paste0("Y12_", st)
          if (ref %in% grps) {
            data.frame(contrast=paste0(g, "_vs_", ref), numerator=g, reference=ref, stringsAsFactors=FALSE)
          } else NULL
        })
        pairs <- Filter(Negate(is.null), pairs)
        if (!length(pairs)) {
          shiny::showNotification("No paired B73 vs Y12 stage groups found.", type="warning")
          return()
        }
        add_df <- do.call(rbind, pairs)
        cur <- queued_contrasts()
        add_df <- add_df[!(add_df$contrast %in% cur$contrast), , drop=FALSE]
        if (nrow(add_df) > 0L) queued_contrasts(rbind(cur, add_df))
      }, ignoreInit=TRUE)
      shiny::observeEvent(input$clear_contrasts, {
        queued_contrasts(data.frame(
          contrast=character(0), numerator=character(0), reference=character(0),
          stringsAsFactors=FALSE
        ))
      }, ignoreInit=TRUE)
      output$selected_contrasts_ui <- shiny::renderUI({
        cur <- queued_contrasts()
        if (!nrow(cur)) return(NULL)
        rows <- lapply(seq_len(nrow(cur)), function(i) {
          shiny::tags$tr(
            shiny::tags$td(style="padding:2px 6px;", cur$contrast[i]),
            shiny::tags$td(style="padding:2px 6px;", cur$numerator[i]),
            shiny::tags$td(style="padding:2px 6px;", cur$reference[i])
          )
        })
        shiny::tags$table(
          class="table table-condensed table-bordered",
          style="font-size:12px;margin-bottom:8px;",
          shiny::tags$thead(shiny::tags$tr(
            shiny::tags$th(style="padding:2px 6px;", "Contrast"),
            shiny::tags$th(style="padding:2px 6px;", "Numerator"),
            shiny::tags$th(style="padding:2px 6px;", "Reference")
          )),
          shiny::tags$tbody(rows)
        )
      })
    }

    shiny::observeEvent(input$compute,{
      shiny::req(input$compute > 0)
      tryCatch({
        value <- shiny::withProgress(message=.pv_stage_title(stage),value=.3,
                                    expr=.pv_run_page(stage,input,state,queued_contrasts=if(stage=="differential_analysis") queued_contrasts() else NULL))
        message(value)
        shiny::showNotification(value)
      },error=function(e) {
        message(conditionMessage(e))
        shiny::showNotification(conditionMessage(e),type="error")
      })
    },ignoreInit=TRUE)
    tables <- shiny::reactive(.pv_node_tables(shiny::req(state$dataset),stage))
    selected <- shiny::reactive({
      a <- tables()
      shiny::req(length(a)>0L)
      a[[input$table %||% names(a)[1]]] %||% a[[1]]
    })
    output$panel <- shiny::renderUI({
      a <- tables()
      r <- state$dataset$analysis_results
      ns <- session$ns
      note <- if (stage=="gsea") c(r$enrichment$tail,r$enrichment$skipped) else if (
        stage=="dimensionality_reduction") r$dimensionality_reduction$embedding$error
      if (!length(a) && !length(note)) return(NULL)
      ora_controls <- if (stage == "enrichment" && length(a)) {
        cur_tbl <- a[[input$table %||% names(a)[1L]]] %||% a[[1L]]
        if (is.data.frame(cur_tbl) && "stage" %in% names(cur_tbl)) {
          st_vals <- unique(as.character(cur_tbl$stage))
          has_shoot_root <- any(startsWith(st_vals, "Shoot")) || any(startsWith(st_vals, "Root"))
          shiny::tagList(
            shiny::selectInput(
              ns("ora_group"),
              "Display group",
              choices = c("Shoot (Fig 5C)" = "Shoot", "Root (Fig S2C)" = "Root", "All comparisons" = "All"),
              selected = if (has_shoot_root) "Shoot" else "All"
            ),
            shiny::checkboxInput(ns("ora_show_all"), "Show all significant pathways", value = FALSE)
          )
        }
      }
      gsea_controls <- if (stage == "gsea" && !is.null(r$enrichment$GSEA) && length(r$enrichment$GSEA) > 0L) {
        gsea_res <- r$enrichment$GSEA
        gsea_scores <- do.call(rbind, lapply(names(gsea_res), function(st) gsea_res[[st]]$summary))
        gsea_terms <- unique(as.character(gsea_scores$term))
        term_names <- c(
          M00039 = "Monolignol biosynthesis",
          M00137 = "Flavanone biosynthesis",
          map00940 = "Phenylpropanoid biosynthesis"
        )
        term_labels <- vapply(gsea_terms, function(tm) {
          if (tm %in% names(term_names)) paste0(unname(term_names[tm]), " (", tm, ")") else tm
        }, character(1L))
        pw_choices <- c(
          "All 6 panels (3 pathways x 2 stages)" = "ALL_6",
          stats::setNames(gsea_terms, term_labels)
        )
        st_choices <- c(
          "Both stages" = "Both",
          stats::setNames(names(gsea_res), gsub("_", " ", names(gsea_res)))
        )
        shiny::tagList(
          shiny::selectInput(ns("gsea_pathway"), "GSEA pathway / module", choices = pw_choices, selected = if (length(gsea_terms) > 1L) "ALL_6" else gsea_terms[1L]),
          shiny::selectInput(ns("gsea_stage"), "GSEA stage", choices = st_choices, selected = "Both")
        )
      }
      shiny::tags$details(open=NA,class = "pv-results-box",
        shiny::tags$summary("Results · ",.pv_stage_title(stage)),
        if(length(note)) shiny::p(paste(note,collapse=" · ")),
        if(length(a)) shiny::tagList(
          shiny::div(class = "pv-results-toolbar", shiny::selectInput(ns("table"),"Result",names(a)),
          ora_controls,
          gsea_controls,
          shiny::downloadButton(ns("csv"),"Download CSV")),
          shiny::uiOutput(ns("chart")),shiny::div(style="overflow-x:auto",shiny::tableOutput(ns("preview")))))
    })
    output$preview <- shiny::renderTable(utils::head(selected(),10),rownames=TRUE,digits=6)
    filename <- function(ext) paste0(stage,"_",.protvis_safe_file_name(input$table %||% names(tables())[1]),ext)
    output$csv <- shiny::downloadHandler(function() filename(".csv"),function(file)
      utils::write.csv(selected(),file,row.names=is.matrix(selected())))
    chart <- shiny::reactive({
      a <- selected()
      if (!nrow(a)) return(NULL)
      if (stage %in% protvis_stage_order()[1:4]) return("distribution")
      if (identical(input$table,"Pearson")) return("correlation")
      if (identical(input$table,"Counts") && stage=="differential_analysis") return("counts")
      if (stage=="enrichment" && all(c("pathway","adjusted") %in% names(a))) return("terms")
      if (all(c("PC1","PC2") %in% colnames(a))) return(c("PC1","PC2"))
      if (all(c("UMAP1","UMAP2") %in% colnames(a))) return(c("UMAP1","UMAP2"))
      if (stage=="gsea" && !is.null(state$dataset$analysis_results$enrichment$GSEA) && length(state$dataset$analysis_results$enrichment$GSEA) > 0L) return("gsea_pub")
      NULL
    })
    paper_corr <- function() identical(chart(),"correlation") && .pv_example(state$dataset)
    output$chart <- shiny::renderUI({
      if(length(chart())) shiny::tagList(
        shiny::downloadButton(session$ns("pdf"),"Download PDF"),
       shiny::plotOutput(session$ns("plot"),height=if (identical(chart(),"gsea_pub") && (is.null(input$gsea_pathway) || identical(input$gsea_pathway,"ALL_6"))) "960px" else if (identical(chart(),"terms") || paper_corr()) "540px" else if (identical(chart(),"gsea_pub")) "440px" else "360px")) 
    })
    draw <- function() {
      axes <- shiny::req(chart())
      a <- selected()
      if (identical(axes,"distribution")) {
        vals <- a[,intersect(state$dataset$sample_info$sample_id,colnames(a)),drop=FALSE]
      if (.pv_example(state$dataset)) {
          .pf_dist_panel(vals,state$dataset$sample_info,stage)
        } else {
          graphics::boxplot(as.data.frame(vals),outline=FALSE,show.names=FALSE,
                            col="#a6d4cf",xlab="Sample index",ylab="Intensity")
          graphics::axis(1,at=seq_len(ncol(vals)),cex.axis=.7)
        }
      } else if (identical(axes,"correlation")) {
        if (paper_corr()) return(.pf_corr(a, panel_label = ""))
        graphics::image(a,zlim=c(-1,1),col=grDevices::hcl.colors(100,"Blue-Red 3"),
          main="Pearson correlation",xlab="Sample index",ylab="Sample index")
      } else if (identical(axes,"counts")) {
        graphics::barplot(t(as.matrix(a[,3:4])),beside=TRUE,names.arg=a$stage,cex.names=.75,
          col=c("#326DA3","#23866F"),legend.text=names(a)[3:4],ylab="Proteins")
      } else if (identical(axes,"terms")) {
        if (all(c("stage", "direction", "term", "pathway", "hits", "adjusted") %in% names(a))) {
          .pf_ora_pub(a, group_view = input$ora_group %||% "Shoot", show_all = isTRUE(input$ora_show_all))
        } else {
        top <- utils::head(a[order(a$adjusted),,drop=FALSE],10)
        graphics::par(mar=c(4,16,2,1))
        graphics::barplot(rev(-log10(pmax(top$adjusted,.Machine$double.xmin))),horiz=TRUE,
          names.arg=rev(paste(top$stage,top$direction,top$term)),las=1,cex.names=.7,
          col="#23866F",xlab="-log10 adjusted P")
        }
      } else if (identical(axes,"gsea_pub")) {
        .pf_gsea_pub(state$dataset, pathway = input$gsea_pathway %||% "ALL_6", stage = input$gsea_stage %||% "Both")
      } else if (identical(axes,"curves")) {
        graphics::matplot(a,type="l",lty=1,xlab="Rank",ylab="Running ES")
        graphics::legend("topright",colnames(a),col=seq_len(ncol(a)),lty=1,cex=.7)
      } else if (.pv_example(state$dataset) && all(c("sample_id",axes) %in% names(a))) {
        tbl <- input$table %||% ""
        q <- state$dataset$analysis_results$dimensionality_reduction
        ax_labs <- axes
        if (identical(axes,c("PC1","PC2"))) {
          v <- if (tbl %in% names(q$subsets)) q$subsets[[tbl]]$variance_explained else q$variance_explained
          if (is.data.frame(v) && nrow(v) >= 2L && "variance_explained" %in% names(v))
            ax_labs <- sprintf("%s (%.1f%%)",axes,100*as.numeric(v$variance_explained[1:2]))
        }
        lab <- switch(tbl,UMAP="UMAP",Shoot="Shoot PCA",Root="Root PCA",tbl)
        if (identical(tbl, "UMAP")) .pf_umap_pub(a[, c("sample_id", axes), drop = FALSE], state$dataset$sample_info) else .pf_scatter(a[, c("sample_id", axes), drop = FALSE], state$dataset$sample_info, ax_labs, lab)
      } else {
        info <- state$dataset$sample_info
        g <- factor(info$group[match(a$sample_id,info$sample_id)])
        graphics::plot(a[[axes[1]]],a[[axes[2]]],col=as.integer(g),pch=19,
                       xlab=axes[1],ylab=axes[2])
        graphics::legend("topright",levels(g),col=seq_len(nlevels(g)),pch=19,cex=.7)
      }
    }
    output$plot <- shiny::renderPlot(draw())
    output$pdf <- shiny::downloadHandler(function() filename(".pdf"),function(file) {
      if (paper_corr()) return(.pf_corr_pdf(file,selected(), panel_label = ""))
      ch <- chart()
      if (identical(ch, "terms")) {
        grDevices::pdf(file, width = 7.5, height = 5.8, useDingbats = FALSE)
      } else if (identical(ch, "gsea_pub")) {
        pw <- input$gsea_pathway %||% "ALL_6"
        st <- input$gsea_stage %||% "Both"
        if (identical(pw, "ALL_6")) {
          grDevices::pdf(file, width = 10, height = 11, useDingbats = FALSE)
        } else if (identical(st, "Both")) {
          grDevices::pdf(file, width = 10, height = 4.6, useDingbats = FALSE)
        } else {
          grDevices::pdf(file, width = 5.8, height = 4.6, useDingbats = FALSE)
        }
      } else {
        grDevices::pdf(file, width = 8, height = 5, useDingbats = FALSE)
      }
      on.exit(grDevices::dev.off())
      draw()
    })
  })
}

.pv_active_export <- function(d) {
  r <- d$analysis_results
  dep <- r$differential_analysis
  stopifnot(isTRUE(dep$legacy),length(r$enrichment$GSEA)>0)
  matrix_of <- function(z) {
    x <- as.matrix(z[,-1,drop=FALSE])
    rownames(x) <- z[[1]]
    x
  }
  list(dataset=d,samples=d$sample_info,S4=r$noise_correction$corrected,
       S5=matrix_of(r$imputation$result_table),S6=matrix_of(r$normalization$result_table),
       S7=r$imputation$correlation,S8=dep$fits,S9=dep$counts,ORA=r$enrichment$table,
       significant=r$enrichment$significant,GSEA=r$enrichment$GSEA,
       PCA=r$dimensionality_reduction$subsets,provenance=list(inputs=d$metadata$inputs,
       permutations=r$enrichment$permutations,environment=utils::sessionInfo()))
}

.pv_results_zip <- function(d,file) {
  tmp <- tempfile("results-")
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  write <- function(x,key) utils::write.csv(x,file.path(tmp,paste0(key,".csv")),row.names=is.matrix(x))
  write(d$sample_info,"samples")
  for (stage in c(protvis_stage_order(),"gsea")) {
    tables <- .pv_node_tables(d,stage)
    keys <- make.unique(vapply(names(tables),.protvis_safe_file_name,""))
    for (i in seq_along(tables)) write(tables[[i]],paste0(stage,"_",keys[i]))
  }
  r <- d$analysis_results
  if (!is.null(r$noise_correction$corrected)) {
    write(protvis_group_counts(r$noise_correction$corrected,d$sample_info),"protein_counts")
    write(protvis_cumulative_abundance(r$noise_correction$corrected,d$sample_info,fields="genotype"),"cumulative_abundance")
  }
  writeLines(c("GSEA",r$enrichment$tail,paste("Permutations:",r$enrichment$permutations),
    "Skipped sets:",r$enrichment$skipped,
    if (.pv_example(d)) "Single-group estimates use baseline 1. Genotype and labeling are confounded."),
    file.path(tmp,"Methods.txt"))
  grDevices::pdf(file.path(tmp,"Analysis.pdf"),width=8,height=6,useDingbats=FALSE)
  tryCatch({
    q <- r$dimensionality_reduction
    for (nm in c("PCA",names(q$subsets),"UMAP")) {
      z <- switch(nm,PCA=q$scores,UMAP=q$embedding,q$subsets[[nm]]$scores)
      if (!is.data.frame(z)) next
      axes <- if (nm=="UMAP") c("UMAP1","UMAP2") else c("PC1","PC2")
      if (!all(axes %in% names(z))) next
      if (.pv_example(d) && "sample_id" %in% names(z)) {
        ax_labs <- axes
        if (identical(axes,c("PC1","PC2"))) {
          v <- if (nm %in% names(q$subsets)) q$subsets[[nm]]$variance_explained else q$variance_explained
          if (is.data.frame(v) && nrow(v) >= 2L && "variance_explained" %in% names(v))
            ax_labs <- sprintf("%s (%.1f%%)",axes,100*as.numeric(v$variance_explained[1:2]))
        }
        lab <- switch(nm,UMAP="UMAP",Shoot="Shoot PCA",Root="Root PCA",nm)
        .pf_scatter(z[,c("sample_id",axes),drop=FALSE],d$sample_info,ax_labs,lab)
      } else {
        g <- factor(d$sample_info$group[match(z$sample_id,d$sample_info$sample_id)])
        pal <- grDevices::hcl.colors(nlevels(g),"Dark 3")
        graphics::plot(z[[axes[1]]],z[[axes[2]]],col=pal[g],pch=19,
          xlab=axes[1],ylab=axes[2],main=nm)
        graphics::legend("topright",levels(g),col=pal,pch=19,cex=.65)
      }
    }
    if (!is.null(q$correlation) && .pv_example(d)) {
      .pf_corr(q$correlation, panel_label = "")
    } else if (!is.null(q$correlation)) graphics::image(q$correlation,main="Pearson correlation",
      xlab="Sample index",ylab="Sample index",zlim=c(-1,1),col=grDevices::hcl.colors(100,"Blue-Red 3"))
    counts <- r$differential_analysis$counts
    if (nrow(as.data.frame(counts))) {
      a <- t(as.matrix(counts[,3:4]))
      graphics::barplot(a,names.arg=counts$stage,beside=TRUE,legend.text=rownames(a),
        col=c("#326DA3","#23866F"),ylab="Proteins",cex.names=.75,main="Differential abundance")
    }
    for (k in names(r$enrichment$GSEA)) {
      curves <- r$enrichment$GSEA[[k]]$curves
      for (nm in names(curves)) {
        graphics::plot(curves[[nm]],type="l",xlab="Rank",ylab="Running ES",
          main=paste(k,nm),col="#23866F")
        graphics::abline(h=0,col="grey70")
      }
    }
  },finally=grDevices::dev.off())
  if (!is.null(r$enrichment$table) && isTRUE(r$differential_analysis$legacy) &&
      identical(r$enrichment$tail,"Historical observed tail / all draws (exploratory)") &&
      setequal(names(r$dimensionality_reduction$subsets),c("Shoot","Root")) &&
      length(r$enrichment$GSEA)==2L && is.null(r$enrichment$custom_background)) {
    .pf_zip(.pv_active_export(d),file.path(tmp,"Figures.zip"),NULL,
            is.data.frame(r$dimensionality_reduction$embedding))
  }
  zip::zipr(file,list.files(tmp,full.names=TRUE))
}

# Checkpoints and downloads only. Analysis inputs belong to the individual pages.
.pv_project_files <- function(id,state) {
  shiny::moduleServer(id,function(input,output,session) {
    directory <- function() .protvis_ui_checkpoint_dir(input,state)
    current <- shiny::reactive(shiny::req(state$dataset))
    output$status <- shiny::renderUI({
      if (is.null(state$dataset)) return(shiny::p("No project loaded."))
      shiny::p("Active project: ",state$workdir," · ",nrow(current()$expression_data),
               " proteins · ",ncol(current()$expression_data)," samples")
    })
    status <- shiny::reactiveVal("")
    output$error_details <- shiny::renderText(status())
    attempt <- function(expr) tryCatch(expr,error=function(e) {
      status(conditionMessage(e))
      shiny::showNotification(conditionMessage(e),type="error")
    })
    activate <- function(d) {
      validate_protvis_dataset(d)
      state$workdir <- d$checkpoint_info$directory
      state$data_source <- d$metadata$source %||% "user"
      state$dataset_history <- list()
      state$dep_results <- d$analysis_results$differential_analysis$fits %||% list()
      .protvis_ui_sync_state(d,state)
      status("Checkpoint restored.")
    }
    shiny::observeEvent(input$save_checkpoint,attempt({
      file <- save_protvis_checkpoint(current(),directory(),stage="manual")
      status(paste("Saved",file))
    }),ignoreInit=TRUE)
    shiny::observeEvent(input$restore,attempt({
      activate(restore_protvis_checkpoint(directory()))
    }),ignoreInit=TRUE)
    shiny::observeEvent(input$checkpoint_upload,attempt({
      value <- restore_protvis_checkpoint(input$checkpoint_upload$datapath)
      activate(.pv_relocate(value,tempfile("restored-",tmpdir=directory())))
    }),ignoreInit=TRUE)
    output$tables_zip <- shiny::downloadHandler("ProtVis_results.zip",function(file)
      .pv_results_zip(current(),file))
    output$download_rds <- shiny::downloadHandler("ProtVis_dataset.rds",function(file)
      saveRDS(current(),file))
    output$download_report <- shiny::downloadHandler("ProtVis_report.html",function(file)
      write_protvis_report(current(),file))
    output$download_bundle <- shiny::downloadHandler("ProtVis_project.zip",function(file) {
      tmp <- tempfile("project-")
      dir.create(tmp)
      on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
      folder <- export_protvis_dataset(current(),tmp)
      zip::zipr(file,folder)
    })
  })
}
