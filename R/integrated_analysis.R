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
  design <- .pv_pub_design()
  design$tissue <- sub("_.*","",design$stage)
  raw <- as.data.frame(readxl::read_excel(paths[1],guess_max=13000))
  parsed <- .protvis_parse_maxquant(raw,protvis_preprocessing_defaults("MaxQuant")$filtering$flags)
  df <- parsed$expression[,c("ID",design$channel)]
  names(df)[-1] <- design$sample_id
  create_protvis_dataset(df,sample_info=design,metadata=list(source="MaxQuant",
    expression_scale="linear",input_rows=nrow(raw),removed=parsed$removed_by_flag,
    reporter_example=TRUE,inputs=unname(tools::md5sum(paths))))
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
    if (is.null(r$noise_correction$corrected)) stop("Run within-group processing before transformation.")
    d <- .protvis_transformation(d,p)
    d$metadata$expression_scale <- "log2"
    d$analysis_results[[stage]] <- list(observed=as.matrix(d$expression_data))
    return(d)
  }
  if (stage=="imputation" && example) {
    if (is.null(r$transformation$observed)) stop("Run log2 transformation before imputation.")
    d <- .protvis_imputation(d,p)
    full <- as.matrix(d$expression_data)
    keep <- !startsWith(rownames(full),"REV__")
    m <- full[keep,,drop=FALSE]
    d <- .pv_set_matrix(d,round(m,4))
    d$analysis_results[[stage]] <- list(correlation=stats::cor(m),excluded=rownames(full)[!keep])
    return(d)
  }
  if (stage=="normalization" && identical(p$method,"median_shift_baseline")) {
    raw <- r$noise_correction$corrected
    if (is.null(r$imputation$correlation) || is.null(raw) || !identical(dimnames(m),dimnames(raw))) stop("Run correction and imputation first.")
    y <- sweep(m,2,apply(m,2,stats::median))
    y <- y+abs(apply(y,1,min))+5
    y[is.na(raw)] <- 1
    return(.protvis_replace_expression(d,round(y*1e4)/1e4))
  }
  if (stage=="dimensionality_reduction") {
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
  if (stage=="enrichment" && (example || !is.null(p$sets) || !is.null(p$background))) {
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
  if (bundled) {
    paths <- .pv_study_paths()
    if (is.null(bg)) bg <- .pv_pub_background(paths[2])
    if (is.null(sets)) sets <- .pv_pub_sets(paths[3])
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
  d
}

.pv_tables <- function(d,stage) {
  z <- d$analysis_results[[stage]]
  if (is.null(z)) return(list())
  a <- switch(stage,
    dimensionality_reduction=c(list(PCA=z$scores,Variance=z$variance_explained,
      UMAP=z$embedding,Pearson=z$correlation),lapply(z$subsets,function(v) v$scores)),
    differential_analysis=c(list(Counts=z$counts),z$fits,list(Results=z$table)),
    enrichment=list(Enrichment=z$table,Significant=z$significant),
    gsea=list(),
    list(Matrix=z$result_table))
  Filter(function(x) is.data.frame(x)||is.matrix(x),a)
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

.pv_results_ui <- function(stage,ui) {
  ns <- shiny::NS(paste0("results_",stage))
  shiny::tagList(shiny::uiOutput(ns("actions")),shiny::uiOutput(ns("panel")),ui)
}

.pv_node_server <- function(id,state) {
  stage <- force(id)
  shiny::moduleServer(paste0("results_",stage),function(input,output,session) {
    output$actions <- shiny::renderUI({
      shiny::req(state$dataset)
      shiny::div(style="margin:10px 12px;",
        shiny::actionButton(session$ns("compute"),
          if(stage=="gsea") "Run pipeline enrichment and GSEA" else
            paste("Run pipeline",gsub("_"," ",stage))),
        shiny::span(" Uses the active dataset and settings in Pipeline and export."))
    })
    shiny::observeEvent(input$compute,{
      state$stage_request <- list(stage=if (stage=="gsea") "enrichment" else stage,
        token=tempfile("step"))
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
      shiny::tags$details(open=NA,style="margin:12px;padding:12px;border:1px solid #b3cedc;",
        shiny::tags$summary("Current pipeline results · ",gsub("_"," ",stage)),
        if(length(note)) shiny::p(paste(note,collapse=" · ")),
        if(length(a)) shiny::tagList(
          shiny::selectInput(ns("table"),"Result",names(a)),
          shiny::downloadButton(ns("csv"),"Download CSV"),
          shiny::uiOutput(ns("chart")),shiny::tableOutput(ns("preview"))))
    })
    output$preview <- shiny::renderTable(utils::head(selected(),10),rownames=TRUE,digits=6)
    output$csv <- shiny::downloadHandler(function() paste0(stage,".csv"),function(file)
      utils::write.csv(selected(),file,row.names=is.matrix(selected())))
    chart <- shiny::reactive({
      a <- selected()
      if (all(c("PC1","PC2") %in% colnames(a))) return(c("PC1","PC2"))
      if (all(c("UMAP1","UMAP2") %in% colnames(a))) return(c("UMAP1","UMAP2"))
      if (stage=="gsea" && !(input$table %||% "Scores") %in% c("Scores","Hits")) return("curves")
      NULL
    })
    output$chart <- shiny::renderUI({
      if(length(chart())) shiny::plotOutput(session$ns("plot"),height="300px")
    })
    output$plot <- shiny::renderPlot({
      axes <- shiny::req(chart())
      a <- selected()
      if (identical(axes,"curves")) {
        graphics::matplot(a,type="l",lty=1,xlab="Rank",ylab="Running ES")
        graphics::legend("topright",colnames(a),col=seq_len(ncol(a)),lty=1,cex=.7)
      } else {
        info <- state$dataset$sample_info
        g <- factor(info$group[match(a$sample_id,info$sample_id)])
        graphics::plot(a[[axes[1]]],a[[axes[2]]],col=as.integer(g),pch=19,
                       xlab=axes[1],ylab=axes[2])
        graphics::legend("topright",levels(g),col=seq_len(nlevels(g)),pch=19,cex=.7)
      }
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
  for (stage in c(protvis_stage_order()[1:7],"gsea")) {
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
      g <- factor(d$sample_info$group[match(z$sample_id,d$sample_info$sample_id)])
      pal <- grDevices::hcl.colors(nlevels(g),"Dark 3")
      graphics::plot(z[[axes[1]]],z[[axes[2]]],col=pal[g],pch=19,
        xlab=axes[1],ylab=axes[2],main=nm)
      graphics::legend("topright",levels(g),col=pal,pch=19,cex=.65)
    }
    if (!is.null(q$correlation)) graphics::image(q$correlation,main="Pearson correlation",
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
  if (isTRUE(r$differential_analysis$legacy) &&
      identical(r$enrichment$tail,"Historical observed tail / all draws (exploratory)") &&
      setequal(names(r$dimensionality_reduction$subsets),c("Shoot","Root")) &&
      length(r$enrichment$GSEA)==2L && is.null(r$enrichment$custom_background)) {
    .pf_zip(.pv_active_export(d),file.path(tmp,"Figures.zip"),NULL,
            is.data.frame(r$dimensionality_reduction$embedding))
  }
  zip::zipr(file,list.files(tmp,full.names=TRUE))
}
