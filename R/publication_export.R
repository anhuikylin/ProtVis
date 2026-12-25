# Each renderer writes to an isolated working directory. File names are fixed,
# never taken from spreadsheet labels or from the browser.
.pf_export <- function(x,d,support=NULL,include_umap=TRUE) {
  files <- character()
  csv <- function(name,obj) {
    if(is.matrix(obj)) obj <- data.frame(ID=rownames(obj),obj,check.names=FALSE)
    utils::write.csv(obj,file.path(d,paste0(name,".csv")),row.names=FALSE,na="")
  }
  pdf <- function(name,w,h,draw) {
    if (name == "Fig4C-H_QC" && capabilities("cairo"))
      grDevices::cairo_pdf(file.path(d,paste0(name,".pdf")),width=w,height=h,pointsize=10,family="Arial")
    else grDevices::pdf(file.path(d,paste0(name,".pdf")),width=w,height=h,
      pointsize=10,useDingbats=FALSE,title=name)
    on.exit(grDevices::dev.off())
    force(draw)
    files <<- c(files,name)
  }
  notes <- c("Analytical panels only. Sampling diagrams and experimental photographs are not generated.")
  if(!is.null(x)) {
    counts <- protvis_group_counts(x$S4,x$samples,zero_missing=FALSE)
    panel <- .pf_count_data(counts)
    csv("Fig4C",panel)
    .pf_abundance_pdf(file.path(d,"Fig4C.pdf"),panel)
    files <- c(files,"Fig4C")
    curve <- protvis_cumulative_abundance(x$S4,x$samples,fields="genotype")
    notes <- c(notes,"Cumulative abundance uses observed means by genotype. This curve differs from the manuscript panel D.")
    csv("Fig4C_counts",counts)
    csv("Fig4D_cumulative",curve)
    per_sample <- protvis_cumulative_abundance(x$S4,x$samples,fields="sample_id")
    csv("S4_individual_ranks",per_sample)
    .pf_curve_pdf(file.path(d,"S4_by_sample.pdf"),.pv_sample_curves(per_sample,x$samples))
    .pf_curve_pdf(file.path(d,"S4_by_accession.pdf"),curve)
    files <- c(files,"S4_by_sample","S4_by_accession")
    for(k in c("samples","S4","S5","S6","S7","S9","ORA")) csv(k,x[[k]])
    pdf("Fig4C-H_QC",7.8,9.9,.pf_qc(x,counts,curve))
    if(include_umap && requireNamespace("umap",quietly=TRUE)) {
      coords <- .pf_embed(x)
      csv("Fig4I_UMAP",coords)
      pdf("Fig4I_UMAP",7,4.7,.pf_scatter(coords,x$samples,c("UMAP 1","UMAP 2"),"4I   Sample structure"))
      notes <- c(notes,paste("UMAP on complete log2 S4 rows with positive row sums. Seed 10086. umap",utils::packageVersion("umap")))
    } else notes <- c(notes,"4I omitted. Enable UMAP and install the R package umap.")
    csv("Fig4J_Pearson",.pf_corr_order(x$S7))
    .pf_corr_pdf(file.path(d,"Fig4J_Pearson.pdf"),x$S7)
    files <- c(files,"Fig4J_Pearson")
    for(tissue in c("Shoot","Root")) {
      id <- if(tissue=="Shoot") "5" else "S2"
      pca <- x$PCA[[tissue]]
      axes <- sprintf("PC%d (%.1f%%)",1:2,100*pca$variance_explained[1:2,2])
      csv(paste0("PCA_",tissue),pca$scores)
      csv(paste0("PCA_variance_",tissue),pca$variance_explained)
      pdf(paste0("Fig",id,"A_PCA"),6.3,4.6,.pf_scatter(pca$scores[c("sample_id","PC1","PC2")],
          x$samples,axes,paste0(id,"A   ",tissue," proteomes")))
      v <- x$S9[startsWith(x$S9$stage,tissue),]
      pdf(paste0("Fig",id,"B_DEP"),6,3.5,{
        graphics::par(mar=c(4.7,5,3,1))
        at <- graphics::barplot(t(as.matrix(v[,c("B73","Y12")])),beside=TRUE,horiz=TRUE,las=1,
               names.arg=sub(".*_","",v$stage),col=.pf_cols,border=NA,
               xlim=c(0,max(v$total)*1.12),xlab="Proteins",main=paste0(id,"B   Differential abundance"))
        a <- c(t(as.matrix(v[,c("B73","Y12")])))
        graphics::text(a,at,a,pos=4,cex=.8)
        graphics::legend("topright",c("B73","Y12"),fill=.pf_cols,bty="n")
      })
      hits <- x$significant[startsWith(x$significant$stage,tissue),,drop=FALSE]
      csv(paste0("Fig",id,"C_KEGG"),hits)
      pdf(paste0("Fig",id,"C_KEGG"),7.5, max(4,1.5+.31*length(unique(hits$pathway))),
          .pf_ora(hits,paste0(id,"C   ",tissue," KEGG enrichment")))
    }
    tracks <- lapply(names(x$GSEA),function(st) .pf_tracks(x,st))
    names(tracks) <- names(x$GSEA)
    for(st in names(tracks)) csv(paste0("Rank_",st),tracks[[st]])
    s <- do.call(rbind,lapply(x$GSEA,"[[","summary"))
    s <- s[order(match(s$term,names(.pf_terms))),]
    s$description <- unname(.pf_terms[s$term])
    s$background <- unname(c(map00940=369L,M00039=148L,M00137=58L)[s$term])
    s$side <- ifelse(s$ES>0,"B73","Y12")
    s$method <- "Historical all-draw observed tail"
    csv("Fig5D_GSEA",s)
    csv("GSEA_hits",do.call(rbind,lapply(x$GSEA,"[[","hits")))
    pdf("Fig5D_GSEA",7.4,3.25,.pf_draw_table(s))
    for (k in names(.pf_terms)) {
      id <- c(map00940="S3",M00039="5E",M00137="5F")[[k]]
      pdf(paste0("Fig",id,"_GSEA"),7.7,3.7,.pf_draw_gsea(tracks,s,k,id))
    }
    notes <- c(notes,"4C-D use pre-imputation S4. Numeric sample axes follow samples.csv.",
      "GSEA background sizes are historical study annotations, not estimated from matched GMT hits.",
      "Historical P uses the observed tail over all draws. It can be anti-conservative. No adjustment.",
      "One-group missingness uses a fixed baseline. Genotype and labelling are confounded.")
  }
  if(any(c("S4","S5") %in% names(support))) notes <- c(notes,
    "S4/S5 use the supplied workbook intensities. Each protein is standardized across six log2 measurements per stage.",
    "Family cells average the replicate means of available proteins. Reaction arrows indicate routes, not flux.")
  for(id in c("S4","S5")) {
    if(is.null(support[[id]])) {
      notes <- c(notes,paste(id,"omitted: provide",if(id=="S4")"TableS14" else "TableS16"))
      next
    }
    v <- support[[id]]
    edges <- .pf_path(v$family,id,support$reactions)
    if(!any(edges$enzyme %in% v$family$enzyme)) stop("No matching enzyme names for ",id)
    csv(paste0("Fig",id,"_reactions"),edges)
    csv(paste0("Fig",id,"_family"),v$family)
    csv(paste0("Fig",id,"_protein"),v$protein)
    pdf(paste0("Fig",id,"_pathway"),7.6,max(5,.48*nrow(edges)+1.8),.pf_draw_path(v$family,edges,id))
  }
  m <- support$S6
  if(!is.null(m)) {
    for(k in c("z","p","raw")) csv(paste0("FigS6_",k),data.frame(m$info,m[[k]],check.names=FALSE))
    pdf("FigS6_metabolites",9.4,max(6,nrow(m$z)*.235+1.8),.pf_draw_met(m))
    notes <- c(notes,"S6: log2 positive values, row z, Ward.D2 within class, missing z replaced by 0 for distance only. Raw two-sided Welch P, unadjusted.")
  } else notes <- c(notes,"S6 omitted: provide TableS17.")
  if (!is.null(support$stats)) {
    csv("Traits_raw",support$raw)
    csv("Traits_summary",support$stats)
    ids <- sort(unique(support$stats$panel))
    pdf("Fig6_S7_traits",6.3,3.85,{
      for(id in ids) .pf_draw_trait(support$raw[support$raw$panel==id,],support$stats[support$stats$panel==id,])
    })
    notes <- c(notes,"Traits: mean +/- SD and individual observations. Two-sided unpaired equal-variance Student t, unadjusted.",
      "Measurement counts need not equal independent biological replicates.")
  }
  missing <- setdiff(c("6A","6B","6D","6E","6H","S7A","S7B"),support$stats$panel)
  if(length(missing)) notes <- c(notes,paste("Traits unavailable:",paste(missing,collapse=", ")))
  if (!length(files)) stop("No panels to export.")
  writeLines(c(notes,"",paste0(files,".pdf")),file.path(d,"Panels.txt"))
  invisible(files)
}

#' Export study figure panels and their source tables
#' @param x A protvis_reproduce result or NULL for workbook-only panels.
#' @param file New ZIP path.
#' @param workbook Optional supplemental workbook path.
#' @param include_umap Calculate Figure 4I when umap is installed.
#' @return Invisibly, the ZIP path.
#' @export
protvis_export_figures <- function(x=NULL,file,workbook=NULL,include_umap=TRUE) {
  if(file.exists(file)) stop("Choose a new ZIP path.")
  support <- if(!is.null(workbook)) .pf_sheets(workbook)
  .pf_zip(x,file,support,include_umap)
}

.pf_zip <- function(x,file,support,include_umap) {
  d <- tempfile("figure-")
  dir.create(d)
  on.exit(unlink(d,recursive=TRUE))
  .pf_export(x,d,support,include_umap)
  zip::zipr(file,files=list.files(d,full.names=TRUE))
  invisible(file)
}
