# Rscript --vanilla dev/publication/e2e.R from the repository root
source("dev/publication/load.R")
target <- Sys.getenv("PROTVIS_OUTPUT","publication_results.zip")
if (file.exists(target)) stop("Choose a new PROTVIS_OUTPUT path.")
stopifnot(grepl('value="bundled" checked', as.character(.pv_pub_ui("test")), fixed=TRUE))
shiny::testServer(.pv_pub_server, {
  session$setInputs(source="upload",nulls=TRUE,view="counts",run=0)
  session$setInputs(run=1)
  stopifnot(grepl("Provide all three",output$status))
  session$setInputs(source="bundled")
  session$setInputs(run=2)
  cat(output$status,"\n")
  stopifnot(startsWith(output$status,"Completed."), nrow(result()$S9)==5L)
  x <- result()
  stopifnot(nrow(x$S6)==11050L, ncol(x$S6)==30L, nrow(x$significant)==32L,
            all(x$S9$total == c(3602,3666,3805,3735,3729)),
            length(x$GSEA)==2L, all(vapply(x$GSEA, function(z)
              nrow(z$summary)==3L && all(z$summary$permutations==50000L) &&
              all(is.finite(z$summary$P)), logical(1))))
  for (view in c("counts","pca","curves")) {
    session$setInputs(view=view)
    stopifnot(!is.null(output$plot))
  }
  stopifnot(file.copy(output$download,target,overwrite=FALSE))
  book <- Sys.getenv("PROTVIS_FIGURE_WORKBOOK")
  session$setInputs(embed=TRUE)
  expected <- c("Fig4C-H_QC.pdf","Fig5D_GSEA.csv","Fig5E_GSEA.pdf","Fig5F_GSEA.pdf",
                "FigS2C_KEGG.pdf","FigS3_GSEA.pdf","Panels.txt")
  if (requireNamespace("umap", quietly=TRUE)) expected <- c(expected,"Fig4I_UMAP.pdf")
  if(nzchar(book)) {
    session$setInputs(supplement=data.frame(name=basename(book),datapath=book,size=file.size(book)))
    expected <- c(expected,"FigS4_pathway.pdf","FigS5_pathway.pdf","FigS6_p.csv",
                  "FigS6_metabolites.pdf","Fig6_S7_traits.pdf","Traits_summary.csv")
  }
  cat(output$panel_status,"\n")
  archive <- output$figures
  stopifnot(all(expected %in% utils::unzip(archive,list=TRUE)$Name))
  dest <- Sys.getenv("PROTVIS_FIGURE_OUTPUT")
  if(nzchar(dest)) stopifnot(file.copy(archive,dest,overwrite=FALSE))
  session$setInputs(source="upload")
  stopifnot(is.null(result()))
})
if (nzchar(Sys.getenv("PROTVIS_REFERENCE")) || file.exists("../reference/Supplemental_Tables(5).xlsx")) {
  source("dev/publication/check.R")
} else message("Bundled workflow passed. Workbook comparisons skipped (set PROTVIS_REFERENCE).")
