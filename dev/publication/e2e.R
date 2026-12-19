# Rscript --vanilla dev/publication/e2e.R from the repository root
source("dev/publication/load.R")
target <- Sys.getenv("PROTVIS_OUTPUT","publication_results.zip")
if (file.exists(target)) stop("Choose a new PROTVIS_OUTPUT path.")
if (!nzchar(Sys.getenv("PROTVIS_STUDY_DIR")))
  Sys.setenv(PROTVIS_STUDY_DIR=normalizePath("../inputs",mustWork=TRUE))
shiny::testServer(.pv_pub_server, {
  session$setInputs(source="upload",nulls=TRUE,view="counts",run=0)
  session$setInputs(run=1)
  stopifnot(grepl("Provide all three",output$status))
  session$setInputs(source="study")
  session$setInputs(run=2)
  cat(output$status,"\n")
  stopifnot(startsWith(output$status,"Completed."), nrow(result()$S9)==5L)
  for (view in c("counts","pca","curves")) {
    session$setInputs(view=view)
    stopifnot(!is.null(output$plot))
  }
  stopifnot(file.copy(output$download,target,overwrite=FALSE))
  session$setInputs(source="upload")
  stopifnot(is.null(result()))
})
source("dev/publication/check.R")
