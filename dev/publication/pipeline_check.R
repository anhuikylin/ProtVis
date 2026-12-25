# From the repository root, set PROTVIS_REFERENCE to the matching workbook.
source("dev/publication/load.R")
for (n in c("protvis_checkpoint","protvis_workflow_status","project_recovery",
            "integrated_analysis","app_config","protvis_workflow_ui","protvis_qc_dashboard",
            "zzzz_normalization_methods","zzzzz_pipeline_normalization"))
  source(file.path("R",paste0(n,".R")))
directory <- tempfile("pipeline-")
dir.create(directory)
d <- run_protvis_pipeline(.pv_reporters(),checkpoint_dir=directory,stop_on_error=TRUE)
stopifnot(all(vapply(d$process_info$history,function(e) e$status!="error",logical(1))))
x <- .pv_active_export(d)
stopifnot(identical(as.integer(x$S9$total),c(3602L,3666L,3805L,3735L,3729L)),
          nrow(x$significant)==32L, length(x$GSEA)==2L,
          nrow(d$analysis_results$dimensionality_reduction$embedding)==30L)
if (nzchar(Sys.getenv("PROTVIS_REFERENCE"))) {
  Sys.setenv(PROTVIS_OUTPUT=file.path(directory,"check.zip"))
  .pv_pub_export(x,Sys.getenv("PROTVIS_OUTPUT"))
  source("dev/publication/check.R")
}
