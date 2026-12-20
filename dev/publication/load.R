# Source only the modules needed for the standalone integration runner.
for (module in c("data_source_parsers", "protvis_import", "missing_value", "MaxQuant",
                 "maxquant_preprocessing_defaults", "correct_noise", "DEP_analysis",
                 "protvis_dataset", "protvis_pipeline", "protvis_analysis_scale",
                 "protvis_architecture", "protvis_runs_v4", "publication_rank", "publication_rng", "publication")) {
  source(file.path("R", paste0(module, ".R")), local = TRUE)
}
source("R/publication_ui.R", local = TRUE)
source("R/publication_support.R",local=TRUE)
for (module in c("project_abundance","publication_panels","publication_export"))
  source(file.path("R",paste0(module,".R")),local=TRUE)
