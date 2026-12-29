test_that("Release data exports the native ProtVis_dataset without changing values", {
  d <- create_protvis_dataset(data.frame(ID = c("p1","p2"), S1 = c(1.25,2), S2 = c(4,NA)))
  directory <- tempfile(); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  .protvis_save_stage_dataset(d, file.path(directory, "Step6_data_normalization.rda"))
  state <- shiny::reactiveValues(workdir = directory)
  shiny::testServer(release_data_server, args = list(shared_state = state), {
    session$flushReact()
    session$setInputs(load_files = 1, output_format = "csv",
                      selected_rda = "Step6_data_normalization.rda")
    session$setInputs(export_btn = 1)
  })
  csv <- file.path(directory, "Step6_data_normalization", "ProtVis_dataset.csv")
  expect_true(file.exists(csv))
  expect_equal(read.csv(csv, check.names = FALSE), protvis_expression_matrix(d))
})
