test_that("Overview loads project checkpoints without replacing the active analysis", {
  directory <- tempfile("preview-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  dataset <- create_protvis_dataset(
    data.frame(ID = c("p1", "p2", "p3"), A = 1:3, B = 2:4),
    sample_info = data.frame(sample_id = c("A", "B"), group = c("a", "b"))
  )
  for (stage in c("import", "noise_correction", "transformation",
                  "imputation", "normalization")) {
    dataset <- .pv_snapshot(dataset, directory, stage)
  }
  dataset$metadata$preview_marker <- "active"
  state <- shiny::reactiveValues(workdir = directory, dataset = dataset)
  shiny::testServer(overview_server, args = list(shared_state = state), {
    session$flushReact()
    for (click in 1:2) {
      session$setInputs(load_data = click)
      expect_true(rv$load_success)
      expect_false(is.null(rv$transformed_matrix))
      expect_false(is.null(rv$imputed_matrix))
      expect_false(is.null(rv$normalized_matrix))
      expect_identical(state$dataset$metadata$preview_marker, "active")
    }
  })
})
