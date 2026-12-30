test_that("Figure 4D ranks the six verified precursor channels independently", {
  curves <- .pv_figure4d_curves()
  expect_identical(as.integer(table(curves$curve)),
                   c(9498L, 9859L, 9872L, 6644L, 9613L, 9321L))
  expect_equal(curves$cumulative[curves$rank == 1000L],
               c(0.7668995, 0.7614181, 0.7406009, 0.8260439, 0.7698418, 0.7822215),
               tolerance = 1e-6)
  for (channel in split(curves, curves$curve)) {
    expect_identical(channel$rank, seq_len(nrow(channel)))
    expect_true(all(diff(channel$cumulative) >= 0))
    expect_equal(tail(channel$cumulative, 1L), 1)
  }
  expect_error(.pv_figure4d_curves(tempfile()), "Figure 4D MS1 data missing")
})

test_that("Automatic recognizes restored B73/Y12 matrices without the import flag", {
  d <- .pv_reporters()
  corrected <- .pv_stage(d, "noise_correction", list())
  restored <- .pv_set_matrix(corrected, corrected$analysis_results$noise_correction$corrected)
  restored$metadata$reporter_example <- NULL
  restored$analysis_results <- list()
  expect_true(.pv_figure4d_source(restored))
  state <- shiny::reactiveValues(dataset = restored, workdir = tempdir())
  shiny::testServer(overview_server, args = list(shared_state = state), {
    session$setInputs(cum_source = "auto", cum_mode = "accession")
    session$setInputs(load_data = 1)
    expect_null(rv$cum_curves)
    session$setInputs(run_cum_abundance = 1)
    expect_identical(rv$cum_curves, .pv_figure4d_curves())
    session$setInputs(cum_source = "active")
    expect_null(rv$cum_curves)
    session$setInputs(run_cum_abundance = 2)
    expect_true(nrow(rv$cum_curves) > 0)
    expect_false(any(rv$cum_curves$type == "precursor"))
  })

  # A matching design alone must not borrow published intensities.
  other <- list(expression_data = as.matrix(restored$expression_data))
  rownames(other$expression_data)[1] <- "unrelated"
  expect_true(is.na(.pv_figure4d_source(other)))
  colnames(other$expression_data) <- paste0("sample", 1:30)
  expect_false(.pv_figure4d_source(other))
})

test_that("the exact reporter values are required even when the import flag is present", {
  d <- .pv_reporters()
  expect_true(.pv_figure4d_source(d))
  m <- as.matrix(d$expression_data)
  i <- which(is.finite(m))[1]
  m[i] <- m[i] * 2
  d$expression_data <- as.data.frame(m)
  expect_true(is.na(.pv_figure4d_source(d)))
})

test_that("active abundance uses the active matrix and never guesses its scale", {
  m <- matrix(c(2,4,8,16),2)
  d <- list(expression_data = m, metadata = list(expression_scale = "linear"),
    analysis_results = list(noise_correction = list(corrected = m * 100)))
  expect_equal(as.numeric(.pv_cum_active_matrix(d)), as.numeric(m))
  d$metadata$expression_scale <- "unknown"
  expect_error(.pv_cum_active_matrix(d), "unknown")
  expect_equal(as.numeric(.pv_cum_active_matrix(d,"log2")), as.numeric(2^m))
  d$metadata$expression_scale <- "standardized"
  expect_error(.pv_cum_active_matrix(d,"linear"), "standardized")
  d$metadata$expression_scale <- "log2"
  d$analysis_results$normalization <- list(method = "median_shift_baseline")
  expect_error(.pv_cum_active_matrix(d), "normalized")
})
