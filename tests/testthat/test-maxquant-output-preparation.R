testthat::test_that("MaxQuant output preparation reports independent flags and unique removal", {
  raw <- data.frame(
    `Protein IDs` = paste0("P", 1:6),
    `Only identified by site` = c("+", "", "+", "", "", ""),
    Reverse = c("", "+", "+", "", "", ""),
    `Potential contaminant` = c("", "", "", "+", "+", ""),
    S1 = 1:6,
    S2 = 11:16,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  report <- .protvis_maxquant_filter_report(
    raw, c("site", "reverse", "contaminant")
  )
  testthat::expect_identical(
    report$Metric,
    c(
      "Before filtering",
      "Only identified by site",
      "Reverse",
      "Potential contaminant",
      "Unique rows removed",
      "After filtering"
    )
  )
  testthat::expect_equal(report$Count, c(6, 2, 2, 2, 5, 1))

  parsed <- .protvis_parse_maxquant(
    raw, c("site", "reverse", "contaminant")
  )
  testthat::expect_equal(nrow(parsed$expression), 1L)
  testthat::expect_identical(parsed$expression$ID, "P6")
})

testthat::test_that("MaxQuant staging preserves the original flag table", {
  raw <- data.frame(
    `Protein IDs` = c("P1", "P2", "P3"),
    `Only identified by site` = c("+", "", ""),
    Reverse = c("", "+", ""),
    `Potential contaminant` = c("", "", "+"),
    S1 = c(10, 20, 30),
    S2 = c(11, 21, 31),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  parsed <- .protvis_parse_maxquant(raw, filters = character())
  object <- create_protvis_dataset(
    parsed$expression,
    metadata = list(source = "MaxQuant")
  )
  object <- .protvis_attach_maxquant_preparation(
    object, raw, filename = "proteinGroups.txt"
  )

  testthat::expect_equal(nrow(object$expression_data), 3L)
  testthat::expect_identical(
    object$other_files$maxquant_preparation$raw_table,
    raw
  )
  testthat::expect_true(object$metadata$maxquant_filter_pending)
  testthat::expect_equal(object$metadata$raw_rows, 3L)
  testthat::expect_equal(object$metadata$removed_rows, 0L)
})

testthat::test_that("bundled MaxQuant output removes 389 unique flagged rows", {
  path <- protvis_builtin_data_path()
  testthat::skip_if_not(file.exists(path))

  raw <- protvis_read_table(
    path, filename = "MaxQuant_output.xlsx"
  )
  testthat::expect_equal(nrow(raw), 12689L)
  testthat::expect_equal(ncol(raw), 34L)
  testthat::expect_identical(names(raw)[11], "B73_Root_VE_3")
  testthat::expect_identical(names(raw)[15], "B73_Root_V1.V2_2")
  testthat::expect_true(all(c(
    "Only identified by site", "Reverse", "Potential contaminant"
  ) %in% names(raw)))

  unfiltered <- .protvis_parse_maxquant(raw, filters = character())
  testthat::expect_equal(nrow(unfiltered$expression), 12689L)

  report <- .protvis_maxquant_filter_report(
    raw, c("site", "reverse", "contaminant")
  )
  count <- stats::setNames(report$Count, report$Metric)
  testthat::expect_equal(count[["Only identified by site"]], 228)
  testthat::expect_equal(count[["Reverse"]], 184)
  testthat::expect_equal(count[["Potential contaminant"]], 48)
  testthat::expect_equal(count[["Unique rows removed"]], 389)
  testthat::expect_equal(count[["After filtering"]], 12300)

  filtered <- .protvis_parse_maxquant(
    raw, c("site", "reverse", "contaminant")
  )
  testthat::expect_equal(filtered$removed_rows, 389L)
  testthat::expect_equal(nrow(filtered$expression), 12300L)
})

testthat::test_that("reporter filters restart from verified raw flags and preserve sample order", {
  testthat::skip_if_not_installed("ProtVisDatabase", "0.1.6")
  d <- .pv_reporters()
  directory <- tempfile()
  dir.create(directory)
  state <- shiny::reactiveValues(dataset = d, workdir = directory,
                                 maxquant_raw_table = data.frame(unrelated = 1))
  flags <- c("site", "reverse", "contaminant")
  shiny::testServer(MaxQuant_server, args = list(shared_state = state), {
    session$setInputs(load_data = 1, selected_Method = flags)
    session$setInputs(report = 1)
    testthat::expect_equal(rv$filter_summary$Count, c(12689, 228, 184, 48, 389, 12300))
    session$setInputs(run_filter_unreliable = 1)
    testthat::expect_identical(state$dataset$expression_data, d$expression_data)
    session$setInputs(selected_Method = "site", run_filter_unreliable = 2)
    testthat::expect_equal(nrow(state$dataset$expression_data), 12461)
    session$setInputs(load_data = 2)
    session$setInputs(selected_Method = flags, run_filter_unreliable = 3)
    testthat::expect_identical(state$dataset$expression_data, d$expression_data)
    testthat::expect_identical(state$dataset$sample_info, d$sample_info)
    testthat::expect_identical(names(rv$expression_matrix_filtered)[-1], d$sample_info$sample_id)
    testthat::expect_equal(state$dataset$metadata$removed_rows, 389)
    state$dataset <- d
    session$setInputs(selected_Method = "site", run_filter_unreliable = 4)
    testthat::expect_identical(state$dataset, d)
  })
  unlink(directory, recursive = TRUE)
})
