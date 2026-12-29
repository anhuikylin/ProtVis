testthat::test_that("previous DEP GSEA defaults to moderated t ranking", {
  dep <- data.frame(
    ID = paste0("P", 1:8),
    logFC = c(1, -1, 0.5, -0.5, 2, -2, 0.2, -0.2),
    t = c(8, -7, 6, -5, 4, -3, 2, -1),
    P.Value = c(1e-5, 1e-4, 0.001, 0.002, 0.01, 0.02, 0.2, 0.3),
    adj.P.Val = c(1e-4, 1e-3, 0.01, 0.02, 0.05, 0.08, 0.4, 0.5),
    Group1 = "B73_Root_VE",
    Group2 = "Y12_Root_VE",
    stringsAsFactors = FALSE
  )

  ranked <- ProtVis:::.protvis_gsea_prepare_dep_rank(
    dep,
    rank_metric = "t",
    filter_mode = "all"
  )

  testthat::expect_identical(
    names(ranked$rank_vector),
    paste0("P", c(1, 3, 5, 7, 8, 6, 4, 2))
  )
  testthat::expect_equal(
    unname(ranked$rank_vector),
    c(8, 6, 4, 2, -1, -3, -5, -7)
  )
  testthat::expect_equal(ranked$n_after_filter, 8L)
})


testthat::test_that("custom previous DEP filters are optional and explicit", {
  dep <- data.frame(
    ID = paste0("P", 1:5),
    logFC = c(2, 1.5, 0.2, -1.8, -0.1),
    t = c(5, 4, 3, -6, -2),
    P.Value = c(0.001, 0.02, 0.5, 0.003, 0.7),
    adj.P.Val = c(0.01, 0.04, 0.8, 0.02, 0.9),
    stringsAsFactors = FALSE
  )

  all_ranked <- ProtVis:::.protvis_gsea_prepare_dep_rank(
    dep,
    rank_metric = "t",
    filter_mode = "all"
  )
  filtered <- ProtVis:::.protvis_gsea_prepare_dep_rank(
    dep,
    rank_metric = "t",
    filter_mode = "custom",
    p_metric = "adj.P.Val",
    p_cutoff = 0.05,
    abs_logfc = 1
  )

  testthat::expect_equal(length(all_ranked$rank_vector), 5L)
  testthat::expect_identical(
    sort(names(filtered$rank_vector)),
    c("P1", "P2", "P4")
  )
})


testthat::test_that("Root_VE is the default focus among multiple comparisons", {
  comparisons <- c(
    "B73_Root_V4_vs_Y12_Root_V4",
    "B73_Leaf_VE.V1.V2_vs_Y12_Leaf_VE.V1.V2",
    "B73_Root_VE_vs_Y12_Root_VE",
    "B73_Root_V1.V2_vs_Y12_Root_V1.V2"
  )
  testthat::expect_identical(
    ProtVis:::.protvis_gsea_rootve_comparison(comparisons),
    "B73_Root_VE_vs_Y12_Root_VE"
  )
})


testthat::test_that("archived DEP provenance is detected for exact reproduction", {
  dep <- data.frame(
    ID = "P1",
    logFC = 1,
    t = 2,
    P.Value = 0.01,
    adj.P.Val = 0.02,
    analysis_mode = "archived",
    protein_universe = "archived_any_detected",
    matrix_source = "Step6_data_normalization",
    test_method = "archived_eBayes",
    stringsAsFactors = FALSE
  )
  status <- ProtVis:::.protvis_gsea_dep_compatibility(dep)
  testthat::expect_true(status$exact)

  dep$analysis_mode <- "recommended"
  status2 <- ProtVis:::.protvis_gsea_dep_compatibility(dep)
  testthat::expect_false(status2$exact)
})


testthat::test_that("GSEA reproduction layout exposes compact controls and focus metadata", {
  ui_source <- paste(
    deparse(ProtVis::gsea_ui),
    collapse = "\n"
  )

  testthat::expect_match(
    ui_source,
    "dep_root_only",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    "dep_selected_count",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    "archive_metadata_ui",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    "navset_card_tab",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    'height = "auto"',
    fixed = TRUE
  )
})


testthat::test_that("exact Root_VE figure source remains distinct from loaded DEP recalculation", {
  exact <- ProtVis:::.protvis_gsea_prepare_archived()

  testthat::expect_equal(nrow(exact$rank_tbl), 6905L)
  testthat::expect_equal(sum(exact$rank_tbl$in_pathway), 196L)
  testthat::expect_equal(exact$extreme_position, 6202L)
  testthat::expect_equal(
    exact$extreme_es,
    -0.3984104,
    tolerance = 1e-6
  )

  ui_source <- paste(
    deparse(ProtVis::gsea_ui),
    collapse = "\n"
  )
  testthat::expect_match(
    ui_source,
    "archive_reproduction_source",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    "Study reproduction (B73/Y12)",
    fixed = TRUE
  )
  testthat::expect_match(
    ui_source,
    "Recalculate from loaded DEP",
    fixed = TRUE
  )
})

test_that("GSEA clears stale rankings on DEP and project changes, but not on export", {
  fits <- list(A_vs_B = data.frame(ID = "p1", logFC = 1, t = 2))
  state <- shiny::reactiveValues(dataset = list(expression_data = matrix(1),
    analysis_results = list(DEP = list(results = fits))), dep_results = fits)
  shiny::testServer(gsea_server, args = list(shared_state = state), {
    session$flushReact()
    session$setInputs(load_previous_dep = 1)
    expect_identical(previous_dep_val()$results, fits)
    state$dataset$analysis_results$export <- TRUE
    session$flushReact()
    expect_identical(previous_dep_val()$results, fits)
    state$dataset$analysis_results$DEP$results[[1]]$t <- -2
    session$flushReact()
    expect_length(previous_dep_val()$results, 0)
    session$setInputs(load_previous_dep = 2)
    expect_equal(previous_dep_val()$results[[1]]$t, -2)
    session$setInputs(analysis_mode = "archived", archive_reproduction_source = "figure_archive",
                      archive_pathway = "map00940", dep_comparisons = character())
    session$setInputs(run = 1)
    expect_null(saved_run())
    state$dataset <- list(expression_data = matrix(2))
    session$flushReact()
    expect_length(previous_dep_val()$results, 0)
    expect_error(load_previous_dep_results(), "No previous DEP")
  })
})
