test_that("DEP result panels retain per-comparison bar/volcano controls and shared export", {
  src <- paste(deparse(.protvis_dep_base_server), collapse = "\n")
  expect_match(src, "dep_plot_type_", fixed = TRUE)
  expect_match(src, 'selected = "bar"', fixed = TRUE)
  expect_match(src, "comparison_plot()", fixed = TRUE)
  expect_match(src, "draw_heatmap(mat)", fixed = TRUE)
  expect_match(src, "heatmap_show_colnames_", fixed = TRUE)
})

test_that("DEP heatmap handles zero, singleton and constant dimensions", {
  result <- data.frame(ID = c("a","b"), logFC = c(2,-2),
    P.Value = c(.01,.02), regulation = c("Upregulated","Downregulated"))
  source <- matrix(c(1,2,1,2), 2, dimnames = list(c("a","b"), c("S1","S2")))
  info <- data.frame(sample_id = c("S1","S2"), group = c("A","B"))
  expect_equal(dim(.protvis_dep_heatmap_matrix(result[FALSE,], "P.Value", 100, source, info, "A","B")), c(0L,2L))
  mat <- .protvis_dep_heatmap_matrix(result[1,], "P.Value", 100, source, info, "A","B")
  expect_equal(dim(mat), c(1L,2L))
  expect_true(all(mat == 0))
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({grDevices::dev.off(); unlink(path)})
  expect_no_error(.protvis_dep_draw_heatmap(mat))
  expect_no_error(.protvis_dep_draw_heatmap(matrix(0,2,1)))
  expect_no_error(.protvis_dep_draw_heatmap(matrix(0,1,1)))
})

test_that("volcano excludes invalid p values without altering genuine zero or tiny values", {
  d <- data.frame(logFC = 1:8, P.Value = c(0,.1,NA,NaN,Inf,-1,1.2,1e-320),
                  regulation = "Not significant")
  p <- .protvis_dep_volcano_plot(d, list(p_metric = "P.Value", fdr = .05, logfc = 1),
                                 "red", "blue", "grey")$data
  expect_identical(p$logFC, c(1L,2L,8L))
  expect_equal(p$.plot_p[[1]], .Machine$double.xmin)
  expect_identical(p$.plot_p[[3]], 1e-320)
  expect_identical(d$P.Value[[1]], 0)
})
test_that("single-protein heatmap renders and downloads through the same module", {
  state <- shiny::reactiveValues()
  shiny::testServer(DEP_analysis_server, args = list(shared_state = state), {
    session$flushReact()
    rv$compare_data <- data.frame(Group1 = "A", Group2 = "B")
    rv$sample_info <- data.frame(sample_id = c("s1", "s2"), group = c("A", "B"))
    rv$dep_analysis_matrix <- matrix(c(1, 2), 1, dimnames = list("P", c("s1", "s2")))
    rv$dep_results <- list(A_vs_B = data.frame(ID = "P", logFC = 2, P.Value = .01,
      adj.P.Val = .02, regulation = "Upregulated"))
    rv$dep_has_run <- rv$dep_ready <- TRUE
    session$flushReact()
    expect_true(nzchar(output$heatmap_1$src))
    expect_identical(readChar(output$download_heatmap_1, 4), "%PDF")
  })
})
