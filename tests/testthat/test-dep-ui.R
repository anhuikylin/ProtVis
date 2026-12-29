test_that("volcano omits invalid probabilities without changing DEP classifications", {
  x <- data.frame(logFC = 1:7, P.Value = c(0, .05, NA, Inf, NaN, -1, 1.2),
                  regulation = "Not significant")
  params <- list(p_metric = "P.Value", fdr = .05, logfc = 1)
  plot <- .protvis_dep_volcano_plot(x, params, "red", "blue", "grey")
  expect_identical(plot$data$.plot_p, c(.Machine$double.xmin, .05))
  expect_identical(plot$data$P.Value, c(0, .05))
  expect_equal(nrow(x), 7L)
})

test_that("DEP heatmaps handle missing matches, zero variance and singleton axes", {
  x <- data.frame(ID = c("A", "B"), logFC = c(2, -2), P.Value = c(.01, .02),
                  regulation = c("Upregulated", "Downregulated"))
  m <- matrix(c(1, 2, 1, 3), 2, dimnames = list(x$ID, c("s1", "s2")))
  prepare <- function(samples, top = 10) .protvis_dep_heatmap_matrix(x, m, samples, "P.Value", top)
  expect_equal(nrow(prepare(colnames(m), 1)), 1L)
  expect_true(all(prepare(colnames(m))["A", ] == 0))
  expect_true(all(prepare("s1") == 0))
  expect_length(prepare("absent"), 0)
  x$regulation <- "Not significant"
  expect_length(prepare(colnames(m)), 0)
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
