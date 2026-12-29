test_that("DEP plot selection is local to each comparison and preserves counts", {
  result <- data.frame(
    ID = letters[1:4], logFC = c(2, 0, -2, 3),
    P.Value = c(.01, .9, .01, .01), adj.P.Val = c(.02, .9, .02, .02),
    regulation = c("Upregulated", "Not significant", "Downregulated", "Upregulated")
  )
  expect_identical(.protvis_dep_count_plot(result)$data$Protein_number, c(2L, 1L, 1L))
  state <- shiny::reactiveValues()
  shiny::testServer(.protvis_dep_base_server, args = list(shared_state = state), {
    session$flushReact()
    rv$compare_data <- data.frame(Group1 = c("A", "B"), Group2 = c("C", "D"))
    rv$dep_results <- list(A_vs_C = result, B_vs_D = result)
    rv$dep_has_run <- TRUE
    rv$dep_ready <- TRUE
    session$flushReact()
    expect_match(output$dynamic_dep_tabs$html, 'value="bar" checked')
    session$flushReact()
    bar <- output$dep_plot_1$src
    other <- output$dep_plot_2$src
    expect_true(nzchar(bar))
    session$setInputs(dep_plot_type_1 = "volcano")
    expect_false(identical(output$dep_plot_1$src, bar))
    expect_identical(output$dep_plot_2$src, other)
    expect_identical(rv$dep_results$A_vs_C, result)
  })
})
