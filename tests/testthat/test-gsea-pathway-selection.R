test_that("GSEA selects KEGG entries by ID without falling back to map00940", {
  catalog <- .protvis_gsea_catalog()
  terms <- c("map00940", "M00039", "M00137", "map02010")
  expect_true(all(terms %in% catalog$choices))
  ids <- unique(catalog$background$GENE)
  ranks <- stats::setNames(seq_along(ids), ids)
  for (term in terms) {
    selected <- .protvis_gsea_kegg_pathway(catalog$background, ranks, term)
    expect_identical(selected$term, term)
    expect_setequal(selected$pathway_genes,
                    catalog$background$GENE[catalog$background$TERM == term])
  }
  expect_error(.protvis_gsea_kegg_pathway(catalog$background, ranks, "missing"),
               "Unknown KEGG pathway")
})

test_that("multiple GSEA curves retain their comparison and pathway identities", {
  results <- lapply(names(.pf_terms), function(term) {
    list(metadata = data.frame(Comparison = "Shoot_VE-V2", Pathway = .pf_terms[[term]]))
  })
  names(results) <- paste("Shoot_VE-V2", names(.pf_terms), sep = " / ")
  summary <- .protvis_gsea_combined_summary(results)
  expect_identical(summary$Comparison, rep("Shoot_VE-V2", 3))
  expect_identical(summary$Pathway, unname(.pf_terms))
})

test_that("study GSEA pairs stages without mixing in recalculated results", {
  stages <- c("Shoot_VE-V2", "Shoot_V4-V8")
  full <- paste0("B73_", stages, "_vs_Y12_", stages)
  expect_identical(.protvis_gsea_stage(full), stages)
  wrong <- "B73_Shoot_VE-V2_vs_Y12_Shoot_V4-V8"
  expect_identical(.protvis_gsea_stage(wrong), wrong)
  results <- list()
  for (st in rev(stages)) for (term in names(.pf_terms)) {
    results[[paste(st, term)]] <- list(
      archive = list(stage = st, term = term, study = TRUE, pathway = .pf_terms[[term]]),
      fgsea_result = data.frame(size = 2L, ES = -.45, NES = -1.31, pval = .00616),
      rank_tbl = data.frame(position = 1:5, rank_metric = 2:-2,
                            in_pathway = c(TRUE,FALSE,FALSE,TRUE,FALSE),
                            running_ES = c(.1,0,-.45,-.1,0)))
  }
  expect_null(.protvis_gsea_summary_panel(results[-1]))
  results$other <- results[[1]]
  results$other$archive$study <- FALSE
  tab <- .protvis_gsea_summary_panel(results)
  expect_identical(tab$stage, rep(stages, 3))
  expect_identical(.pf_gsea_p(c(.006159877,.01029979,.049439,.032679)),
                   c("0.0062","0.0103","0.049","0.033"))
  pages <- .protvis_gsea_pages(results)
  expect_identical(unname(lengths(pages)), c(2L,2L,2L,1L))
  expect_identical(names(pages[[1]]), stages)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  .pf_draw_table(tab)
  for (page in pages) .pf_gsea_plot(page, isTRUE(page[[1]]$archive$study))
})

test_that("study ranking preserves both directions for the two Shoot stages", {
  skip_if_not_installed("impute")
  d <- .pv_reporters()
  for (stage in c("noise_correction", "transformation", "imputation", "normalization")) {
    d <- .pv_stage(d, stage, .pv_defaults(d, stage, list()))
  }
  stages <- c("Shoot_VE-V2", "Shoot_V4-V8")
  keys <- paste0("B73_", stages, "_vs_Y12_", stages)
  study <- .protvis_gsea_study_input(d, keys)
  sets <- .pv_pub_sets(.pv_study_paths()[3L])
  es <- vapply(c("map00940", "M00039", "M00137"), function(term) {
    vapply(stages, function(st) {
      item <- .protvis_gsea_study_item(study, st, term, sets, draws = 0L)
      expect_true(all(diff(item$rank_tbl$rank_metric) <= 0))
      item$fgsea_result$ES
    }, numeric(1))
  }, numeric(2))
  expect_equal(round(as.numeric(es), 3), c(.302, .304, -.452, -.431, -.479, -.505))
})
