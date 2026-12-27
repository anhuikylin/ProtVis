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
