test_that("the study comparison preset retains all five exact group names", {
  canonical <- .pv_pub_design()
  expected <- .protvis_dep_paper_pairs()
  expect_identical(.protvis_dep_paper_pairs(canonical$group, canonical), expected)

  legacy <- canonical
  legacy$group <- sub("_Shoot_", "_Leaf_", legacy$group, fixed = TRUE)
  legacy$group <- sub("Root_V1-V2", "Root_V1.V2", legacy$group, fixed = TRUE)
  legacy$group <- sub("Leaf_VE-V2", "Leaf_VE.V1.V2", legacy$group, fixed = TRUE)
  legacy$group <- sub("Leaf_V4-V8", "Leaf_V4.V6.V8", legacy$group, fixed = TRUE)
  pairs <- .protvis_dep_paper_pairs(legacy$group, legacy)
  expect_equal(nrow(pairs), 5L)
  expect_true(all(unlist(pairs) %in% legacy$group))
  expect_identical(pairs$Group1[3], "B73_Root_V4")

  short <- canonical
  short$group <- sub("Root_V1-V2", "Root_V2", short$group, fixed = TRUE)
  short$group <- sub("Shoot_VE-V2", "Leaf_VE", short$group, fixed = TRUE)
  short$group <- sub("Shoot_V4-V8", "Leaf_V4", short$group, fixed = TRUE)
  pairs <- .protvis_dep_paper_pairs(short$group, short)
  expect_equal(nrow(pairs), 5L)
  expect_identical(pairs$Group1,
                   paste0("B73_", c("Root_VE","Root_V2","Root_V4","Leaf_VE","Leaf_V4")))
  # Short names on unrelated data are not treated as pooled study stages.
  expect_null(.protvis_dep_paper_pairs(short$group))
  bad <- short
  bad$channel[1] <- bad$channel[2]
  expect_null(.protvis_dep_paper_pairs(bad$group, bad))
  expect_null(.protvis_dep_paper_pairs(c(canonical$group, "B73_Root_V1.V2")))
})

test_that("explicit Welch is never silently changed to queued limma", {
  expect_true(.pv_validate_contrast_method("welch"))
  expect_error(.pv_validate_contrast_method("welch", has_queue = TRUE), "Welch supports one")
  expect_error(.pv_validate_contrast_method("welch", has_csv = TRUE), "Welch supports one")
  expect_true(.pv_validate_contrast_method("limma", has_queue = TRUE))
  expect_true(.pv_validate_contrast_method("auto", has_queue = TRUE))
})
