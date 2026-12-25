test_that("Figure 2 raw-to-mzML converter validates vendor formats and builds reproducible commands", {
  det <- protvis_detect_raw_converter()
  expect_true(is.list(det))
  expect_true("available" %in% names(det))

  plan_raw <- protvis_convert_raw_to_mzml(
    input_files = c("sample1.raw", "sample2.raw"),
    output_dir = tempdir(),
    converter = "ThermoRawFileParser",
    dry_run = TRUE
  )
  expect_identical(plan_raw$status, "planned")
  expect_identical(plan_raw$converter, "ThermoRawFileParser")
  expect_equal(length(plan_raw$output_files), 2L)
  expect_true(all(grepl("\\.mzML$", plan_raw$output_files)))

  plan_bruker <- protvis_convert_raw_to_mzml(
    input_files = c("run1.d", "run2.wiff"),
    output_dir = tempdir(),
    converter = "msconvert",
    dry_run = TRUE
  )
  expect_identical(plan_bruker$status, "planned")
  expect_identical(plan_bruker$converter, "msconvert")
  expect_true(all(grepl("--mzML", plan_bruker$commands, fixed = TRUE)))

  expect_error(
    protvis_convert_raw_to_mzml("invalid.txt", tempdir(), dry_run = TRUE),
    "Unsupported raw input extension"
  )
})

test_that("Figure 3B three-mode workflow recovery (Resume, Inspect, Revise) works end-to-end", {
  td <- tempfile("protvis_recovery_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  expr <- data.frame(
    ID = paste0("ZmProt", seq_len(20)),
    G1_1 = c(100, 120, NA, 80, 95, 110, 130, 140, 90, 85, 200, 210, 190, 180, 175, 160, 150, 145, 135, 125),
    G1_2 = c(105, 118, 70, 82, 92, 115, 128, 138, 88, 87, 198, 215, 195, 178, 170, 162, 148, 142, 138, 122),
    G2_1 = c(200, 230, 150, 165, 190, 220, 250, 260, 180, 170, 100, 105, 95, 90, 88, 80, 75, 72, 68, 62),
    G2_2 = c(205, 228, 155, 160, 188, 225, 248, 255, 182, 172, 102, 108, 92, 88, 85, 82, 78, 70, 65, 60),
    check.names = FALSE
  )
  si <- data.frame(
    sample_id = c("G1_1", "G1_2", "G2_1", "G2_2"),
    group = c("B73", "B73", "Y12", "Y12"),
    stringsAsFactors = FALSE
  )
  ds <- create_protvis_dataset(expr, sample_info = si)

  partial <- run_protvis_pipeline(
    ds,
    stages = c("noise_correction", "transformation"),
    params = list(
      noise_correction = list(max_missing = 0.5),
      transformation = list(method = "log2")
    ),
    checkpoint_dir = td
  )
  cps <- list_protvis_checkpoints(td)
  expect_true(nrow(cps) >= 2L)

  resumed <- resume_protvis_pipeline(
    partial,
    stages = c("noise_correction", "transformation", "imputation", "normalization"),
    params = list(
      imputation = list(method = "median"),
      normalization = list(method = "median")
    ),
    checkpoint_dir = td
  )
  expect_false(any(is.na(resumed$expression_data)))

  inspected <- restore_protvis_checkpoint(td, stage = "transformation")
  expect_true(any(is.na(inspected$expression_data)))
  expect_false(any(is.na(resumed$expression_data)))

  revised <- rerun_protvis_downstream(
    resumed,
    from_stage = "imputation",
    params = list(
      imputation = list(method = "min"),
      normalization = list(method = "zscore")
    ),
    checkpoint_dir = td
  )
  expect_s4_class(revised, "ProtVis_dataset")
  expect_false(any(is.na(revised$expression_data)))
})

test_that("Figure 1 Multi-Omics Integrator supports Transcriptomics, Metabolomics, Genomics, and Epigenomics", {
  expr <- data.frame(
    ID = paste0("G", 1:10),
    S1 = c(10, 12, 14, 16, 18, 20, 22, 24, 26, 28),
    S2 = c(11, 13, 15, 17, 19, 21, 23, 25, 27, 29),
    S3 = c(20, 18, 16, 14, 12, 10, 8, 6, 4, 2),
    S4 = c(21, 19, 17, 15, 13, 11, 9, 7, 5, 3),
    check.names = FALSE
  )
  ds <- create_protvis_dataset(expr)

  for (layer in c("Transcriptomics", "Genomics", "Epigenomics")) {
    ext <- data.frame(
      Gene = paste0("G", 1:10),
      S1 = seq(1, 10), S2 = seq(2, 11), S3 = seq(10, 1), S4 = seq(11, 2),
      stringsAsFactors = FALSE
    )
    res <- integrate_multi_omics_table(ds, ext, omics_type = layer)
    expect_identical(res$omics_type, layer)
    expect_identical(res$mode, "feature_match")
    expect_equal(nrow(res$integrated_table), 10L)
    expect_true("CrossOmics_r" %in% names(res$integrated_table))
  }

  metab <- data.frame(
    Metabolite = c("Quercetin", "Rutin", "Kaempferol", "Lignin_G"),
    S1 = c(5, 8, 12, 20),
    S2 = c(6, 9, 11, 22),
    S3 = c(18, 15, 4, 5),
    S4 = c(19, 14, 3, 6),
    stringsAsFactors = FALSE
  )
  res_m <- integrate_multi_omics_table(ds, metab, omics_type = "Metabolomics")
  expect_identical(res_m$mode, "sample_correlation")
  expect_true(nrow(res_m$integrated_table) > 0L)
  expect_true(all(c("Protein", "OmicsFeature", "r", "pvalue", "padj") %in% names(res_m$integrated_table)))
})
