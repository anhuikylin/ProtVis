test_that("conversion maps samples and rejects colliding or existing input paths", {
  root <- tempfile(); dir.create(root)
  raw <- file.path(root, "raw files"); dir.create(raw)
  file.create(file.path(raw, c("sample one.raw", "sample two.raw")))
  info <- data.frame(sample_id = c("A", "B"), raw_file = c("sample one.raw", "sample two.raw"))
  plan <- .protvis_conversion_plan(info, raw, file.path(root, "mzML output"))
  expect_equal(basename(plan$output), c("sample one.mzML", "sample two.mzML"))
  expect_equal(plan$sample_id, info$sample_id)
  expect_error(.protvis_conversion_plan(info, raw, raw), "separate")
  info$raw_file[2] <- "missing.raw"
  expect_error(.protvis_conversion_plan(info, raw, file.path(root, "out")), "Missing")
})

test_that("native argv preserves spaces and shell metacharacters literally", {
  exe <- tempfile(); file.create(exe)
  cmd <- .protvis_conversion_command("/raw data/a;echo.raw", "/out data/a.mzML",
                                     "native", exe, "vendor", NULL)
  expect_equal(cmd$args[1], "/raw data/a;echo.raw")
  expect_true("peakPicking vendor 1-" %in% cmd$args)
  expect_false(any(grepl("polarity|msLevel", cmd$args)))
  expect_error(.protvis_conversion_command("a.raw", "a.mzML", "native", exe, "invalid", NULL))
})

test_that("validation rejects empty, malformed and MS1-only mzML", {
  skip_if_not_installed("XML")
  path <- tempfile(fileext = ".mzML")
  expect_false(.protvis_conversion_valid(path))
  writeLines("broken", path); expect_false(.protvis_conversion_valid(path))
  writeLines('<mzML><spectrum><cvParam accession="MS:1000511" value="1"/></spectrum></mzML>', path)
  expect_false(.protvis_conversion_valid(path))
  writeLines('<mzML><spectrum><cvParam accession="MS:1000511" value="2"/></spectrum></mzML>', path)
  expect_true(.protvis_conversion_valid(path))
})

test_that("converted mapping takes priority over retained vendor filenames", {
  root <- tempfile(); dir.create(root)
  file.create(file.path(root, "a.mzML"))
  info <- data.frame(sample_id = "A", raw_file = "a.raw", mzml_file = "a.mzML")
  expect_true(.protvis_validate_mzml_files(info, root)$valid)
})

test_that("Shiny converts outside the session and hands completed files to Sage", {
  skip_on_os("windows")
  skip_if_not_installed("shiny")
  skip_if_not_installed("processx")
  skip_if_not_installed("XML")
  root <- tempfile(); dir.create(root)
  raw <- file.path(root, "raw input"); dir.create(raw)
  file.create(file.path(raw, "a.raw"))
  exe <- file.path(root, "mock msconvert")
  writeLines(c('#!/bin/sh', 'out=""; name=""',
    'while [ "$#" -gt 0 ]; do',
    'case "$1" in --outfile) shift; name="$1";; -o) shift; out="$1";; esac',
    'shift', 'done',
    'printf \'%s\' \'<mzML><spectrum><cvParam accession="MS:1000511" value="2"/></spectrum></mzML>\' > "$out/$name"'), exe)
  Sys.chmod(exe, "0755")
  state <- shiny::reactiveValues(raw_sample_info = data.frame(sample_id = "A", raw_file = "a.raw"),
                                 raw_directory = raw)
  shiny::testServer(raw_conversion_server, args = list(shared_state = state), {
    session$setInputs(backend = "native", executable = exe, output = file.path(root, "output"),
                      picking = "no", start = 1)
    for (i in seq_len(30)) {
      Sys.sleep(0.05); session$elapse(500); session$flushReact()
      if (!rv$running) break
    }
    expect_equal(rv$plan$status, "completed")
    session$setInputs(start = 2)
    expect_match(rv$message, "already exist")
    session$setInputs(use = 1)
    expect_true(state$raw_check$valid)
    expect_equal(state$raw_sample_info$mzml_file, "a.mzML")
    expect_equal(state$raw_sample_info$raw_file, "a.raw")
    expect_true(file.exists(file.path(root, "output", "ProtVis_conversion.rds")))
  })
})

test_that("failed or cancelled conversions cannot be handed to Sage", {
  skip_on_os("windows")
  skip_if_not_installed("shiny"); skip_if_not_installed("processx")
  skip_if_not_installed("XML")
  root <- tempfile(); dir.create(root)
  raw <- file.path(root, "raw"); dir.create(raw)
  file.create(file.path(raw, "a.raw"))
  state <- shiny::reactiveValues(raw_sample_info = data.frame(sample_id = "A", raw_file = "a.raw"),
                                 raw_directory = raw)
  sleeper <- file.path(root, "sleeper")
  writeLines(c("#!/bin/sh", "sleep 30"), sleeper); Sys.chmod(sleeper, "0755")
  shiny::testServer(raw_conversion_server, args = list(shared_state = state), {
    session$setInputs(backend = "native", executable = "/bin/false", output = file.path(root, "failed"),
                      picking = "no", start = 1)
    for (i in seq_len(30)) {
      Sys.sleep(0.05); session$elapse(500); session$flushReact()
      if (!rv$running) break
    }
    expect_equal(rv$plan$status, "failed")
    session$setInputs(use = 1)
    expect_match(rv$message, "Complete every sample")
    expect_null(state$raw_check)
    session$setInputs(executable = sleeper, output = file.path(root, "cancelled"), start = 2)
    expect_true(rv$running)
    session$setInputs(cancel = 1)
    expect_false(rv$running)
    expect_equal(rv$plan$status, "cancelled")
    expect_null(job)
    session$setInputs(use = 2)
    expect_match(rv$message, "Complete every sample")
  })
})
