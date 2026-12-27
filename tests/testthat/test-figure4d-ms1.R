test_that("Figure 4D ranks the six verified precursor channels independently", {
  curves <- .pv_figure4d_curves()
  expect_identical(as.integer(table(curves$curve)),
                   c(9498L, 9859L, 9872L, 6644L, 9613L, 9321L))
  expect_equal(curves$cumulative[curves$rank == 1000L],
               c(0.7668995, 0.7614181, 0.7406009, 0.8260439, 0.7698418, 0.7822215),
               tolerance = 1e-6)
  for (channel in split(curves, curves$curve)) {
    expect_identical(channel$rank, seq_len(nrow(channel)))
    expect_true(all(diff(channel$cumulative) >= 0))
    expect_equal(tail(channel$cumulative, 1L), 1)
  }
  expect_error(.pv_figure4d_curves(tempfile()), "Figure 4D MS1 data missing")
})
