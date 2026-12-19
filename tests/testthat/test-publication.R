testthat::test_that("publication profile uses all six batches without changing defaults", {
  d <- .pv_pub_design()
  testthat::expect_equal(nrow(d), 30L)
  testthat::expect_equal(anyDuplicated(d$channel), 0L)
  testthat::expect_true(all(table(d$group) == 3L))
  testthat::expect_identical(.protvis_dep_recommended_defaults()$protein_universe, "both_genotypes")
  testthat::expect_false(formals(.protvis_dep_run_limma_archived)$publication_prior)
  testthat::expect_error(protvis_reproduce("", "", "", -1), "permutations")
})
testthat::test_that("GMT validates membership and standardizes term order", {
  path <- tempfile()
  writeLines(c("M00137\td\tb","map00940\td\ta","M00039\td\ta\tc"),path)
  sets <- .pv_pub_sets(path)
  testthat::expect_equal(sets$protein,c("a","a","c","b"))
  writeLines(c("M00137\td\tb","map00940\td\ta","M00039\td\ta\ta"),path)
  testthat::expect_error(.pv_pub_sets(path),"Invalid GMT")
  unlink(path)
})
testthat::test_that("GSEA recomputes rankings from the six input columns", {
  d <- data.frame(ID=letters[1:10], adj.P.Val=0.01)
  s <- data.frame(term="demo",protein=c("a","b","c"))
  m <- cbind(matrix(10:1,10,3),matrix(0,10,3))
  rownames(m) <- d$ID
  x <- .pv_pub_gsea(d,s,"demo",50L,m)
  y <- .pv_pub_gsea(d,s,"demo",50L,m)
  testthat::expect_identical(x,y)
  testthat::expect_equal(x$summary$ES,1)
  testthat::expect_equal(.pv_pub_gsea(d,s,"demo",0,-m)$summary$ES,-1)
})
testthat::test_that("failed runs restore the calling random state", {
  set.seed(11)
  before <- .Random.seed
  testthat::expect_error(protvis_reproduce("missing.xlsx", "", ""))
  testthat::expect_identical(.Random.seed, before)
})

testthat::test_that("seed 42 stream and sampling replay across block boundaries", {
  rng <- .pv_pcg42()
  testthat::expect_equal(head(rng()), c(383329928,3324115917,2811363265,
                                        1884968545,1859786276,3687649986))
  f <- .pv_positions(11045L,196L,340L)
  first <- f(1L)
  testthat::expect_equal(head(first[[1]]),c(81,251,339,382,409,478))
  batches <- c(first,f(339L))
  testthat::expect_identical(batches,.pv_positions(11045L,196L,340L)(340L))
  testthat::expect_true(all(vapply(batches,function(x) all(diff(x)>0),logical(1))))
})

testthat::test_that("tie sorting preserves a descending permutation", {
  for (n in c(7,32,255,256,257,4097)) {
    x <- seq_len(n) %% 41
    o <- .pv_pub_order(x)
    testthat::expect_equal(sort(o),seq_len(n))
    testthat::expect_equal(x[o],sort(x,decreasing=TRUE))
  }
})
testthat::test_that("conditional and archived tails use distinct denominators", {
  d <- data.frame(ID=letters[1:10],adj.P.Val=0.01)
  m <- cbind(matrix(10:1,10,3),matrix(0,10,3))
  rownames(m) <- d$ID
  sets <- data.frame(term="test",protein=c("a","b","c"))
  for (sign in c(-1,1)) {
    g <- .pv_pub_gsea(d,sets,"test",200L,sign*m)$summary
    testthat::expect_equal(g$P,(1+g$tail_count)/(1+g$same_n))
    testthat::expect_equal(g$P_legacy,(1+g$tail_count)/201)
    testthat::expect_true(g$P > g$P_legacy)
  }
})
