testthat::test_that("menu pages share data and preserve independent enrichment results", {
  set.seed(44)
  reactiveValues <- shiny::reactiveValues
  testServer <- shiny::testServer

  m <- matrix(rexp(480),60,8,dimnames=list(paste0("id",1:60),paste0("s",1:8)))
  m[1:10,1:4] <- m[1:10,1:4]*1000
  d <- create_protvis_dataset(m,sample_info=data.frame(sample_id=colnames(m),group=rep(c("A","B"),each=4),part=rep(c("leaf","root"),4)))
  s <- reactiveValues(dataset=d,workdir=tempfile())
  dir.create(shiny::isolate(s$workdir))
  gmt <- tempfile();writeLines(c("Alpha\tset\tid1\tid2\tid3","Beta\tset\tid11\tid12\tid13"),gmt)
  pairs <- tempfile();writeLines(c("contrast,numerator,reference","first,A,B","second,B,A"),pairs)
  server <- function(input,output,session) {
    .pv_project_files("project_files",s)
    for(stage in c(protvis_stage_order(),"gsea")) .pv_node_server(stage,s)
  }
  testServer(server,{
   click <- function(stage, value=1L) {
     do.call(session$setInputs,stats::setNames(list(value),paste0("results_",stage,"-compute")))
   }
   for (k in c(protvis_stage_order(),"gsea")) click(k,0L)
   session$setInputs("results_dimensionality_reduction-embed"=TRUE,
     "results_dimensionality_reduction-split_by"="part",
     "results_differential_analysis-contrasts"=data.frame(datapath=pairs),
     "results_gsea-gmt"=data.frame(datapath=gmt),"results_gsea-permutations"=100L,
     "results_network-threshold"=.7,"results_network-max_nodes"=25L)
   for(k in protvis_stage_order()[1:6]) click(k)
   testthat::expect_length(s$dataset$analysis_results$dimensionality_reduction$subsets,2L)
   counts <- s$dataset$analysis_results$differential_analysis$counts
   testthat::expect_equal(nrow(counts),2L)
   testthat::expect_equal(counts$up[1],counts$down[2])
   click("gsea")
   g <- s$dataset$analysis_results$enrichment$GSEA
   testthat::expect_length(g,2L)
   testthat::expect_null(s$dataset$analysis_results$enrichment$table)
   session$setInputs("results_gsea-table"="Scores")
   testthat::expect_false(is.null(output[["results_gsea-preview"]]))
   session$setInputs("results_gsea-permutations"=50L)
   click("gsea",2L)
   testthat::expect_equal(s$dataset$analysis_results$enrichment$permutations,50L)
   click("network")
   testthat::expect_equal(nrow(s$dataset$analysis_results$network$nodes),25L)
   testthat::expect_true(file.exists(output[["project_files-tables_zip"]]))
   click("imputation",2L)
   testthat::expect_null(s$dataset$analysis_results$enrichment)
   testthat::expect_null(s$dataset$analysis_results$network)
  })
})

testthat::test_that("Figure 4J aligns both axes without altering S7 or custom matrices", {
  info <- .pv_pub_design()
  ids <- info$sample_id
  m <- matrix(seq_len(900),30,dimnames=list(ids,ids))
  m <- m[30:1,c(2:30,1)]
  expected <- ids[c(1,6,11,2,7,12,3,8,13,4,9,14,5,10,15,
                    16,21,26,17,22,27,18,23,28,19,24,29,20,25,30)]
  d <- list(metadata=list(reporter_example=TRUE),
            analysis_results=list(dimensionality_reduction=list(correlation=m)))
  testthat::expect_identical(.pv_node_tables(d,"dimensionality_reduction")$Pearson,
                             m[expected,expected])
  testthat::expect_identical(d$analysis_results$dimensionality_reduction$correlation,m)
  d$metadata$reporter_example <- FALSE
  testthat::expect_identical(.pv_node_tables(d,"dimensionality_reduction")$Pearson,m)
  testthat::expect_error(.pf_corr_order(m[-1,-1]),"Figure 4J")
  testthat::expect_identical(.pf_corr_colors(c(-.6,-.5,0,1)),
                             c("#80B8CF","#80B8CF","#FFFFFF","#E19782"))
})
