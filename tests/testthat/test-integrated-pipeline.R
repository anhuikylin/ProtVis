testthat::test_that("shared pipeline supports external contrasts and refreshes dependent results", {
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
    protvis_dataset_server("pipeline",s)
    for(stage in c(protvis_stage_order()[1:7],"gsea")) .pv_node_server(stage,s)
  }
  testServer(server,{
   session$setInputs('pipeline-engine'='limma','pipeline-embed'=TRUE,'pipeline-split_by'='part',
     'pipeline-contrasts'=data.frame(datapath=pairs),'pipeline-gmt'=data.frame(datapath=gmt),
     'pipeline-permutations'=100,'pipeline-run_all'=0)
   session$setInputs('pipeline-run_all'=1)
   stopifnot(!is.null(output[["pipeline-status"]]))
   counts <- s$dataset$analysis_results$differential_analysis$counts
   stopifnot(nrow(counts)==2L, counts$up[1]==counts$down[2])
   testthat::expect_length(s$dataset$analysis_results$enrichment$GSEA,2L)
   session$setInputs('results_gsea-table'='Scores','results_gsea-compute'=0)
   stopifnot(!is.null(output[['results_gsea-preview']]))
   session$setInputs('pipeline-permutations'=50,'results_gsea-compute'=1)
   stopifnot(s$dataset$analysis_results$enrichment$permutations==50)
   stopifnot(file.exists(output[['pipeline-tables_zip']]))
   session$setInputs('results_imputation-compute'=0)
   session$setInputs('results_imputation-compute'=1)
   stopifnot(is.null(s$dataset$analysis_results$enrichment))
  })
})
