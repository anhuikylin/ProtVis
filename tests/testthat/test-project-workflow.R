test_that("4C counts distinct proteins and supports sample summaries", {
  x <- matrix(c(1, NA, 3, 0, 2, 5, 4, 0, NA), nrow = 3,
              dimnames = list(letters[1:3], c("s1","s2","s3")))
  info <- data.frame(sample_id = c("s2","s1","s3"), group = c("A","A","B"))
  expect_equal(protvis_group_counts(x, info)$proteins, c(3, 1))
  expect_equal(protvis_group_counts(x, info, statistic = "maximum")$proteins, c(2, 1))
  expect_equal(protvis_group_counts(x, info, zero_missing = FALSE)$proteins, c(3, 2))
  expect_error(protvis_group_counts(x, info, minimum = 2), "group size")
  expect_equal(protvis_group_counts(x[,1:2], info[1:2,], minimum = 2)$proteins, 1)
  expect_error(protvis_group_counts(x, info[1:2, ]), "aligned")
})

test_that("4D back-transforms before averaging and uses deterministic ties", {
  x <- matrix(c(8, 4, 4, 2, 2, NA), nrow = 3, dimnames = list(c("Z","A","B"),c("s","t")))
  info <- data.frame(sample_id = c("s","t"), group = "A")
  a <- protvis_cumulative_abundance(x, info)
  expect_equal(a, protvis_cumulative_abundance(log2(x), info, scale = "log2"))
  expect_equal(a$abundance, c(5, 4, 3))
  expect_equal(a$cumulative, c(5,9,12)/12)
  b <- protvis_cumulative_abundance(x[,1,drop=FALSE], info[1,,drop=FALSE])
  expect_identical(b$protein_id, c("Z","A","B"))
  expect_error(protvis_cumulative_abundance(-x, info), "linear")
  expect_error(protvis_cumulative_abundance(x*0, info), "positive")
})

test_that("mapped evidence preserves original rows, NA and q decisions", {
  data <- data.frame(p = c("a","a","b","b","a"), f = letters[1:5],
    s = c("a1","a1","a1","a2","a2"), val = c(1,2,NA,4,9), q = c(.001,.002,.003,.004,.07))
  for (level in c("PSM","Precursor","Peptide")) {
    d <- .pv_evidence(data, level, "p","f","s","val",q_column = "q")
    expect_identical(protvis_assay(d,tolower(level)), data)
    expect_equal(d$expression_data$a1, c(3,NA))
    expect_equal(d$expression_data$a2, c(NA,4))
  }
  expect_error(.pv_evidence(rbind(data,data), "PSM","p","f","s","val"), "Repeated")
  expect_error(.pv_evidence(data, "PSM","p","f","s","val",
    sample_info = data.frame(sample_id = "other")), "match")
})

test_that("mzTab keeps the first record and respects section boundaries", {
  f <- tempfile()
  writeLines(c("PRH\taccession\tabundance_assay[1]", "PRT\tP1\t12",
               "PEH\tsequence\taccession", "PEP\tAA\tP1"), f)
  expect_equal(.protvis_mztab_table(f)$accession, "P1")
  writeLines("PRT\tP1\t12", f)
  expect_error(.protvis_mztab_table(f), "PRH")
})

test_that("omics IDs are aligned by key and product candidates retain reactions", {
  a <- data.frame(id = c("P1","P2","P3"), fc = 1:3)
  b <- data.frame(id = c("G2","G1"), fc = c(2,1))
  m <- data.frame(protein_id = c("P1","P2"), omics_id = c("G1","G2"))
  z <- .pv_align(a,b,"id","id",m)
  expect_equal(z$matched$omics.fc, 1:2)
  expect_equal(z$protein_only$ID, "P3")
  expect_error(.pv_align(a,b,"id","id",rbind(m,m)), "Duplicate")
  reactions <- data.frame(pathway = "T", protein_id = "P1", enzyme = "E",
    reaction_id = 1:2, substrate = "S", product = c("X","Y"))
  y <- .pv_pathway(reactions, a$id,"T",data.frame(product = "Y"))
  expect_equal(nrow(y$reactions), 2)
  expect_equal(y$products$status, c("Candidate for validation","In measurement table"))
})

test_that("revisions keep ancestors, independent results and portable history", {
  raw <- create_protvis_dataset(data.frame(ID = letters[1:4], s1 = 1:4, s2 = 3:6))
  folder <- tempfile()
  plan <- protvis_stage_order()[1:4]
  p <- list(noise_correction = list(method = "missingness_filter"), transformation = list(method = "log2"),
            imputation = list(method = "median"), normalization = list(method = "none"))
  active <- run_protvis_pipeline(raw, stages = plan, params = p, checkpoint_dir = folder, stop_on_error = TRUE)
  before <- active$expression_data
  prior <- .pv_stage_object(active, "noise_correction")
  expect_identical(prior$expression_data, raw$expression_data)
  revised <- .pv_revise(active, "transformation", list(method = "none"), folder, stop_on_error = TRUE)
  expect_identical(active$expression_data, before)
  expect_equal(revised$expression_data, raw$expression_data)
  expect_identical(.pv_affected("differential_analysis"), c("differential_analysis","enrichment"))
  expect_identical(.pv_affected("dimensionality_reduction"), "dimensionality_reduction")
  expect_true(file.exists(active$checkpoint_info$latest_path))
  moved <- .pv_relocate(.pv_portable(active), tempfile())
  expect_equal(.pv_stage_object(moved,"transformation")$expression_data, before)
  expect_false(identical(moved$metadata$project_key, active$metadata$project_key))
  active$checkpoint_info$lineage$noise_correction <- active$checkpoint_info$lineage$imputation
  expect_error(.pv_revise(active, "transformation", list(), folder), "incompatible")
  active$checkpoint_info$lineage$noise_correction <- NULL
  expect_error(.pv_revise(active, "transformation", list(), folder), "parent")
})

test_that("the data summary module records both source tables without replacing the matrix", {
  d <- create_protvis_dataset(data.frame(ID = letters[1:3], S1 = 1:3, S2 = 2:4))
  shared <- shiny::reactiveValues(dataset = d, workdir = tempfile())
  shiny::testServer(.pv_abundance_server, args = list(state = shared, inspected = shiny::reactiveVal(NULL)), {
    session$setInputs(source = "Active matrix", fields = "group", pool = "group",
      minimum = 1, statistic = "minimum", zeros = TRUE, scale = "linear", agg = "mean", identified = FALSE)
    session$setInputs(run = 1)
    expect_equal(result()$counts$proteins, 3)
    expect_identical(state$dataset$expression_data, d$expression_data)
    run <- protvis_latest_result(state$dataset, "protein_abundance_summary")
    expect_true(all(c("counts","curves","samples") %in% names(run$results$tables)))
  })
})

test_that("mapped tables preserve source, level and values across the seven source labels", {
  sources <- setdiff(protvis_supported_sources()$source, "User-defined matrix")
  for (src in sources) for (lev in c("PSM", "Precursor", "Peptide", "Protein group")) {
    raw <- data.frame(protein = c("A","A","B"), file = c("r1","r2","r1"),
                      key = c("x","x","y"), value = c(3,5,7))
    d <- .pv_evidence(raw, lev, "protein", "key", "file", "value", source = src)
    expect_identical(d$metadata$source, src)
    expect_identical(d$metadata$data_level, lev)
    expect_equal(unname(as.matrix(d$expression_data)), matrix(c(3,7,5,NA),2))
  }
})

test_that("repeated fragment rows require explicit opt-in and conflicting quantities fail", {
  raw <- data.frame(p = "A", run = "r", peptide = "PEP", charge = c(2,2,3), value = c(10,10,15))
  mapped <- function(x, collapse) .pv_evidence(x, "Precursor", "p", c("peptide","charge"),
    "run","value", collapse_equal = collapse)
  expect_error(mapped(raw,FALSE), "Repeated")
  d <- mapped(raw, TRUE)
  expect_equal(d$expression_data$r, 25)
  expect_equal(d$metadata$retained_rows, 2)
  expect_identical(protvis_assay(d,"precursor"),raw)
  raw$value[2] <- 11
  expect_error(mapped(raw,TRUE), "Repeated")
})

test_that("the manuscript database works without the optional evidence catalog", {
  missing <- tempfile()
  catalog <- .pv_demo_catalog(missing, "0.1.4")
  expect_identical(catalog$file, protvis_builtin_datasets()$file)
  expect_false(any(catalog$mapped))
  expect_true(all(grepl("ProtVisDatabase 0.1.4", catalog$citation, fixed = TRUE)))
  expect_error(.pv_demo_catalog(missing, "0.1.5"), "Missing evidence catalog")
})

test_that("offline demo selection preserves source files and resets stale previews", {
  skip_if(utils::packageVersion("ProtVisDatabase") < "0.1.5", "Mapped examples require 0.1.5")
  catalog <- .pv_demo_catalog()
  expect_equal(sum(catalog$mapped), 10)
  expect_equal(length(unique(catalog$file[catalog$mapped])), 7)
  for (i in seq_len(nrow(catalog))) {
    row <- catalog[i, ]
    d <- .pv_load_demo(row)
    expect_true(validate_protvis_dataset(d))
    expect_equal(d$metadata$import_report$reference, row$reference)
  }
  shared <- shiny::reactiveValues(workdir = tempfile())
  shiny::testServer(.pv_import_server, args = list(state = shared), {
    session$setInputs(mode = "demo", source = "Spectronaut", demo_level = "Peptide",
                      demo_file = "spectronaut_input.csv", level = "Native / wide protein matrix")
    session$setInputs(demo_load = 1)
    expect_equal(preview()$metadata$retained_rows, 102)
    expect_equal(unname(tools::md5sum(output$demo_download)), choice()$md5)
    session$setInputs(demo_level = "Precursor")
    expect_null(preview())
    session$setInputs(demo_load = 2)
    expect_equal(preview()$metadata$retained_rows, 108)
    session$setInputs(commit = 1)
    expect_equal(state$dataset$metadata$data_level, "Precursor")
  })
})

test_that("Figure 4C uses observed counts and aligns shuffled group names", {
  info <- .pv_pub_design()
  x <- matrix(NA_real_, 3, 30, dimnames = list(letters[1:3], info$sample_id))
  x[1,] <- 1
  x[2,c(1,6)] <- 3
  x[3,15] <- 0
  tab <- protvis_group_counts(x, info, zero_missing = FALSE)
  panel <- .pf_count_data(tab[10:1,])
  expect_identical(panel$Identified_Proteins, c(2L,1L,1L,1L,2L,rep(1L,5)))
  expect_identical(panel$Accession, rep(c("B73","Y12"),each=5))
  expect_identical(panel$Tissue, rep(c(rep("Root",3),rep("Shoot",2)),2))
  expect_error(.pf_count_data(tab[-1,]),"ten reporter groups")
})

test_that("Protein counts use the pre-imputation matrix after normalization", {
  design <- .pv_pub_design()
  x <- matrix(1, 3, 30, dimnames=list(letters[1:3],design$sample_id))
  d <- create_protvis_dataset(x, sample_info=design, metadata=list(reporter_example=TRUE))
  x[1,design$group=="Y12_Root_VE"] <- NA
  d$analysis_results$noise_correction <- list(corrected=x)
  shared <- shiny::reactiveValues(dataset=d,workdir=tempfile())
  shiny::testServer(.pv_abundance_server,args=list(state=shared,inspected=shiny::reactiveVal(NULL)),{
    session$setInputs(source="Before imputation",scale="linear",pool="genotype",
      fields="group",minimum=1,statistic="minimum",identified=TRUE,zeros=FALSE,agg="mean")
    session$setInputs(run=1)
    expect_equal(result()$panel$Identified_Proteins[6],2)
    expect_identical(state$dataset$expression_data,d$expression_data)
    expect_true(file.size(output$count_pdf)>0)
    session$setInputs(scale="counts",run=2)
    expect_null(result()$curves)
    expect_equal(result()$panel$Identified_Proteins[6],2)
  })
})

test_that("PDF path duplicates are detected without creating sample identifiers", {
  file <- tempfile(fileext=".csv")
  path <- data.frame(Curve_ID=rep(1:30,each=3),
    Accession=rep(c("B73","Y12"),each=45), Line_Style=rep(c("solid","dashed"),each=45),
    Rank=rep(c(0,1000,2000),30),
    Cumulative_Abundance=rep(c(0,.5,1,0,.6,1,0,.7,1),10))
  utils::write.csv(path,file,row.names=FALSE)
  ref <- .pv_read_curve_reference(file)
  expect_equal(ref$distinct,6L)
  expect_equal(nrow(ref$audit),30L)
  expect_equal(ref$audit$First_matching_ID[4],1)
  expect_equal(ref$audit$Rank_1000[3],.7)
  expect_false(any(c("protein_id","sample_id") %in% names(ref$data)))
  path$Rank[3] <- 500
  utils::write.csv(path,file,row.names=FALSE)
  expect_error(.pv_read_curve_reference(file),"monotone")
  utils::write.csv(path[-(1:3),],file,row.names=FALSE)
  expect_error(.pv_read_curve_reference(file),"30 curve")
  unlink(file)
})

test_that("sample traces retain separate ranks inside an accession", {
  x <- matrix(1:6,3,dimnames=list(letters[1:3],c("s2","s1")))
  info <- data.frame(sample_id=c("s1","s2"),genotype=c("B73","B73"))
  tab <- protvis_cumulative_abundance(x,info,"sample_id")
  z <- .pv_sample_curves(tab,info)
  expect_equal(unique(z$group),"B73")
  expect_identical(z$curve,tab$group)
  expect_equal(z$cumulative[z$rank==3],c(1,1))
})
