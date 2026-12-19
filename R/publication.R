# Fixed, opt-in B73/Y12 analysis. Do not change general preprocessing defaults.
.pv_pub_design <- function() {
  stage <- c("Root_VE", "Root_V1-V2", "Root_V4", "Shoot_VE-V2", "Shoot_V4-V8")
  g <- rep(c("B73", "Y12"), each = 15)
  r <- rep(rep(1:3, each = 5), 2)
  group <- paste(g, stage, sep = "_")
  data.frame(sample_id = paste(group, r, sep = "_"), group = group,
             genotype = g, stage = rep(stage, 6), replicate = r,
             channel = paste0(rep(1:5, 6), "_", g, "_TMT", r))
}

.pv_pub_background <- function(path) {
  read <- function(sheet) as.data.frame(readxl::read_excel(path, sheet = sheet,
                                                           col_types = "text"))
  a <- read("t2g.kegg")
  b <- read("t2n.kegg")
  if (!all(c("TERM","GENE") %in% names(a)) || !all(c("TERM","NAME") %in% names(b)))
    stop("Expected t2g.kegg (TERM, GENE) and t2n.kegg (TERM, NAME).")
  b <- b[!duplicated(b$NAME), ]
  a <- unique(a[a$TERM %in% b$TERM, c("TERM","GENE")])
  if (anyNA(a) || !nrow(a)) stop("Invalid KEGG background.")
  list(genes = unique(a$GENE), sets = split(a$GENE, a$TERM),
       labels = stats::setNames(b$NAME, b$TERM))
}

.pv_pub_ora <- function(ids, bg, stage, direction) {
  ids <- intersect(ids, bg$genes)
  hits <- lapply(bg$sets, intersect, y = ids)
  n <- lengths(hits)
  use <- n > 0
  if (!any(use)) return(NULL)
  size <- lengths(bg$sets)[use]
  total <- length(bg$genes)
  p <- stats::phyper(n[use] - 1, size, total - size, length(ids), lower.tail = FALSE)
  terms <- names(n)[use]
  data.frame(stage, direction, term = paste0("map", terms), pathway = bg$labels[terms],
             hits = n[use], mapped = length(ids), size, total, p,
             adjusted = stats::p.adjust(p, "BH"),
             proteins = vapply(hits[use], paste, "", collapse = "/"), row.names = NULL)
}

.pv_pub_gsea <- function(dep, sets, stage, permutations, matrix) {
  script <- getOption("ProtVis.publication_worker",
                      system.file("python", "publication_gsea.py", package = "ProtVis"))
  python <- Sys.getenv("PROTVIS_PYTHON", if (.Platform$OS.type == "windows") "python" else "python3")
  if (!nzchar(Sys.which(python)) || !file.exists(script))
    stop("Install Python with numpy and pandas and configure PROTVIS_PYTHON.")
  d <- tempfile("publication-")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  ix <- match(rownames(matrix), dep$ID)
  stopifnot(ncol(matrix) == 6L, !anyNA(ix), nrow(matrix) == nrow(dep))
  values <- data.frame(ID = rownames(matrix), matrix, adjusted = dep$adj.P.Val[ix])
  utils::write.csv(values, file.path(d, "values.csv"), row.names = FALSE)
  utils::write.csv(sets, file.path(d, "members.csv"), row.names = FALSE)
  log <- system2(python, c(shQuote(script), shQuote(d), shQuote(stage), permutations),
                 stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop("GSEA worker failed. ", paste(utils::tail(log, 3), collapse = " "))
  read <- function(name) utils::read.csv(file.path(d, paste0(name, ".csv")))
  list(summary = read("summary"), hits = read("hits"), curves = read("curves"),
       versions = readLines(file.path(d, "versions.txt"), warn = FALSE))
}

.pv_pub_sets <- function(path) {
  terms <- c("map00940", "M00039", "M00137")
  lines <- readLines(path, warn = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (length(fields) != 3L || any(lengths(fields) < 3L) ||
      !identical(sort(vapply(fields, "[", "", 1)), sort(terms)))
    stop("Expected three GMT records for map00940, M00039 and M00137.")
  sets <- do.call(rbind, lapply(fields, function(x) data.frame(term=x[1], protein=x[-(1:2)])))
  if (anyDuplicated(sets) || any(!nzchar(trimws(sets$protein)))) stop("Invalid GMT members.")
  sets[order(match(sets$term, terms)), ]
}

#' Reproduce the B73 and Y12 seedling analysis
#'
#' @param maxquant Maxquant_Export.xlsx with the 30 study channels.
#' @param background Enrichmentdb2.xlsx containing the KEGG mappings.
#' @param membership Three-record GMT containing the study gene sets.
#' @param permutations Random gene sets per term. Zero skips null estimation.
#' @return A list of numeric results and a ProtVis_dataset snapshot.
#' @export
protvis_reproduce <- function(maxquant, background, membership, permutations = 50000L) {
  if (!is.numeric(permutations) || length(permutations) != 1 || !is.finite(permutations) ||
      permutations < 0 || permutations > 50000 || permutations != floor(permutations))
    stop("permutations must be an integer between 0 and 50000.")
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  } else assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  design <- .pv_pub_design()
  raw <- as.data.frame(readxl::read_excel(maxquant, guess_max = 13000, .name_repair = "check_unique"))
  defaults <- protvis_preprocessing_defaults("MaxQuant")
  parsed <- .protvis_parse_maxquant(raw, defaults$filtering$flags)
  df <- parsed$expression
  if (!setequal(names(df), c("ID", design$channel)) || ncol(df) != 31L)
    stop("Expected exactly five corrected reporters in each of B73_TMT1-3 and Y12_TMT1-3.")
  df <- df[, c("ID", design$channel)]
  names(df)[-1] <- design$sample_id
  corrected <- correct_values(df)
  keep <- rowSums(!is.na(corrected[, -1])) > 0
  m <- as.matrix(corrected[keep, -1])
  rownames(m) <- corrected$ID[keep]
  m <- m[order(rownames(m), method = "radix"), , drop = FALSE]
  if (!nrow(m) || anyDuplicated(rownames(m))) stop("Invalid corrected protein identifiers.")
  # Reconstruct historical KNN neighbourhoods before removing residual decoys.
  pre <- .protvis_maxquant_log2_matrix(m)
  imputed <- .protvis_knn_impute_exact(pre, seed = 12345L)
  keep <- !startsWith(rownames(m), "REV__")
  pre <- pre[keep, , drop = FALSE]
  s4 <- m[keep, , drop = FALSE] * 1e7
  s5 <- round(imputed[keep, , drop = FALSE], 4)
  centered <- sweep(s5, 2, apply(s5, 2, stats::median))
  shifted <- centered + abs(apply(centered, 1, min)) + 5
  shifted[is.na(s4)] <- 1
  s6 <- round(shifted * 1e4) / 1e4
  stopifnot(all(is.finite(s6)), identical(s6 == 1, is.na(s4)))
  bg <- .pv_pub_background(background)
  sets <- .pv_pub_sets(membership)
  results <- counts <- ora <- gsea <- list()
  for (stage in unique(design$stage)) {
    a <- design$sample_id[design$group == paste0("B73_", stage)]
    b <- design$sample_id[design$group == paste0("Y12_", stage)]
    ids <- .protvis_dep_shared_ids(pre, a, b, mode = "archived_any_detected")
    fit <- .protvis_dep_run_limma_archived(s6[ids, , drop = FALSE], a, b, "B73", "Y12", publication_prior = TRUE)
    fit <- .protvis_dep_classify(fit, logfc = 1, cutoff = 0.05, p_metric = "adj.P.Val")
    fit$B73_retained <- is.finite(s4[fit$ID, a[1]])
    fit$Y12_retained <- is.finite(s4[fit$ID, b[1]])
    up <- fit$ID[fit$regulation == "Upregulated"]
    down <- fit$ID[fit$regulation == "Downregulated"]
    results[[stage]] <- fit
    counts[[stage]] <- data.frame(stage, tested = nrow(fit), B73 = length(up),
      Y12 = length(down), total = length(up) + length(down))
    ora[[stage]] <- rbind(.pv_pub_ora(up, bg, stage, "B73"),
                          .pv_pub_ora(down, bg, stage, "Y12"))
    if (startsWith(stage, "Shoot")) gsea[[stage]] <- .pv_pub_gsea(fit, sets, stage, permutations, s6[rownames(s6) %in% fit$ID, c(a,b), drop = FALSE])
  }
  pca <- lapply(c("Root", "Shoot"), function(tissue) {
    use <- startsWith(design$stage, tissue)
    .protvis_dimensionality_reduction(list(expression_data = s6[, use],
      sample_info = design[use, ]), list())$analysis_results$dimensionality_reduction
  })
  names(pca) <- c("Root", "Shoot")
  dataset <- create_protvis_dataset(s6, sample_info = design,
    metadata = list(source = "publication", profile = "B73_Y12", expression_scale = "log2"))
  stats <- do.call(rbind, ora)
  list(dataset = dataset, samples = design, S4 = s4, S5 = s5, S6 = s6, S7 = stats::cor(imputed[keep, , drop = FALSE]),
       S8 = results, S9 = do.call(rbind, counts), ORA = stats,
       significant = stats[stats$adjusted < 0.05, ], GSEA = gsea, PCA = pca,
       provenance = list(input_rows = nrow(raw), removed = parsed$removed_by_flag,
         post_knn_decoys = rownames(m)[!keep], seed = 12345L, permutation_seed = 42L,
         permutations = permutations, background_size = length(bg$genes),
         python = gsea[[1]]$versions, inputs = unname(tools::md5sum(c(maxquant, background, membership))),
         environment = utils::sessionInfo()))
}
