.pv_demo_catalog <- function(
    catalog_path = .protvis_data_file("examples/evidence/catalog.tsv", must_work = FALSE),
    db_version = as.character(utils::packageVersion("ProtVisDatabase"))) {
  a <- protvis_builtin_datasets()
  legacy <- data.frame(source = a$source, level = "Protein group", file = a$file,
    protein = "", sample = "", feature = "", intensity = "", collapse = FALSE,
    md5 = "", reference = a$reference,
    citation = paste(paste0("Liang F. ProtVisDatabase ", db_version, "."), a$description),
    path = a$path, mapped = FALSE)
  # ProtVisDatabase 0.1.4 ships the protein tables without the optional catalog.
  if (!file.exists(catalog_path)) {
    if (utils::compareVersion(db_version, "0.1.5") >= 0L)
      stop("Missing evidence catalog. Reinstall ProtVisDatabase.")
    return(legacy)
  }
  z <- utils::read.delim(catalog_path, quote = "", comment.char = "", stringsAsFactors = FALSE)
  z$path <- file.path("examples/evidence", z$file)
  z$mapped <- TRUE
  rbind(z, legacy)
}

.pv_demo_path <- function(row) {
  path <- .protvis_data_file(row$path)
  if (nzchar(row$md5) && !identical(unname(tools::md5sum(path)), row$md5))
    stop("Example checksum mismatch. Reinstall ProtVisDatabase.")
  path
}

.pv_load_demo <- function(row) {
  path <- .pv_demo_path(row)
  d <- if (row$mapped) {
    .pv_evidence(protvis_read_table(path), row$level, row$protein,
      strsplit(row$feature, ";", fixed = TRUE)[[1]], row$sample, row$intensity,
      source = row$source, collapse_equal = row$collapse)
  } else load_protvis_builtin_data(source = row$source, file = row$file, auto_export = FALSE)
  validate_protvis_dataset(d)
  d$metadata$demo_provenance <- row
  d$metadata$filename <- row$file
  d$metadata$data_level <- row$level
  d$metadata$import_report <- data.frame(filename = row$file, md5 = unname(tools::md5sum(path)),
    source = row$source, level = row$level, rows = d$metadata$raw_rows,
    retained = d$metadata$retained_rows, proteins = nrow(d$expression_data),
    samples = ncol(d$expression_data), missing = sum(is.na(d$expression_data)),
    citation = row$citation, reference = row$reference)
  d
}
