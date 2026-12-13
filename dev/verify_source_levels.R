# From the repository root run Rscript dev/verify_source_levels.R /path/to/MSstatsConvert
library(shiny)
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
args <- commandArgs(TRUE)
root <- if (length(args)) file.path(args[1], "inst/tinytest/raw_data")
check <- function(source, file, level, protein, sample, feature, intensity, repeated = FALSE) {
  path <- if (is.null(root)) .protvis_data_file("examples/evidence", basename(file)) else file.path(root, file)
  x <- protvis_read_table(path)
  d <- .pv_evidence(x, level, protein, feature, sample, intensity,
                    source = source, collapse_equal = repeated)
  validate_protvis_dataset(d)
  if (level != "Protein group") stopifnot(identical(protvis_assay(d, tolower(level)), x))
  z <- x[unique(c(protein, sample, feature, intensity))]
  if (repeated) z <- unique(z)
  stopifnot(nrow(z) == d$metadata$retained_rows)
  ref <- tapply(z[[intensity]], list(as.character(z[[protein]]), as.character(z[[sample]])),
    function(v) if (all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE))
  m <- as.matrix(d$expression_data)
  mapping <- d$metadata$sample_mapping
  stopifnot(identical(mapping$sample_id, colnames(m)))
  colnames(m) <- mapping$original
  stopifnot(nrow(ref) == nrow(m), ncol(ref) == ncol(m),
            isTRUE(all.equal(unname(m), unname(ref[rownames(m),colnames(m),drop=FALSE]),check.attributes=FALSE)))
  cat(source, level, nrow(x), nrow(z), nrow(m), ncol(m), "\n")
}
check("MaxQuant","MaxQuant/mq_ev.csv","Precursor","Proteins","Raw.file","id","Intensity")
check("Proteome Discoverer","PD/pd_input.csv","PSM","Protein.Group.Accessions","Spectrum.File","First.Scan","Intensity")
check("DIA-NN","DIANN/diann_input.tsv","Precursor","Protein.Group","File.Name",
      c("Modified.Sequence","Precursor.Charge"),"Precursor.Normalised")
check("DIA-NN","DIANN/diann_input.tsv","Protein group","Protein.Group","File.Name","Protein.Group","PG.Quantity",TRUE)
for (lev in c("Precursor","Peptide","Protein group")) {
  k <- match(lev,c("Precursor","Peptide","Protein group"))
  check("Spectronaut","Spectronaut/spectronaut_input.csv",lev,"PG.ProteinGroups","R.FileName",
    c("EG.PrecursorId","PEP.GroupingKey","PG.ProteinGroups")[k],
    c("FG.Quantity","PEP.Quantity","PG.Quantity")[k],TRUE)
}
check("Skyline","Skyline/skyline_input.csv","Precursor","Protein.Name","File.Name",
      c("Peptide.Modified.Sequence","Precursor.Charge","Fragment.Ion","Product.Charge"),"Area")
for (src in c("FragPipe","OpenMS"))
  check(src,paste0(src,"/",tolower(src),"_input.csv"),"Precursor","ProteinName","Run",
        c("PeptideSequence","PrecursorCharge"),"Intensity")
for (src in unique(protvis_builtin_datasets()$source)) {
  d <- load_protvis_builtin_data(source=src,auto_export=FALSE)
  validate_protvis_dataset(d)
  cat(src,"adapter",dim(d$expression_data),"\n")
}
