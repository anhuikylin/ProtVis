source("dev/publication/load.R")
args <- commandArgs(TRUE)
d <- args[1]
result <- protvis_reproduce(file.path(d,"Maxquant_Export.xlsx"),
  file.path(d,"Enrichmentdb2.xlsx"),file.path(d,"gsea_genesets_used.gmt"))
print(result$S9)
print(lapply(result$GSEA, function(x)x$summary))
saveRDS(result,args[2])
