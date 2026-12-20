\name{protvis_export_figures}
\alias{protvis_export_figures}
\title{Export B73 and Y12 analytical panels with their source data}
\usage{
protvis_export_figures(x = NULL, file, workbook = NULL, include_umap = TRUE)
}
\arguments{
\item{x}{A result returned by \code{\link{protvis_reproduce}}, or NULL for workbook-only figures.}
\item{file}{Path for a new ZIP file in an existing directory.}
\item{workbook}{Optional path to a study workbook with any of TableS14 through TableS20 or a Phenotypes sheet.}
\item{include_umap}{Compute sample UMAP when the umap package is available.}
}
\description{Writes PDF panels, CSV files and a manifest for a study result, a supplemental workbook, or both.}
\details{GSEA annotations preserve the historical observed-tail procedure for replay only. The supplemental panels use the measurements supplied in the workbook. Phenotypes requires panel, trait, unit, stage, group, replicate and value columns. An optional Reactions sheet supplies panel, substrate, enzyme and product for S4 and S5. See dev/publication/README.md for layouts and statistical assumptions.}
\value{The ZIP path, invisibly.}
\examples{
\dontrun{
x <- readRDS("analysis.rds")
protvis_export_figures(x, "figures.zip", "Supplemental_Tables.xlsx")
}
}
