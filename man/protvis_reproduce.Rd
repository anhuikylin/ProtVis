\name{protvis_reproduce}
\alias{protvis_reproduce}
\title{Reproduce the B73 and Y12 seedling analysis}
\usage{
protvis_reproduce(maxquant, background, membership, permutations = 50000L, legacy_p = FALSE)
}
\arguments{
\item{maxquant}{MaxQuant Excel export with 30 study channels in six batches.}
\item{background}{Excel workbook with t2g.kegg and t2n.kegg sheets.}
\item{membership}{GMT with one record each for map00940, M00039 and M00137.}
\item{permutations}{Number of random gene sets per term, from 0 to 50000. Zero skips null estimation.}
\item{legacy_p}{Use all draws for historical comparison. The default uses same-sign scores.}
}
\description{Opt-in reconstruction of the published historical workflow from corrected reporter intensities. This does not change general analysis defaults.}
\details{The historical workflow assigns a fixed baseline to missing groups. These contrasts do not estimate observed abundance ratios. The returned B column is the native limma result. B_fixed_prior uses the study script coefficient variance of 4 and prior probability of 0.01. GSEA ranking and PCG64 sampling run in R. NES uses same-sign null scores. Nominal P uses the same-sign tail with a plus-one correction. Both P_same and P_legacy are exported.}
\value{A list containing a ProtVis_dataset snapshot, S4 to S9, sample information, PCA, enrichment and provenance.}
