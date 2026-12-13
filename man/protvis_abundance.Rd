\name{protvis_group_counts}
\alias{protvis_group_counts}
\alias{protvis_cumulative_abundance}
\title{Group protein counts and cumulative abundance}
\description{Summarize a feature-by-sample matrix using explicit detection and aggregation rules.}
\usage{
protvis_group_counts(matrix, info, fields = "group", minimum = 1L,
  zero_missing = TRUE,
  statistic = c("minimum", "maximum", "mean", "median"))

protvis_cumulative_abundance(matrix, info, fields = "group",
  scale = c("linear", "log2"), aggregation = c("mean", "sum"))
}
\arguments{
\item{matrix}{Numeric matrix or data frame with unique protein row names and sample column names.}
\item{info}{Sample metadata with a unique sample_id column matching the matrix.}
\item{fields}{Metadata columns defining the groups.}
\item{minimum}{Number of observed replicates required for a protein to be counted.}
\item{zero_missing}{Count zero as missing. Set to FALSE for valid log-scale zeros.}
\item{statistic}{Use the minimum detection rule or summarize per-sample counts by maximum, mean or median.}
\item{scale}{Use linear intensities or invert unshifted log2 intensities before aggregation.}
\item{aggregation}{Average observed intensities or sum them for each protein within each group.}
}
\value{A data frame of group counts or a ranked table including protein IDs, fractions and cumulative shares.}
\details{Use measured values before imputation. The cumulative calculation omits missing measurements and excludes proteins with no positive aggregate. Ties are ordered by ID. It treats linear zeros as observed values. Replace zeros by NA first when the source uses zero as a missing sentinel.}
\examples{
m <- matrix(c(1, 2, 3, 4), 2, dimnames = list(c("P1", "P2"), c("A", "B")))
s <- data.frame(sample_id = c("A", "B"), group = c("WT", "WT"))
protvis_group_counts(m, s, minimum = 2)
protvis_cumulative_abundance(m, s)
}
