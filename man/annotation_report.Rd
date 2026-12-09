\name{annotation_report}
\alias{annotation_report}
\title{Write a printable annotation QC report}
\usage{
annotation_report(result, file = "annotation_report.pdf")
}
\arguments{
\item{result}{A result from \code{\link{check_annotations}}.}
\item{file}{Path to the PDF to create.}
}
\value{The PDF path, invisibly.}
\description{
Writes a two-page portrait report covering sample outcomes, model feasibility,
misannotation detection, identity recovery, unknown detection and reference
calibration. Run \code{\link{check_annotations}} with
\code{diagnostics = TRUE} for the detailed holdout and calibration plots.
Unavailable sections are labelled.
}
\details{
Internal validation uses simulated errors and is not ground truth or a
sample-level probability. First-pass agreement is with annotated labels.
Estimated detection errors are exploratory projections, not confidence
intervals; simulated swaps may not represent real errors or unknown people.
Margins and unknown scores are plotted on their original scales.
}
