\name{simulate_sstcp}
\alias{simulate_sstcp}
\title{Generate a synthetic longitudinal SST-CP example}
\description{Simulate a reproducible data set with repeated observations and a covariate-dependent latent class.}
\usage{simulate_sstcp(n = 160L, visits = 6L, seed = NULL)}
\arguments{
  \item{n}{Number of independent subjects.}
  \item{visits}{Number of visits per subject, at least three. The first and last times are 0 and 1. Intermediate visits are irregular.}
  \item{seed}{Optional integer random seed. If supplied, calls \code{set.seed}.}
}
\details{
This generates one synthetic example with two gate variables, a binary
treatment, a rank-one within-subject process and independent measurement error.
}
\value{
A data frame with \code{id}, \code{time}, \code{y}, \code{treatment},
\code{z1}, \code{z2}, \code{true_class} and \code{true_prior}. The last two columns
are simulation truth for evaluation and are unnecessary for fitting.
}
\examples{
head(simulate_sstcp(n = 10, seed = 123))
}
