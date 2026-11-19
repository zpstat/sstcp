\name{sstcp_effect}
\alias{sstcp_effect}
\alias{sstcp_covariance}
\title{Evaluate fitted effects and the covariance kernel}
\description{Compute component-specific effects, uncertainty bands, and the fitted within-subject covariance.}
\usage{
sstcp_effect(object, variable, times,
  type = c("reference", "subgroup", "interaction"),
  interval = c("pointwise", "simultaneous", "none"),
  level = 0.95, method = c("OPG", "Louis"))

sstcp_covariance(object, times, include_noise = FALSE)
}
\arguments{
  \item{object}{An object returned by \code{\link{sstcp}}.}
  \item{variable}{Name of a fitted mean covariate, for example a binary treatment.}
  \item{times}{Numeric vector of times within the training range, on its original scale.}
  \item{type}{A unit-change effect holding class fixed in the reference or second component, or the difference between those two effects.}
  \item{interval}{Pointwise confidence intervals, a simultaneous band for this one curve, or point estimates only.}
  \item{level}{Confidence level between zero and one.}
  \item{method}{Subject score outer product (OPG) or Louis observed information.}
  \item{include_noise}{Add independent measurement-error variance to the kernel diagonal.}
}
\details{
The simultaneous band uses a Wald ellipsoid for the coefficient block
of the selected curve. It concerns that curve in the fixed identifiable
basis. For a time-constant coefficient it reduces to the scalar Wald interval.
}
\value{
\code{sstcp_effect} returns a data frame containing times, estimates, and for
intervals also standard errors and lower and upper limits.
\code{sstcp_covariance} returns the fitted covariance matrix at the supplied times.
}
\seealso{\code{\link{sstcp}}, \code{\link{sstcp_methods}}}
