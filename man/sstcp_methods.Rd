\name{sstcp_methods}
\alias{sstcp_methods}
\alias{predict.sstcp}
\alias{coef.sstcp}
\alias{vcov.sstcp}
\alias{confint.sstcp}
\alias{summary.sstcp}
\alias{print.sstcp}
\alias{print.summary.sstcp}
\alias{logLik.sstcp}
\alias{nobs.sstcp}
\title{Extract fitted quantities and predictions from an SST-CP model}
\description{Predict from fitted SST-CP models and extract coefficient, likelihood, and uncertainty summaries.}
\usage{
\method{predict}{sstcp}(object, newdata = NULL,
  type = c("marginal", "component0", "component1", "prior", "posterior", "threshold"), ...)
\method{coef}{sstcp}(object, ...)
\method{vcov}{sstcp}(object, method = c("OPG", "Louis"), ...)
\method{confint}{sstcp}(object, parm, level = 0.95,
  method = c("OPG", "Louis"), scale = c("original", "log-variance"), ...)
\method{summary}{sstcp}(object, method = c("OPG", "Louis"), ...)
\method{print}{sstcp}(x, ...)
\method{print}{summary.sstcp}(x, digits = max(3L, getOption("digits") - 3L), ...)
\method{logLik}{sstcp}(object, ...)
\method{nobs}{sstcp}(object, ...)
}
\arguments{
  \item{object}{An object returned by \code{\link{sstcp}}.}
  \item{x}{An SST-CP fit or its summary.}
  \item{newdata}{New long-format observations. Uses the fit data when omitted. Prior prediction only requires gate columns. Component means require time and mean covariates. Marginal means additionally require the gate. Posterior probabilities and threshold summaries also require subject IDs and outcomes.}
  \item{type}{Baseline marginal mean, either component mean, baseline probability (\code{"prior"}), trajectory-informed membership probability (\code{"posterior"}), or posterior mean threshold on the input score scale (\code{"threshold"}).}
  \item{method}{Subject score outer product (OPG) or Louis observed information.}
  \item{parm}{Optional names or positions of scalar parameters to return.}
  \item{level}{Confidence level between zero and one.}
  \item{scale}{Use Wald intervals on the original parameter scale or back-transform log-scale Wald intervals for the two variance parameters.}
  \item{digits}{Digits to print.}
  \item{...}{Additional arguments to generic methods.}
}
\details{
Predictions use the same scales and spline basis as training. Fitted mean curves
are defined on the fitted time range. All prediction types return one value
per row, in the original order. Posterior predictions use the entire supplied
trajectory and repeat the resulting subject summary on each row. The posterior mean threshold is a model-based descriptive summary.

\code{coef} reports the unit-normalized gate direction, threshold mean, threshold
variance, and measurement-error variance on the input scales. The direction has
a unit-norm constraint, so its joint covariance can be singular. Inference
inverts the full information in identifiable free coordinates, then applies the
delta method to these targets. Wald intervals apply to the fixed identifiable
interior model, with no calibration for a zero threshold variance test.
}
\value{
\code{predict} and \code{coef} return numeric vectors. \code{vcov} and \code{confint}
return matrices. \code{summary} returns a summary object with an estimate and SE
table, and records the reason for unavailable inference if applicable.
\code{logLik} returns observed log likelihood on the response scale with parameter
and subject counts. \code{nobs} returns the number of independent subjects.
The print methods return their inputs invisibly.
}
\seealso{\code{\link{sstcp}}, \code{\link{sstcp_effect}}}
