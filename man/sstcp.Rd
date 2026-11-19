\name{sstcp}
\alias{sstcp}
\alias{sstcp_control}
\title{Fit a longitudinal subgroup model with latent subject-specific thresholds}
\description{Fit the two-component longitudinal mixture and configure the multistart optimizer.}
\usage{
sstcp(data, id, time, response, gate, varying = character(),
      constant = character(), q = 4L, rank = 1L, standardize = TRUE,
      control = sstcp_control())

sstcp_control(starts = 3L, em_iterations = 30L, max_iterations = 500L,
              polish_iterations = 12L, score_tolerance = NULL)
}
\arguments{
  \item{data}{A long-format data frame with one row per observed outcome.}
  \item{id, time, response}{Names of the subject ID, numeric time, and numeric outcome columns.}
  \item{gate}{Names of numeric baseline covariates, constant within each subject. The first covariate anchors the component labels.}
  \item{varying}{Names of numeric mean covariates with time-varying coefficients. A time-varying intercept is included automatically.}
  \item{constant}{Names of numeric mean covariates with time-constant coefficients. May overlap with \code{gate}.}
  \item{q}{Fixed cubic spline basis dimension, at least four.}
  \item{rank}{Fixed positive rank of the common smooth process covariance, at most \code{q}.}
  \item{standardize}{Center and scale the gate inputs using one record per training subject. Reported threshold parameters are transformed to the original input units.}
  \item{control}{A list of fitting settings from \code{sstcp_control}.}
  \item{starts}{Number of deterministic starting gates.}
  \item{em_iterations}{Maximum number of EM-type warm-start iterations per start.}
  \item{max_iterations}{Maximum iterations for observed likelihood optimization per start.}
  \item{polish_iterations}{Maximum Newton refinement iterations per start.}
  \item{score_tolerance}{Maximum acceptable absolute component of the average subject score. The default is \eqn{10^{-3}/n}.}
}
\details{
The observed likelihood is a mixture of two Gaussian longitudinal densities.
The class-1 probability is \eqn{\Phi((Z^\top \gamma-\mu_c)/\sigma_c)}.
Both components share the same rank-constrained spline covariance and independent
measurement error. The second component adds a distinct intercept and covariate
coefficients to the reference component. The first coefficient of the gate is
constrained to be positive to fix the class labels. Choose an anchor covariate
with a nonzero gate effect.

Time is rescaled from the training range to \eqn{[0,1]}. The fitting procedure
uses EM warm starts, observed likelihood optimization, and a local score and
curvature check. It returns the largest finite likelihood found across starts.
The fit records whether that candidate passes the interior checks. This does
not certify a global maximum. Inference assumes a fixed, identifiable, correctly
specified interior model and an accurate estimate in the relevant neighborhood.
At least some subjects must have repeated observations. Missing values should be
handled before fitting, with an analysis-specific missing data strategy.
}
\value{
\code{sstcp} returns an object of class \code{"sstcp"} with the fitted model,
training specification, observed log likelihood, OPG and Louis information,
and an \code{attempts} table. A fit that fails the interior checks can be
inspected and used for point predictions. The information methods reject it.
\code{sstcp_control} returns a list of fitting settings.
}
\seealso{\code{\link{sstcp_methods}}, \code{\link{sstcp_effect}}, \code{\link{simulate_sstcp}}}
\examples{
d <- simulate_sstcp(n = 130, seed = 34)
fit <- sstcp(d, id = "id", time = "time", response = "y",
             gate = c("z1", "z2"), varying = "treatment",
             control = sstcp_control(starts = 2))
summary(fit)
head(predict(fit, type = "prior"))
head(predict(fit, type = "posterior"))
}
