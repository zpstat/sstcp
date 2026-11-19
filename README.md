# sstcp

An R package for **Longitudinal Subgroup Analysis with Latent Subject-Specific
Thresholds** by Pu Zhang, Xingwei Tong, Jiao Jin and Jiakun Jiang.

The model fits two class-specific longitudinal mean trajectories with a shared
low-rank covariance kernel. A latent normal threshold induces a probit gate on
baseline variables. New subjects can receive a baseline probability using their
covariates. Posterior class probabilities additionally use their measurements.

## Install

Install the source from a checkout of this repository:

    git clone https://github.com/zpstat/sstcp.git
    R CMD INSTALL sstcp

A GitHub installation with the remotes package is also available to users with
repository access. Keep authentication credentials out of scripts.

    remotes::install_github("zpstat/sstcp")

## Example

    library(sstcp)
    d <- simulate_sstcp(n = 130, seed = 34)

    fit <- sstcp(d, id = "id", time = "time", response = "y",
                 gate = c("z1", "z2"), varying = "treatment",
                 q = 4, rank = 1,
                 control = sstcp_control(starts = 2))

    summary(fit)
    fit$attempts
    confint(fit, method = "Louis")

    baseline <- d[!duplicated(d$id), c("z1", "z2")]
    head(predict(fit, baseline, type = "prior"))
    head(predict(fit, d, type = "posterior"))

    curve <- sstcp_effect(fit, "treatment", seq(0, 1, length.out = 51),
                          type = "interaction", interval = "simultaneous")
    with(curve, {
        plot(time, estimate, type = "l", ylim = range(lower, upper),
             xlab = "Follow-up time", ylab = "Difference in treatment effects")
        lines(time, lower, lty = 2)
        lines(time, upper, lty = 2)
    })

The varying argument holds numeric covariates whose coefficients change over time.
The constant argument holds numeric covariates with time-constant coefficients.
The gate argument holds subject-level predictors. Its first variable anchors the
class labels and should have a nonzero gate slope. Mean covariates may also be gate
covariates if they are constant by subject. Rows with incomplete inputs must be
handled before fitting. Use sstcp_covariance() to obtain the fitted kernel on a grid.

## Estimation and inference

The implementation uses EM-type warm starts and then optimizes the observed
two-component likelihood. The fit retains per-start diagnostics. OPG and Louis
information are calculated at the same estimate in identifiable coordinates,
including the mean, gate and covariance nuisance parameters.

The inference methods cover a fixed, correctly specified, identifiable interior
model. A failed interior check suppresses confidence intervals. The spline
dimension and process rank are explicit inputs. A simultaneous band is for one
selected coefficient curve in its fixed basis. Zero-variance testing and inference
after model selection require separate methods.

See the R help pages for sstcp and sstcp_effect. Use citation("sstcp") to cite
the package. The example generator uses only simulated data.
