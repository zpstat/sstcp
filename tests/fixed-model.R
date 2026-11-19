library(sstcp)

# Check the analytic gradient and Louis information with two latent factors,
# three gate variables and both mean term types.
d <- simulate_sstcp(n = 20, seed = 5)
d$extra_gate <- rep(rnorm(20), each = 6)
data <- sstcp:::training_design(d, "id", "time", "y", "treatment", "z2",
                                 c("z1", "z2", "extra_gate"), 4L, 2L, TRUE)
p <- sstcp:::initial_model(data$subjects, data$spec, 1L)
p$L <- matrix(c(0.1, 0.05, 0.7, 0.15, -0.02, 0.5, 0.07, 0.2), 4, 2)
p$gate <- c(-0.3, 1.2, -0.17, 0.15)
m <- sstcp:::factor_coordinates(p$L, length(p$theta), length(p$gate))
x <- sstcp:::pack_model(p, m)
stopifnot(max(abs(tcrossprod(sstcp:::unpack_model(x, m)$L) - tcrossprod(p$L))) < 1e-10)
evaluate <- function(x) sstcp:::likelihood_eval(x, data$subjects, m)
ev <- sstcp:::likelihood_eval(x, data$subjects, m, hessian = TRUE, scores = TRUE)
D <- diag(1e-5, length(x))
numeric_score <- vapply(seq_along(x), function(j)
    (evaluate(x + D[, j])$value - evaluate(x - D[, j])$value) / 2e-5, 0.0)
numeric_hessian <- vapply(seq_along(x), function(j)
    (evaluate(x + D[, j])$gradient - evaluate(x - D[, j])$gradient) / 2e-5,
    numeric(length(x)))
stopifnot(max(abs(numeric_score - ev$gradient)) < 1e-6,
          max(abs(numeric_hessian - ev$hessian)) < 1e-5,
          max(abs(colMeans(ev$scores) + ev$gradient)) < 1e-10)

d <- simulate_sstcp(n = 130, seed = 34)
d$z1 <- d$z1 * 3 + 4
d$z2 <- d$z2 / 2 - 2
fit <- sstcp(d, "id", "time", "y", gate = c("z1", "z2"), varying = "treatment",
              control = sstcp_control(starts = 2))
prior <- predict(fit, d, type = "prior")
post <- predict(fit, d, type = "posterior")
rev_order <- rev(seq_len(nrow(d)))
stopifnot(fit$converged, nobs(fit) == 130L,
          max(abs(post - predict(fit, d[rev_order, ], type = "posterior")[rev_order])) < 1e-10,
          mean((post > 0.5) == d$true_class) > 0.85)
co <- coef(fit)
index <- with(d, z1 * co[["gamma:z1"]] + z2 * co[["gamma:z2"]])
stopifnot(max(abs(prior - pnorm((index - co[["mu_c"]]) / sqrt(co[["sigma_c2"]])))) < 1e-10)
numeric_target <- vapply(seq_along(fit$parameters), function(j) {
    a <- b <- fit
    a$parameters[j] <- a$parameters[j] + 1e-5
    b$parameters[j] <- b$parameters[j] - 1e-5
    (coef(a) - coef(b)) / 2e-5
}, numeric(length(co)))
stopifnot(max(abs(numeric_target - sstcp:::target_parameters(fit)$jacobian)) < 1e-6)
for (method in c("OPG", "Louis")) {
    V <- vcov(fit, method)
    ci <- confint(fit, method = method, scale = "log-variance")
    stopifnot(all(is.finite(V)), all(diag(V) >= 0),
              all(ci[c("sigma2", "sigma_c2"), ] > 0))
}
time <- seq(0, 1, length.out = 11)
curves <- sstcp_effect(fit, "treatment", time, type = "interaction")
band <- sstcp_effect(fit, "treatment", time, type = "interaction", interval = "simultaneous")
stopifnot(all(band$lower < curves$lower), all(band$upper > curves$upper),
          min(eigen(sstcp_covariance(fit, time, TRUE), symmetric = TRUE)$values) > 0)
