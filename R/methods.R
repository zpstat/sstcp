target_parameters <- function(object) {
    m <- object$model
    spec <- object$specification
    p <- unpack_model(object$parameters, m)
    # Convert the linear probit predictor back to the input covariate scale.
    a <- p$gate[-1L] / spec$gate_scale
    b <- p$gate[1L] - sum(a * spec$gate_center)
    len <- sqrt(sum(a^2))
    gamma <- a / len
    da <- diag(1 / spec$gate_scale, nrow = length(a))
    da[1L, 1L] <- da[1L, 1L] * p$gate[2L]
    da <- cbind(0, da)
    db <- c(1, -as.vector(crossprod(spec$gate_center, da[, -1L, drop = FALSE])))
    dlen <- as.vector(crossprod(gamma, da))
    dg <- (diag(length(a)) - tcrossprod(gamma)) %*% da / len
    target <- c(setNames(as.numeric(gamma), paste0("gamma:", spec$gate)),
                mu_c = -b / len, sigma_c2 = 1 / len^2,
                sigma2 = p$s * spec$y_scale^2)
    D <- matrix(0, length(target), m$p, dimnames = list(names(target), NULL))
    D[seq_len(length(a) + 2L), m$ig] <- rbind(dg, -db / len + b * dlen / len^2,
                                             -2 * dlen / len^3)
    D[length(target), m$ic[length(m$ic)]] <- target[["sigma2"]]
    list(value = target, jacobian = D)
}

free_covariance <- function(object, method) {
    if (!object$converged) {
        stop("The fit did not pass the interior checks. See object$attempts.", call. = FALSE)
    }
    J <- object$information[[method]]
    ev <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= max(1e-9, 1e-12 * max(ev))) {
        stop(method, " information is singular or ill-conditioned. ",
             "Inspect the design, rank and class separation.", call. = FALSE)
    }
    chol2inv(chol(J)) / object$n_subjects
}

coef.sstcp <- function(object, ...) target_parameters(object)$value

vcov.sstcp <- function(object, method = c("OPG", "Louis"), ...) {
    D <- target_parameters(object)$jacobian
    D %*% free_covariance(object, match.arg(method)) %*% t(D)
}

confidence_level <- function(level) {
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) {
        stop("level must be a number strictly between zero and one.", call. = FALSE)
    }
    level
}

confint.sstcp <- function(object, parm, level = 0.95, method = c("OPG", "Louis"),
                          scale = c("original", "log-variance"), ...) {
    level <- confidence_level(level)
    scale <- match.arg(scale)
    est <- coef(object)
    se <- sqrt(pmax(diag(vcov(object, method = match.arg(method))), 0))
    crit <- qnorm((1 + level) / 2)
    out <- cbind(lower = est - crit * se, upper = est + crit * se)
    if (scale == "log-variance") {
        v <- c("sigma_c2", "sigma2")
        out[v, ] <- exp(cbind(log(est[v]) - crit * se[v] / est[v],
                              log(est[v]) + crit * se[v] / est[v]))
    }
    if (missing(parm)) out else out[parm, , drop = FALSE]
}

logLik.sstcp <- function(object, ...) {
    structure(object$loglik, df = object$model$p, nobs = object$n_subjects, class = "logLik")
}

nobs.sstcp <- function(object, ...) object$n_subjects

print.sstcp <- function(x, ...) {
    cat("SST-CP longitudinal model\n")
    cat("Subjects:", x$n_subjects, "  Observations:", x$n_rows,
        "  Spline dimension:", x$specification$q, "  Covariance rank:", x$specification$rank, "\n")
    cat("Observed log likelihood:", format(x$loglik, digits = 7), "\n")
    cat("Interior checks:", if (x$converged) "passed" else "failed",
        "(start", x$selected_start, "of", nrow(x$attempts), ")\n\n")
    print(coef(x), ...)
    invisible(x)
}

summary.sstcp <- function(object, method = c("OPG", "Louis"), ...) {
    method <- match.arg(method)
    est <- coef(object)
    v <- tryCatch(vcov(object, method = method), error = identity)
    se <- if (inherits(v, "error")) rep(NA_real_, length(est)) else sqrt(pmax(0, diag(v)))
    structure(list(call = object$call, method = method, n = nobs(object),
                   coefficients = cbind(Estimate = est, SE = se),
                   logLik = logLik(object), converged = object$converged,
                   reason = if (inherits(v, "error")) conditionMessage(v),
                   attempts = object$attempts), class = "summary.sstcp")
}

print.summary.sstcp <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    print(x$call)
    cat("\nIndependent subjects:", x$n, "  Log likelihood:", format(x$logLik, digits = digits),
        "\nStandard errors:", x$method, "\n\n")
    print(x$coefficients, digits = digits)
    if (!is.null(x$reason)) cat("\n", x$reason, "\n", sep = "")
    invisible(x)
}

predict.sstcp <- function(object, newdata = NULL,
                           type = c("marginal", "component0", "component1",
                                    "prior", "posterior", "threshold"),
                           ...) {
    type <- match.arg(type)
    if (is.null(newdata)) newdata <- object$fitted_data
    if (!is.data.frame(newdata) || !nrow(newdata) || anyDuplicated(names(newdata))) {
        stop("newdata must be a nonempty data.frame with unique column names.", call. = FALSE)
    }
    spec <- object$specification
    p <- unpack_model(object$parameters, object$model)
    if (type %in% c("prior", "posterior", "threshold", "marginal")) {
        z <- gate_matrix(newdata, spec)
        prob <- as.vector(pnorm(cbind(1, z) %*% p$gate))
    }
    if (type == "prior") return(prob)
    design <- mean_design(newdata, spec)
    if (type %in% c("posterior", "threshold")) {
        if (!spec$id %in% names(newdata)) {
            stop("Posterior predictions require subject IDs.", call. = FALSE)
        }
        numeric_columns(newdata, spec$response)
        groups <- subject_groups(newdata[[spec$id]])
        check_gate_constant(z, groups)
        subjects <- make_subjects(groups, design, z,
                                  (newdata[[spec$response]] - spec$y_center) / spec$y_scale)
        prior_order <- order(unlist(groups, use.names = FALSE))
        state <- lapply(subjects, subject_state, p = p)
        value <- if (type == "posterior") {
            vapply(state, function(st) st$weights[2L], 0.0)
        } else {
            target <- coef(object)
            vapply(state, function(st) {
                ratios <- exp(dnorm(st$eta, log = TRUE) - st$log_gate)
                target[["mu_c"]] + sqrt(target[["sigma_c2"]]) *
                    (st$weights[1L] * ratios[1L] - st$weights[2L] * ratios[2L])
            }, 0.0)
        }
        return(unname(rep(value, lengths(groups))[prior_order]))
    }
    h <- ncol(design$X)
    mu0 <- as.vector(design$X %*% p$theta[seq_len(h)])
    diff <- as.vector(design$X %*% p$theta[h + seq_len(h)])
    mu <- switch(type, marginal = mu0 + prob * diff,
                 component0 = mu0, component1 = mu0 + diff)
    spec$y_center + spec$y_scale * mu
}

basis_at_times <- function(times, spec) {
    if (!is.numeric(times) || !is.null(dim(times)) || !length(times) || any(!is.finite(times))) {
        stop("times must be a nonempty numeric vector.", call. = FALSE)
    }
    mean_design_times <- (times - spec$time_min) / spec$time_scale
    if (any(mean_design_times < -1e-10 | mean_design_times > 1 + 1e-10)) {
        stop("times must be in the training time range.", call. = FALSE)
    }
    basis_matrix(pmin(1, pmax(0, mean_design_times)), spec$basis)
}

sstcp_effect <- function(object, variable, times,
                         type = c("reference", "subgroup", "interaction"),
                         interval = c("pointwise", "simultaneous", "none"),
                         level = 0.95, method = c("OPG", "Louis")) {
    type <- match.arg(type)
    interval <- match.arg(interval)
    method <- match.arg(method)
    level <- confidence_level(level)
    spec <- object$specification
    check_names(variable, "variable", single = TRUE)
    B <- basis_at_times(times, spec)
    if (variable %in% spec$varying) {
        ix <- match(variable, spec$varying) * spec$q + seq_len(spec$q)
    } else if (variable %in% spec$constant) {
        ix <- (1L + length(spec$varying)) * spec$q + match(variable, spec$constant)
        B <- matrix(1, nrow(B), 1L)
    } else {
        stop("variable must be a fitted varying or constant mean term.", call. = FALSE)
    }
    h <- length(object$model$im) / 2L
    C <- matrix(0, length(ix), object$model$p)
    if (type %in% c("reference", "subgroup")) C[cbind(seq_along(ix), ix)] <- 1
    if (type %in% c("interaction", "subgroup")) C[cbind(seq_along(ix), h + ix)] <- 1
    C <- C * spec$y_scale
    ans <- data.frame(time = times, estimate = as.vector(B %*% C %*% object$parameters))
    if (interval != "none") {
        V <- C %*% free_covariance(object, method) %*% t(C)
        se <- sqrt(pmax(0, rowSums((B %*% V) * B)))
        critical <- if (interval == "pointwise") qnorm((1 + level) / 2) else
            sqrt(qchisq(level, df = nrow(C)))
        ans$se <- se
        ans$lower <- ans$estimate - critical * se
        ans$upper <- ans$estimate + critical * se
    }
    ans
}

sstcp_covariance <- function(object, times, include_noise = FALSE) {
    if (!is.logical(include_noise) || length(include_noise) != 1L || is.na(include_noise)) {
        stop("include_noise must be TRUE or FALSE.", call. = FALSE)
    }
    spec <- object$specification
    p <- unpack_model(object$parameters, object$model)
    B <- basis_at_times(times, spec)
    K <- tcrossprod(B %*% p$L)
    if (include_noise) diag(K) <- diag(K) + p$s
    K * spec$y_scale^2
}
