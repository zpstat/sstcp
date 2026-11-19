sstcp_control <- function(starts = 3L, em_iterations = 30L, max_iterations = 500L,
                          polish_iterations = 12L, score_tolerance = NULL) {
    if (!is.null(score_tolerance)) positive_arg(score_tolerance, "score_tolerance")
    list(starts = integer_arg(starts, "starts", 1L),
         em_iterations = integer_arg(em_iterations, "em_iterations", 0L),
         max_iterations = integer_arg(max_iterations, "max_iterations", 1L),
         polish_iterations = integer_arg(polish_iterations, "polish_iterations", 0L),
         score_tolerance = score_tolerance)
}

solve_normal <- function(A, b) {
    ch <- tryCatch(chol((A + t(A)) / 2), error = function(e) NULL)
    if (is.null(ch)) {
        # Stabilize warm starts only. The final likelihood has no penalty.
        ch <- chol((A + t(A)) / 2 + diag(1e-9 * max(1, max(diag(A))), nrow(A)))
    }
    backsolve(ch, forwardsolve(t(ch), b))
}

initial_model <- function(subjects, spec, start) {
    mean_dim <- ncol(subjects[[1L]]$W[[1L]])
    gate_dim <- length(spec$gate) + 1L
    slopes <- numeric(gate_dim - 1L)
    slopes[1L] <- c(1, 0.65, 1.5)[1L + (start - 1L) %% 3L]
    if (length(slopes) > 1L) {
        slopes[2L] <- if (start == 1L) 0 else
            (-1)^(start + 1L) * (0.35 + 0.15 * ((start - 2L) %/% 2L))
        if (length(slopes) > 2L && start > 3L) {
            slopes[3:length(slopes)] <- 0.2 * sin(start * seq_len(length(slopes) - 2L))
        }
    }
    gate <- c(c(0, -0.35, 0.35)[1L + (start - 1L) %% 3L], slopes)
    L <- diag(spec$q)[, seq_len(spec$rank), drop = FALSE] *
        sqrt(0.35 / spec$rank)
    p <- list(theta = numeric(mean_dim), gate = gate, L = L, s = 0.65)
    state <- lapply(subjects, subject_state, p = p)
    p <- update_mean(subjects, p, state)
    p
}

update_mean <- function(subjects, p, state) {
    d <- length(p$theta)
    A <- matrix(0, d, d)
    rhs <- numeric(d)
    for (i in seq_along(subjects)) {
        Xi <- subjects[[i]]
        st <- state[[i]]
        for (g in seq_len(2L)) {
            W <- Xi$W[[g]]
            VW <- st$inv %*% W
            A <- A + st$weights[g] * crossprod(W, VW)
            rhs <- rhs + st$weights[g] * as.vector(crossprod(VW, Xi$y))
        }
    }
    p$theta <- as.vector(solve_normal(A, rhs))
    p
}

update_factor <- function(subjects, p, state) {
    q <- nrow(p$L)
    rank <- ncol(p$L)
    A <- matrix(0, q * rank, q * rank)
    rhs <- matrix(0, q, rank)
    moments <- vector("list", length(subjects))
    tr_R <- 0
    N <- 0
    for (i in seq_along(subjects)) {
        d <- subjects[[i]]
        st <- state[[i]]
        e <- lapply(d$W, function(W) d$y - as.vector(W %*% p$theta))
        R <- st$weights[1L] * tcrossprod(e[[1L]]) + st$weights[2L] * tcrossprod(e[[2L]])
        G <- st$inv %*% st$F
        Ebb <- diag(rank) - crossprod(st$F, G) + crossprod(G, R %*% G)
        Ebb <- (Ebb + t(Ebb)) / 2
        A <- A + kronecker(Ebb, d$BtB)
        rhs <- rhs + crossprod(d$B, R %*% G)
        moments[[i]] <- Ebb
        tr_R <- tr_R + sum(diag(R))
        N <- N + length(d$y)
    }
    L <- matrix(solve_normal(A, as.vector(rhs)), q, rank)
    ss <- tr_R - 2 * sum(L * rhs)
    for (i in seq_along(subjects)) {
        ss <- ss + sum(crossprod(L, subjects[[i]]$BtB %*% L) * moments[[i]])
    }
    p$L <- L
    p$s <- max(ss / N, 1e-6)
    p
}

update_gate <- function(Z, a, weights) {
    objective <- function(a) {
        eta <- as.vector(Z %*% a)
        sum(weights[, 1L] * pnorm(-eta, log.p = TRUE) +
            weights[, 2L] * pnorm(eta, log.p = TRUE))
    }
    for (i in seq_len(25L)) {
        eta <- as.vector(Z %*% a)
        rp <- exp(dnorm(eta, log = TRUE) - pnorm(eta, log.p = TRUE))
        rm <- exp(dnorm(eta, log = TRUE) - pnorm(-eta, log.p = TRUE))
        g <- crossprod(Z, weights[, 2L] * rp - weights[, 1L] * rm)
        if (max(abs(g)) / nrow(Z) < 1e-8) break
        w <- pmax(weights[, 2L] * rp * (eta + rp) +
                  weights[, 1L] * rm * (rm - eta), 1e-12)
        step <- as.vector(solve_normal(crossprod(Z, w * Z), g))
        base <- objective(a)
        accepted <- FALSE
        for (j in 0:24) {
            trial <- a + step * 2^-j
            value <- objective(trial)
            if (is.finite(value) && value >= base - 1e-10) {
                accepted <- TRUE
                break
            }
        }
        if (!accepted) break
        a <- trial
        if (max(abs(step)) * 2^-j < 1e-8) break
    }
    a
}

warm_start <- function(subjects, p, iterations) {
    Z <- cbind(1, do.call(rbind, lapply(subjects, function(d) d$z)))
    for (it in seq_len(iterations)) {
        state <- lapply(subjects, subject_state, p = p)
        prev_ll <- sum(vapply(state, function(st) st$ll, 0.0))
        proposal <- update_mean(subjects, p, state)
        proposal <- update_factor(subjects, proposal, state)
        weights <- do.call(rbind, lapply(state, function(st) st$weights))
        proposal$gate <- update_gate(Z, p$gate, weights)
        accepted <- FALSE
        for (j in 0:20) {
            trial <- Map(function(old, new) old + (new - old) * 2^-j, p, proposal)
            st <- lapply(subjects, subject_state, p = trial)
            ll <- sum(vapply(st, function(x) x$ll, 0.0))
            if (is.finite(ll) && ll >= prev_ll - 1e-8) {
                accepted <- TRUE
                break
            }
        }
        if (!accepted) break
        p <- trial
        if (abs(ll - prev_ll) / length(subjects) < 1e-7) break
    }
    p
}

fit_start <- function(subjects, spec, start, control, tol) {
    ini <- initial_model(subjects, spec, start)
    p <- warm_start(subjects, ini, control$em_iterations)
    m <- factor_coordinates(p$L, length(p$theta), length(p$gate))
    x <- pack_model(p, m)
    lower <- rep(-Inf, m$p)
    upper <- rep(Inf, m$p)
    lower[m$ig] <- -100
    upper[m$ig] <- 100
    lower[m$ig[2L]] <- -12
    upper[m$ig[2L]] <- 5
    lower[m$ic] <- -30
    upper[m$ic] <- 30
    bounded_log <- m$ic[c(m$factor_log, TRUE)]
    lower[bounded_log] <- -14
    upper[bounded_log] <- 6
    x <- pmin(upper - 1e-6, pmax(lower + 1e-6, x))

    latest <- NULL
    at <- NULL
    evaluate <- function(x) {
        if (is.null(at) || !identical(x, at)) {
            latest <<- likelihood_eval(x, subjects, m)
            at <<- x
        }
        latest
    }
    opt <- optim(x, function(x) evaluate(x)$value, function(x) evaluate(x)$gradient,
                 method = "L-BFGS-B", lower = lower, upper = upper,
                 control = list(maxit = control$max_iterations, pgtol = tol / 10,
                                factr = 1, lmm = 15))
    x <- opt$par
    for (it in seq_len(control$polish_iterations)) {
        ev <- likelihood_eval(x, subjects, m, hessian = TRUE)
        if (max(abs(ev$gradient)) <= tol) break
        e <- eigen(ev$hessian, symmetric = TRUE)
        floor <- max(1e-6, max(e$values) * 1e-6)
        direction <- as.vector(e$vectors %*%
            (crossprod(e$vectors, ev$gradient) / pmax(e$values, floor)))
        descent <- sum(direction * ev$gradient)
        accepted <- FALSE
        for (j in 0:24) {
            step <- 2^-j
            trial <- x - step * direction
            if (all(trial > lower & trial < upper) &&
                evaluate(trial)$value <= ev$value - 1e-4 * step * descent + 1e-13) {
                accepted <- TRUE
                break
            }
        }
        if (!accepted) break
        x <- trial
    }
    ev <- likelihood_eval(x, subjects, m, hessian = TRUE, scores = TRUE)
    score <- max(abs(ev$gradient))
    margin <- min(x - lower, upper - x)
    min_curvature <- min(eigen(ev$hessian, symmetric = TRUE, only.values = TRUE)$values)
    ok <- score <= tol && margin > 1e-5 && min_curvature > 1e-9
    list(x = x, model = m, ev = ev, logLik = ev$loglik, score = score,
         bound_margin = margin, curvature = min_curvature, optimizer = opt$convergence,
         status = if (ok) "converged" else "failed_interior_check", message = "")
}

sstcp <- function(data, id, time, response, gate, varying = character(),
                  constant = character(), q = 4L, rank = 1L, standardize = TRUE,
                  control = sstcp_control()) {
    cl <- match.call()
    q <- integer_arg(q, "q", 4L)
    rank <- integer_arg(rank, "rank", 1L)
    if (rank > q) stop("rank cannot exceed q.", call. = FALSE)
    if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
        stop("standardize must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.list(control) || !all(names(control) %in% names(sstcp_control())) ||
        (length(control) && is.null(names(control)))) {
        stop("control must be a named list of sstcp_control settings.", call. = FALSE)
    }
    control <- do.call(sstcp_control, control)
    input <- training_design(data, id, time, response, varying, constant, gate,
                             q, rank, standardize)
    n <- length(input$subjects)
    tol <- if (is.null(control$score_tolerance)) 1e-3 / n else control$score_tolerance
    fits <- lapply(seq_len(control$starts), function(start) {
        tryCatch(fit_start(input$subjects, input$spec, start, control, tol),
                 error = function(e) list(status = "numerical_error", logLik = NA_real_,
                     score = NA_real_, bound_margin = NA_real_, curvature = NA_real_,
                     optimizer = NA_integer_, message = conditionMessage(e)))
    })
    attempts <- do.call(rbind, lapply(seq_along(fits), function(k) {
        f <- fits[[k]]
        data.frame(start = k, status = f$status, logLik = f$logLik, score = f$score,
                   curvature = f$curvature, bound_margin = f$bound_margin,
                   optimizer = f$optimizer, message = f$message)
    }))
    finite <- which(is.finite(attempts$logLik))
    if (!length(finite)) {
        stop("All fits failed: ", paste(unique(attempts$message), collapse = "; "),
             call. = FALSE)
    }
    best <- finite[which.max(attempts$logLik[finite])]
    fit <- fits[[best]]
    # Densities are optimized on standardized Y. Return the original-scale likelihood.
    attempts$logLik <- attempts$logLik - nrow(data) * log(input$spec$y_scale)
    out <- structure(list(call = cl, specification = input$spec, parameters = fit$x,
                          model = fit$model, loglik = attempts$logLik[best],
                          information = list(OPG = crossprod(fit$ev$scores) / n,
                                             Louis = fit$ev$hessian),
                          converged = fit$status == "converged", attempts = attempts,
                          selected_start = best, score_tolerance = tol,
                          n_subjects = n, n_rows = nrow(data),
                          fitted_data = data[, unique(c(id, time, response, gate, varying, constant)),
                                             drop = FALSE]), class = "sstcp")
    if (!out$converged) {
        warning("Best-likelihood fit did not pass the interior checks. See fit$attempts. ",
                "Information-based intervals are unavailable.", call. = FALSE)
    }
    out
}
