# The observed-data likelihood integrates over class and Gaussian process.
# A triangular factor block removes the covariance's rotation redundancy.
log_sum_pair <- function(a, b) {
    m <- max(a, b)
    m + log1p(exp(min(a, b) - m))
}

factor_coordinates <- function(L, mean_dim, gate_dim) {
    q <- nrow(L)
    rank <- ncol(L)
    piv <- qr(t(L), LAPACK = TRUE)$pivot[seq_len(rank)]
    perm <- c(piv, setdiff(seq_len(q), piv))
    Q <- qr.Q(qr(t(L[piv, , drop = FALSE]), tol = 1e-12))
    F <- L %*% Q
    pivot_diag <- F[cbind(piv, seq_len(rank))]
    if (any(abs(pivot_diag) <= 1e-10)) stop("Singular covariance factor chart.")
    F <- sweep(F, 2, sign(pivot_diag), "*")
    positions <- which(lower.tri(matrix(0, q, rank), diag = TRUE), arr.ind = TRUE)
    factor_log <- positions[, 1L] == positions[, 2L]
    positions[, 1L] <- perm[positions[, 1L]]
    gate_ix <- mean_dim + seq_len(gate_dim)
    cov_ix <- mean_dim + gate_dim + seq_len(nrow(positions) + 1L)
    list(L = F, q = q, rank = rank, pos = positions, factor_log = factor_log,
         im = seq_len(mean_dim), ig = gate_ix, ic = cov_ix, p = max(cov_ix),
         pivots = piv)
}

pack_model <- function(p, m) {
    # Align component labels to the constraint that the first gate slope is positive.
    if (p$gate[2L] < 0) {
        h <- length(m$im) / 2L
        gap <- p$theta[h + seq_len(h)]
        p$theta <- c(p$theta[seq_len(h)] + gap, -gap)
        p$gate <- -p$gate
    }
    a <- p$gate
    a[2L] <- log(max(a[2L], 1e-5))
    f <- m$L[m$pos]
    f[m$factor_log] <- log(f[m$factor_log])
    c(p$theta, a, f, log(p$s))
}

unpack_model <- function(x, m) {
    a <- x[m$ig]
    a[2L] <- exp(a[2L])
    f <- x[head_index(m$ic)]
    f[m$factor_log] <- exp(f[m$factor_log])
    L <- matrix(0, m$q, m$rank)
    L[m$pos] <- f
    list(theta = x[m$im], gate = a, L = L, s = exp(x[m$ic[length(m$ic)]]))
}

head_index <- function(x) x[-length(x)]

subject_state <- function(d, p) {
    F <- d$B %*% p$L
    ch <- chol(tcrossprod(F) + diag(p$s, length(d$y)))
    V <- chol2inv(ch)
    e <- lapply(d$W, function(W) d$y - as.vector(W %*% p$theta))
    v <- lapply(e, function(r) as.vector(V %*% r))
    lf <- vapply(seq_len(2L), function(g) -0.5 *
        (length(d$y) * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(e[[g]] * v[[g]])), 0.0)
    eta <- sum(c(1, d$z) * p$gate)
    logs <- pnorm(c(-eta, eta), log.p = TRUE)
    ll <- log_sum_pair(logs[1L] + lf[1L], logs[2L] + lf[2L])
    list(F = F, ch = ch, inv = V, v = v, eta = eta, log_gate = logs,
         ll = ll, weights = exp(logs + lf - ll))
}

likelihood_eval <- function(x, data, m, hessian = FALSE, scores = FALSE) {
    p <- unpack_model(x, m)
    n <- length(data)
    total <- 0
    grad <- numeric(m$p)
    H <- if (hessian) matrix(0, m$p, m$p)
    S <- if (scores) matrix(0, n, m$p)
    pos <- m$pos
    nf <- nrow(pos)
    nc <- nf + 1L
    chain <- rep(1, nf)
    chain[m$factor_log] <- p$L[pos][m$factor_log]

    for (i in seq_along(data)) {
        d <- data[[i]]
        st <- subject_state(d, p)
        total <- total + st$ll
        V <- st$inv
        F <- st$F
        fd <- sweep(d$B[, pos[, 1L], drop = FALSE], 2, chain, "*")
        Fc <- F[, pos[, 2L], drop = FALSE]
        tr_factor <- 2 * colSums(fd * (V %*% Fc))
        eta_d <- c(1, d$z)
        eta_d[2L] <- eta_d[2L] * p$gate[2L]

        if (hessian) {
            ni <- length(d$y)
            D <- lapply(seq_len(nf), function(j)
                tcrossprod(fd[, j], Fc[, j]) + tcrossprod(Fc[, j], fd[, j]))
            D[[nc]] <- diag(p$s, ni)
            Uinv <- backsolve(st$ch, diag(ni))
            white <- vapply(D, function(A) as.vector(crossprod(Uinv, A %*% Uinv)),
                            numeric(ni * ni))
            trace_gram <- crossprod(white)
            same_col <- outer(pos[, 2L], pos[, 2L], "==")
            fd_V_fd <- crossprod(fd, V %*% fd)
        }
        component_scores <- matrix(0, m$p, 2L)
        for (g in seq_len(2L)) {
            sign_g <- if (g == 2L) 1 else -1
            teta <- sign_g * st$eta
            mills <- exp(dnorm(teta, log = TRUE) - st$log_gate[g])
            score_eta <- sign_g * mills
            v <- st$v[[g]]
            u1 <- as.vector(crossprod(fd, v))
            u2 <- as.vector(crossprod(Fc, v))
            cov_score <- c(u1 * u2 - tr_factor / 2,
                           p$s / 2 * (sum(v^2) - sum(diag(V))))
            component_scores[m$im, g] <- crossprod(d$W[[g]], v)
            component_scores[m$ig, g] <- score_eta * eta_d
            component_scores[m$ic, g] <- cov_score
            if (hessian) {
                Hg <- matrix(0, m$p, m$p)
                Hg[m$im, m$im] <- crossprod(d$W[[g]], V %*% d$W[[g]])
                G <- mills * (teta + mills) * tcrossprod(eta_d)
                G[2L, 2L] <- G[2L, 2L] - score_eta * eta_d[2L]
                Hg[m$ig, m$ig] <- G
                Tv <- cbind(sweep(fd, 2, u2, "*") + sweep(Fc, 2, u1, "*"), p$s * v)
                C <- crossprod(Tv, V %*% Tv) - trace_gram / 2
                C[seq_len(nf), seq_len(nf)] <- C[seq_len(nf), seq_len(nf)] -
                    same_col * (tcrossprod(u1) - fd_V_fd)
                diag(C) <- diag(C) - c(ifelse(m$factor_log, cov_score[seq_len(nf)], 0),
                                       cov_score[nc])
                Hg[m$ic, m$ic] <- C
                MC <- crossprod(d$W[[g]], V %*% Tv)
                Hg[m$im, m$ic] <- MC
                Hg[m$ic, m$im] <- t(MC)
                H <- H + st$weights[g] * Hg
            }
        }
        score <- as.vector(component_scores %*% st$weights)
        grad <- grad + score
        if (scores) S[i, ] <- score
        if (hessian) {
            H <- H - prod(st$weights) * tcrossprod(component_scores[, 2L] -
                                                     component_scores[, 1L])
        }
    }
    list(value = -total / n, gradient = -grad / n, loglik = total,
         hessian = if (hessian) (H + t(H)) / (2 * n), scores = S)
}
