# Construct model inputs with basis and scaling conventions fixed by training.
integer_arg <- function(x, name, min) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < min || x > .Machine$integer.max || x != trunc(x)) {
        stop(name, " must be a single integer >= ", min, ".", call. = FALSE)
    }
    as.integer(x)
}

positive_arg <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
        stop(name, " must be a positive finite scalar.", call. = FALSE)
    }
    x
}

time_basis_spec <- function(q) {
    knots <- c(rep(0, 4), seq(0, 1, length.out = q - 2L)[-c(1L, q - 2L)],
               rep(1, 4))
    raw <- splineDesign(knots, seq(0, 1, length.out = 2001), ord = 4)
    transform <- backsolve(chol(crossprod(raw) / nrow(raw)), diag(q))
    list(knots = knots, transform = transform)
}

basis_matrix <- function(t, basis) {
    splineDesign(basis$knots, t, ord = 4) %*% basis$transform
}

check_names <- function(x, arg, required = FALSE, single = FALSE) {
    if (!is.character(x) || anyNA(x) || any(!nzchar(x)) ||
        anyDuplicated(x) || (required && !length(x)) ||
        (single && length(x) != 1L)) {
        stop("Invalid column names for ", arg, ".", call. = FALSE)
    }
}

numeric_columns <- function(data, names) {
    if (!all(names %in% colnames(data))) {
        stop("Missing columns: ", paste(setdiff(names, colnames(data)), collapse = ", "),
             call. = FALSE)
    }
    for (nm in names) {
        x <- data[[nm]]
        if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x))) {
            stop("Column ", nm, " must contain finite numeric values.", call. = FALSE)
        }
    }
}

subject_groups <- function(x) {
    if (anyNA(x) || !is.null(dim(x)) || !is.atomic(x)) {
        stop("Subject IDs must be an atomic vector with no missing values.", call. = FALSE)
    }
    ids <- unique(x)
    split(seq_along(x), factor(match(x, ids), levels = seq_along(ids)))
}

gate_matrix <- function(data, spec) {
    numeric_columns(data, spec$gate)
    z <- as.matrix(data[, spec$gate, drop = FALSE])
    sweep(sweep(z, 2, spec$gate_center), 2, spec$gate_scale, "/")
}

mean_design <- function(data, spec) {
    numeric_columns(data, unique(c(spec$time, spec$varying, spec$constant)))
    t <- (data[[spec$time]] - spec$time_min) / spec$time_scale
    if (any(t < -1e-10 | t > 1 + 1e-10)) {
        stop("Prediction times must be within the training time range.", call. = FALSE)
    }
    B <- basis_matrix(pmin(1, pmax(0, t)), spec$basis)
    X <- do.call(cbind, c(list(B), lapply(spec$varying, function(v) B * data[[v]]),
                          if (length(spec$constant)) {
                              list(as.matrix(data[, spec$constant, drop = FALSE]))
                          }))
    list(B = B, X = X)
}

training_design <- function(data, id, time, response, varying, constant, gate,
                            q, rank, standardize) {
    if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
        stop("data must be a nonempty data.frame with unique column names.", call. = FALSE)
    }
    check_names(id, "id", single = TRUE)
    check_names(time, "time", single = TRUE)
    check_names(response, "response", single = TRUE)
    check_names(varying, "varying")
    check_names(constant, "constant")
    check_names(gate, "gate", required = TRUE)
    cols <- c(id, time, response)
    if (anyDuplicated(cols) || any(cols %in% c(varying, constant, gate)) ||
        any(varying %in% constant) || !id %in% names(data)) {
        stop("Use distinct id/time/response columns and disjoint mean terms.", call. = FALSE)
    }
    numeric_columns(data, unique(c(time, response, varying, constant, gate)))
    groups <- subject_groups(data[[id]])
    if (length(groups) < length(gate) + 2L || all(lengths(groups) < 2L)) {
        stop("The model needs repeated observations and enough independent subjects.",
             call. = FALSE)
    }
    first <- vapply(groups, function(i) i[1L], 1L)
    z <- as.matrix(data[, gate, drop = FALSE])
    check_gate_constant(z, groups)
    center <- if (standardize) colMeans(z[first, , drop = FALSE]) else rep(0, ncol(z))
    scale <- if (standardize) apply(z[first, , drop = FALSE], 2, sd) else rep(1, ncol(z))
    if (any(!is.finite(scale) | scale <= 0)) {
        stop("Gate covariates must have finite, positive scales.", call. = FALSE)
    }
    span <- range(data[[time]])
    if (diff(span) <= 0 || !is.finite(diff(span))) {
        stop("Observation times must span a finite nonzero interval.", call. = FALSE)
    }
    y <- data[[response]]
    ys <- sd(y)
    if (!is.finite(ys) || ys <= 0) stop("The response must vary.", call. = FALSE)
    spec <- list(id = id, time = time, response = response, varying = varying,
                 constant = constant, gate = gate, gate_center = setNames(center, gate),
                 gate_scale = setNames(scale, gate), time_min = span[1L], time_scale = diff(span),
                 y_center = mean(y), y_scale = ys, basis = time_basis_spec(q), q = q, rank = rank)
    z <- gate_matrix(data, spec)
    if (qr(cbind(1, z[first, , drop = FALSE]))$rank < length(gate) + 1L) {
        stop("The baseline gate design is rank deficient.", call. = FALSE)
    }
    m <- mean_design(data, spec)
    if (qr(m$X)$rank < ncol(m$X)) {
        stop("The mean design is rank deficient. Check covariates or lower q.", call. = FALSE)
    }
    subjects <- make_subjects(groups, m, z, (y - spec$y_center) / spec$y_scale)
    list(spec = spec, subjects = subjects)
}

check_gate_constant <- function(z, groups) {
    first <- vapply(groups, function(i) i[1L], 1L)
    reference <- rep(first, lengths(groups))[order(unlist(groups, use.names = FALSE))]
    if (any(z != z[reference, , drop = FALSE])) {
        stop("Gate covariates must be constant within each subject.", call. = FALSE)
    }
}

make_subjects <- function(groups, m, z, y) {
    lapply(groups, function(ix) {
        B <- m$B[ix, , drop = FALSE]
        X <- m$X[ix, , drop = FALSE]
        list(B = B, BtB = crossprod(B), z = z[ix[1L], ], y = y[ix],
             W = list(cbind(X, 0 * X), cbind(X, X)))
    })
}
