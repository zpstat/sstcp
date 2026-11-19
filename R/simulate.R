simulate_sstcp <- function(n = 160L, visits = 6L, seed = NULL) {
    n <- integer_arg(n, "n", 2L)
    visits <- integer_arg(visits, "visits", 3L)
    if (!is.null(seed)) set.seed(integer_arg(seed, "seed", 0L))
    subjects <- data.frame(id = seq_len(n), treatment = rbinom(n, 1, 0.5),
                           z1 = rnorm(n), z2 = rnorm(n))
    prob <- pnorm(1.6 * subjects$z1 - 0.7 * subjects$z2 - 0.2)
    membership <- rbinom(n, 1, prob)
    process <- rnorm(n)
    i <- rep(seq_len(n), each = visits)
    time <- unlist(lapply(seq_len(n), function(j)
        c(0, sort(runif(visits - 2L)), 1)), use.names = FALSE)
    D <- subjects$treatment[i]
    group <- membership[i]
    mu <- -0.2 + 0.7 * time + D * (0.3 + 0.2 * time) +
        group * (1.7 - 0.5 * time + D * (0.9 - 0.3 * time))
    out <- subjects[i, , drop = FALSE]
    out$time <- time
    out$y <- mu + 0.45 * (1 + time) * process[i] + rnorm(length(time), sd = 0.32)
    out$true_class <- group
    out$true_prior <- prob[i]
    rownames(out) <- NULL
    out[, c("id", "time", "y", "treatment", "z1", "z2", "true_class", "true_prior")]
}
