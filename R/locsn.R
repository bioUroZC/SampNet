# locCSN (Wang, Choi and Roeder 2021, PNAS 118:e2113178118,
# doi:10.1073/pnas.2113178118). Windows start from the CSN quantile box, then
# are iterated: w_x = SD of x over the current y-window (and vice versa),
# B_x = {i : |X_ix - X_jx| <= w_x}. Edges whose windows do not stabilise within
# `max_iter` iterations use the first iteration's windows. z is set to 0 when
# either feature is zero in the target sample.
# Unspecified in the paper, chosen here: max_iter = 10, upper-tail threshold,
# alpha = 0.05 (the value used in the paper's Fig. 2).
locsn_network <- function(x, i, j, samples, boxsize = 0.1, alpha = 0.05,
                          max_iter = 10L, weighted = FALSE) {
    n <- ncol(x)
    if (n < 3L || any(x < 0)) stop("locCSN needs at least three samples with nonnegative expression.")
    for (p in list(boxsize, alpha)) {
        if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1) {
            stop("boxsize and alpha must be between zero and one (exclusive).")
        }
    }
    if (!is.numeric(max_iter) || length(max_iter) != 1L || max_iter < 1) stop("max_iter must be >= 1.")
    if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) {
        stop("weighted must be TRUE or FALSE.")
    }
    bounds <- csn_bounds(x, samples, boxsize)
    block <- max(1L, floor(1e6 / n))
    out <- lapply(samples, function(s) {
        v <- x[, s]
        lo <- bounds$lower[, s]
        hi <- bounds$upper[, s]
        z <- numeric(length(i))
        for (start in seq(1L, length(i), by = block)) {
            k <- seq.int(start, min(start + block - 1, length(i)))
            X <- x[i[k], , drop = FALSE]
            Y <- x[j[k], , drop = FALSE]
            Bx <- X >= lo[i[k]] & X <= hi[i[k]]
            By <- Y >= lo[j[k]] & Y <= hi[j[k]]
            same <- rep(FALSE, length(k))
            for (t in seq_len(max_iter)) {
                Bx_new <- abs(X - v[i[k]]) <= masked_sd(X, By)
                By_new <- abs(Y - v[j[k]]) <= masked_sd(Y, Bx)
                if (t == 1L) {
                    Bx1 <- Bx_new
                    By1 <- By_new
                }
                same <- rowSums(Bx_new != Bx) == 0 & rowSums(By_new != By) == 0
                Bx <- Bx_new
                By <- By_new
                if (all(same)) break
            }
            Bx[!same, ] <- Bx1[!same, ]
            By[!same, ] <- By1[!same, ]
            nx <- rowSums(Bx)
            ny <- rowSums(By)
            nxy <- rowSums(Bx & By)
            prod <- nx * ny
            zk <- (n * nxy - prod) / sqrt(prod * (n - nx) * (n - ny) / (n - 1) +
                                          .Machine$double.eps)
            zk[v[i[k]] == 0 | v[j[k]] == 0] <- 0
            z[k] <- zk
        }
        weight <- if (weighted) pmax(z, 0) else as.numeric(z > stats::qnorm(1 - alpha))
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j],
                   method = "locsn", weight = weight, z = z)
    })
    do.call(rbind, out)
}

masked_sd <- function(X, B) {
    n <- rowSums(B)
    m <- rowSums(X * B) / pmax(n, 1)
    v <- rowSums((X - m)^2 * B) / (n - 1)
    out <- sqrt(pmax(v, 0))
    out[!is.finite(out)] <- 0
    out
}
