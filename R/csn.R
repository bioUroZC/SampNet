csn_network <- function(x, i, j, samples, boxsize = 0.1, alpha = 0.01,
                        weighted = FALSE) {
    n <- ncol(x)
    if (n < 2L || any(x < 0)) stop("CSN needs at least two samples with nonnegative expression.")
    for (p in list(boxsize, alpha)) {
        if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1) {
            stop("boxsize and alpha must be between zero and one (exclusive).")
        }
    }
    if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) {
        stop("weighted must be TRUE or FALSE.")
    }
    bounds <- csn_bounds(x, samples, boxsize)
    lower <- bounds$lower
    upper <- bounds$upper
    out <- lapply(samples, function(s) {
        inside <- x >= lower[, s] & x <= upper[, s]
        size <- rowSums(inside)
        both <- numeric(length(i))
        block <- max(1L, floor(1e6 / n))
        for (start in seq(1L, length(i), by = block)) {
            k <- seq.int(start, min(start + block - 1, length(i)))
            both[k] <- rowSums(inside[i[k], , drop = FALSE] & inside[j[k], , drop = FALSE])
        }
        prod <- size[i] * size[j]
        z <- (n * both - prod) / sqrt(prod * (n - size[i]) * (n - size[j]) /
                                      (n - 1) + .Machine$double.eps)
        weight <- if (weighted) pmax(z, 0) else as.numeric(z > stats::qnorm(1 - alpha))
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j],
                   method = "csn", weight = weight, z = z)
    })
    do.call(rbind, out)
}

csn_bounds <- function(x, samples, boxsize) {
    n <- ncol(x)
    lower <- upper <- x[, samples, drop = FALSE]
    for (g in seq_len(nrow(x))) {
        v <- sort(x[g, ])
        target <- x[g, samples]
        first <- match(target, v)
        last <- n + 1L - match(target, rev(v))
        zeros <- sum(v == 0)
        half <- floor(0.5 + boxsize * (n - zeros) / 2)
        widen <- last - first < half
        min_pos <- if (zeros > half) zeros + 1L else 1L
        lower[g, widen] <- v[pmax(min_pos, first[widen] - half)]
        upper[g, widen] <- v[pmin(n, last[widen] + half)]
    }
    list(lower = lower, upper = upper)
}
