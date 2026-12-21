ssn_network <- function(x, i, j, samples, background, adjust) {
    if (ncol(background) < 3L) stop("SSN requires at least three reference samples.")
    if (length(adjust) != 1L || !adjust %in% stats::p.adjust.methods) {
        stop("Choose an adjust method from stats::p.adjust.methods.")
    }
    center <- rowMeans(background)
    centered <- background - center
    ss <- rowSums(centered^2)
    n <- ncol(background)
    # Compute only requested cross-products, bounding edge-by-sample temporaries.
    cross <- numeric(length(i))
    block <- max(1L, floor(1e6 / n))
    for (first in seq(1L, length(i), by = block)) {
        index <- seq.int(first, min(first + block - 1, length(i)))
        cross[index] <- rowSums(centered[i[index], , drop = FALSE] *
                                centered[j[index], , drop = FALSE])
    }
    baseline <- correlation_from_sums(cross, ss[i], ss[j])

    variance_term <- 1 - baseline^2
    variance_term[which(variance_term <= 8 * .Machine$double.eps)] <- NA_real_
    result <- lapply(samples, function(s) {
        deviation <- x[, s] - center
        factor <- n / (n + 1)
        updated_ss <- ss + factor * deviation^2
        updated_cross <- cross + factor * deviation[i] * deviation[j]
        weight <- correlation_from_sums(updated_cross, updated_ss[i], updated_ss[j]) - baseline
        z <- (n - 1) * weight / variance_term
        p <- 2 * stats::pnorm(-abs(z))
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j], method = "ssn",
                   weight = weight, z = z, p_value = p, p_adj = stats::p.adjust(p, adjust))
    })
    do.call(rbind, result)
}

correlation_from_sums <- function(cross, left, right) {
    valid <- left > 0 & right > 0
    out <- rep(NA_real_, length(cross))
    out[valid] <- pmax(-1, pmin(1, cross[valid] / sqrt(left[valid]) / sqrt(right[valid])))
    out
}
