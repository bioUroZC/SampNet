mossn_network <- function(expr, i, j, lam = 2, rwr_alpha = 0.3,
                          seed_quantile = 0.9, use_seed = TRUE,
                          use_rwr = TRUE, use_correction = TRUE) {
    for (value in list(lam, rwr_alpha, seed_quantile)) {
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
            stop("lam, rwr_alpha and seed_quantile must be finite numeric scalars.")
        }
    }
    if (lam < 0 || rwr_alpha < 0 || rwr_alpha > 1 || seed_quantile < 0 ||
        seed_quantile > 1) {
        stop("Use lam >= 0 and probabilities in [0, 1].")
    }
    for (flag in list(use_seed, use_rwr, use_correction)) {
        if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
            stop("MOSSN switches must be TRUE or FALSE.")
        }
    }

    n <- nrow(expr)
    result <- lapply(colnames(expr), function(sample_id) {
        x <- expr[, sample_id]
        weight <- rep(1, length(i))
        if (use_correction) {
            spread <- stats::IQR(x)
            if (spread == 0) spread <- 1e-6
            z <- (x - stats::median(x)) / spread
            weight <- pmax(0, 1 + lam * (stats::plogis(z[i] + z[j]) - 0.5))
        }
        if (use_rwr) {
            seed <- rep(1, n)
            if (use_seed) {
                high <- x > stats::quantile(x, seed_quantile, names = FALSE)
                if (any(high)) seed <- as.numeric(high)
            }
            prior <- seed / sum(seed)
            ends <- c(i, j)
            other <- c(j, i)
            both <- c(weight, weight)
            degree <- sum_by_node(both, ends, n)
            degree[degree == 0] <- 1
            share <- both * (1 - rwr_alpha) / degree[other]
            probability <- prior
            for (step in seq_len(50)) {
                updated <- rwr_alpha * prior + sum_by_node(share * probability[other], ends, n)
                change <- sqrt(sum((updated - probability)^2))
                probability <- updated
                if (change < 1e-4) break
            }
            importance <- (rank(probability, ties.method = "first") - 1) / (n - 1)
            weight <- weight * (importance[i] + importance[j])
        }
        data.frame(sample = sample_id, from = rownames(expr)[i], to = rownames(expr)[j],
                   method = "mossn", weight = round(weight, 5), stringsAsFactors = FALSE)
    })
    do.call(rbind, result)
}

# Sum `value` into n node slots (base R replacement for a sparse matrix product).
sum_by_node <- function(value, index, n) {
    out <- numeric(n)
    sums <- rowsum(value, index)
    out[as.integer(rownames(sums))] <- sums[, 1]
    out
}
