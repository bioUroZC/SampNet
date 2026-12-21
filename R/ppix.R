# PPIXpress-inspired expression pruning (adapted; NOT the original algorithm).
# PPIXpress prunes a reference PPI network per sample, keeping interactions
# whose partners are dominantly expressed at transcript/domain level. Here the
# same idea is applied to gene- or protein-level expression: a feature counts
# as expressed in a sample if it exceeds a cutoff, and an edge is retained
# when both endpoints are expressed.
ppix_network <- function(x, i, j, samples, prob = 0.25, threshold = NULL,
                         weighted = FALSE) {
    if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) {
        stop("weighted must be TRUE or FALSE.")
    }
    if (is.null(threshold)) {
        if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
            prob < 0 || prob >= 1) {
            stop("prob must be in [0, 1).")
        }
        if (ncol(x) < 2L) {
            stop("Quantile cutoffs need at least two cohort samples; supply threshold.")
        }
        cutoff <- apply(x, 1, stats::quantile, probs = prob, names = FALSE)
    } else {
        if (!is.numeric(threshold) || anyNA(threshold)) stop("threshold must be numeric.")
        if (length(threshold) == 1L) {
            cutoff <- rep(threshold, nrow(x))
        } else if (!is.null(names(threshold)) && all(rownames(x) %in% names(threshold))) {
            cutoff <- unname(threshold[rownames(x)])
        } else {
            stop("threshold must be a scalar or a vector named by feature.")
        }
    }
    out <- lapply(samples, function(s) {
        v <- x[, s]
        on <- v > cutoff
        keep <- on[i] & on[j]
        weight <- if (weighted) ifelse(keep, pmin(v[i], v[j]), 0) else as.numeric(keep)
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j],
                   method = "ppix", weight = weight)
    })
    do.call(rbind, out)
}
