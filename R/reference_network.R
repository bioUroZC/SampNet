# Coexpression network used when the user supplies no edge list. The cohort is
# all columns of `expr`. This is a data-derived reference, not a curated PPI.
correlation_network <- function(expr, cor_method = "spearman", cutoff = 0.5,
                                top = NULL) {
    if (!cor_method %in% c("pearson", "spearman")) {
        stop("net_cor must be \"pearson\" or \"spearman\".")
    }
    if (ncol(expr) < 3L) stop("A correlation reference network needs at least three samples.")
    if (!is.null(top) && (!is.numeric(top) || length(top) != 1L || top < 1)) {
        stop("net_top must be a positive number of edges.")
    }
    if (is.null(top) && (!is.numeric(cutoff) || length(cutoff) != 1L ||
                         cutoff < 0 || cutoff > 1)) {
        stop("net_cutoff must be between 0 and 1.")
    }
    r <- suppressWarnings(stats::cor(t(expr), method = cor_method))
    r[is.na(r)] <- 0
    pairs <- which(upper.tri(r), arr.ind = TRUE)
    strength <- abs(r[pairs])
    keep <- if (is.null(top)) which(strength >= cutoff) else
        order(strength, decreasing = TRUE)[seq_len(min(top, length(strength)))]
    if (!length(keep)) stop("No feature pair passes the correlation cutoff; lower net_cutoff.")
    data.frame(from = rownames(r)[pairs[keep, 1]], to = rownames(r)[pairs[keep, 2]],
               score = strength[keep], stringsAsFactors = FALSE)
}
