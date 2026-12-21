# SWEET (Chen et al. 2023, Brief Bioinform, doi:10.1093/bib/bbad032).
# Eq. 1: W = (mu_p - min(mu) + x) / (max(mu) - min(mu) + x), x = 0.01, where
#   mu_p is the mean genome-wide PCC between sample p and the other samples.
# Eq. 2: E_p = W * n * K * (E_(n+p) - E_n) + E_n; E_(n+p) is the PCC after
#   appending a copy of sample p to the n cohort samples.
# Eq. 3: z = (E_p - mu) / sigma over all edges of all target samples.
sweet_network <- function(x, expr, i, j, samples, K = 0.1, z_cutoff = 1.96) {
    n <- ncol(expr)
    if (n < 4L) stop("SWEET needs at least four cohort samples.")
    if (!is.numeric(K) || length(K) != 1L || !is.finite(K) || K <= 0 || K > 1) {
        stop("K must be in (0, 1].")
    }
    if (!is.numeric(z_cutoff) || length(z_cutoff) != 1L || z_cutoff <= 0) {
        stop("z_cutoff must be positive.")
    }
    sample_cor <- suppressWarnings(stats::cor(expr))
    if (anyNA(sample_cor)) stop("SWEET sample weights need non-constant samples.")
    mu <- (rowSums(sample_cor) - 1) / (n - 1)
    W <- (mu - min(mu) + 0.01) / (max(mu) - min(mu) + 0.01)
    names(W) <- colnames(expr)

    center <- rowMeans(x)
    centered <- x - center
    ss <- rowSums(centered^2)
    cross <- numeric(length(i))
    block <- max(1L, floor(1e6 / n))
    for (first in seq(1L, length(i), by = block)) {
        k <- seq.int(first, min(first + block - 1, length(i)))
        cross[k] <- rowSums(centered[i[k], , drop = FALSE] * centered[j[k], , drop = FALSE])
    }
    baseline <- correlation_from_sums(cross, ss[i], ss[j])
    score <- lapply(samples, function(s) {
        d <- x[, s] - center
        f <- n / (n + 1)
        perturbed <- correlation_from_sums(cross + f * d[i] * d[j],
                                           (ss + f * d^2)[i], (ss + f * d^2)[j])
        W[[s]] * n * K * (perturbed - baseline) + baseline
    })
    all_scores <- unlist(score)
    center_z <- mean(all_scores, na.rm = TRUE)
    spread <- stats::sd(all_scores, na.rm = TRUE)
    out <- Map(function(s, e) {
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j], method = "sweet",
                   weight = e, z = (e - center_z) / spread, sample_weight = unname(W[[s]]))
    }, samples, score)
    do.call(rbind, out)
}
