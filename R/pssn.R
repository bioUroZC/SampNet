# Paired-SSN, adapted from the "Paired-SSN" step of Guo et al. (2019) PLoS
# Comput Biol 15:e1007520 (doi:10.1371/journal.pcbi.1007520). Each target
# sample and its paired normal sample get an SSN against the normal cohort. An
# edge is differential when it is significant in exactly one of the two networks.
# Choice made here (the paper is ambiguous): a paired normal sample is removed
# from the reference when its own network is computed.
pssn_network <- function(x, i, j, samples, background, adjust, pairs, alpha = 0.05) {
    if (missing(pairs) || is.null(pairs)) {
        stop("pssn requires `pairs`: a named character vector mapping each target ",
             "sample to its paired normal column in `reference`.")
    }
    if (is.null(names(pairs)) || !all(samples %in% names(pairs)) ||
        !all(pairs[samples] %in% colnames(background))) {
        stop("pairs must name every target sample and point to columns of reference.")
    }
    if (anyDuplicated(pairs[samples])) stop("Each normal sample can pair with one target only.")
    if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
        stop("alpha must be between zero and one (exclusive).")
    }
    tumor <- ssn_network(x, i, j, samples, background, adjust)
    out <- lapply(samples, function(s) {
        normal <- pairs[[s]]
        loo <- background[, colnames(background) != normal, drop = FALSE]
        nrm <- ssn_network(background[, normal, drop = FALSE], i, j, normal, loo, adjust)
        tum <- tumor[tumor$sample == s, ]
        pt <- tum$p_adj
        pn <- nrm$p_adj
        data.frame(sample = s, from = tum$from, to = tum$to, method = "pssn",
                   weight = as.numeric((pt < alpha) != (pn < alpha)),
                   delta_tumor = tum$weight, delta_normal = nrm$weight,
                   p_tumor = pt, p_normal = pn)
    })
    do.call(rbind, out)
}
