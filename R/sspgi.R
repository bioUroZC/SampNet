sspgi_weights <- function(expr, from, to, samples, reference) {
    common <- intersect(rownames(expr), rownames(reference))
    benchmark <- rank(rowMeans(reference[common, , drop = FALSE]))
    perturbation <- vapply(samples, function(s) {
        rank(expr[common, s]) - benchmark
    }, numeric(length(common)))
    perturbation[match(from, common), , drop = FALSE] -
        perturbation[match(to, common), , drop = FALSE]
}
