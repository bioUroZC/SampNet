iena_weights <- function(x, i, j, samples, background) {
    if (ncol(background) < 2L) stop("iENA requires at least two reference samples.")
    center <- rowMeans(background)
    deviation <- sqrt(rowMeans((background - center)^2))
    deviation[deviation == 0] <- NA_real_
    node_score <- (x[, samples, drop = FALSE] - center) / deviation
    node_score[i, , drop = FALSE] * node_score[j, , drop = FALSE]
}
