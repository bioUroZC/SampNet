library(sampNet)

set.seed(81)
x <- matrix(rnorm(72), 6, dimnames = list(LETTERS[1:6], paste0("s", 1:12)))
edges <- data.frame(from = c("A", "C", "F", "B"), to = c("B", "B", "A", "A"))
equal <- function(a, b) isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-10))
edge_cor <- function(data, result) {
    cor(t(data))[cbind(result$from, result$to)]
}

ref <- x[6:1, 1:8]
res <- sample_network(x[, 9:12], edges, "ssn", reference = ref)
for (s in colnames(x)[9:12]) {
    a <- res[res$sample == s, ]
    r <- edge_cor(ref, a)
    delta <- edge_cor(cbind(ref, x[rownames(ref), s]), a) - r
    z <- 7 * delta / (1 - r^2)
    p <- 2 * pnorm(-abs(z))
    stopifnot(equal(a$weight, delta), equal(a$z, z), equal(a$p_value, p),
              equal(a$p_adj, p.adjust(p, "BH")))
}

ref["A", ] <- ref["B", ]
ref["F", ] <- 1
res <- sample_network(x[, 9, drop = FALSE], edges, "ssn", reference = ref)
stopifnot(is.finite(res$weight[1]), is.na(res$p_value[1]), is.na(res$weight[3]))
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(sample_network(x, edges, "ssn")),
          fails(sample_network(x, edges, "ssn", reference = x)),
          fails(sample_network(x, edges, "lioness", reference = ref)),
          fails(sample_network(x, data.frame(from = "A", to = "Z"))))
