library(sampNet)

net <- data.frame(from = c("A", "A", "B"), to = c("B", "C", "C"))
x <- matrix(c(4.2, 7.1, 3.5, 5.3, 6.4, 2.8), 3,
            dimnames = list(LETTERS[1:3], c("s1", "s2")))
one <- x[, "s1", drop = FALSE]
a <- sample_network(one, net, "mossn")
b <- sample_network(x, net, "mossn", samples = "s1")
stopifnot(identical(a, b), identical(a$weight, c(2.50070, 0.40398, 1.54491)))
off <- sample_network(one, net, "mossn", use_rwr = FALSE, use_correction = FALSE)
stopifnot(all(off$weight == 1))

# The reference rank is computed after averaging. D affects A/B ranks even
# though it is outside the network, and ties share average ranks.
ref <- rbind(A = c(1, 1), B = c(5, 9), C = c(2, 2), D = c(3, 3))
colnames(ref) <- c("r1", "r2")
target <- matrix(c(6, 1, 6, 2), 4, dimnames = list(LETTERS[1:4], "s"))
edge <- data.frame(from = c("B", "A"), to = c("A", "B"))
score <- sample_network(target, edge, "sspgi", reference = ref[4:1, ])
stopifnot(nrow(score) == 1L, score$from == "B", score$weight == -5.5)

ref <- rbind(A = c(2, 4), B = c(3, 7), C = c(5, 5))
colnames(ref) <- c("r1", "r2")
iena <- sample_network(target[1:3, , drop = FALSE], method = "iena", reference = ref)
stopifnot(identical(iena$weight, c(-6, NA_real_, NA_real_)))

# A and B have identical neighborhoods. At s6 (h=1) the box contains
# three of ten columns. Constant C has z=0. Zero-inflated D has tied zeros.
cohort <- rbind(A = 1:10, B = 10:1, C = rep(3, 10), D = c(rep(0, 7), 1:3))
colnames(cohort) <- paste0("s", 1:10)
csn <- sample_network(cohort, method = "csn", samples = "s6", boxsize = 0.2)
stopifnot(nrow(csn) == 6L, isTRUE(all.equal(csn$z[1], 3)), csn$weight[1] == 1,
          csn$z[2] == 0, csn$weight[2] == 0)
cw <- sample_network(cohort, method = "csn", samples = "s6", boxsize = 0.2, weighted = TRUE)
stopifnot(identical(cw$weight, pmax(cw$z, 0)),
          isTRUE(all.equal(cw$z[3], (10 * 3 - 3 * 7) / sqrt(3 * 7 * 7 * 3 / 9))))

# PPIX: an edge survives only when both endpoints exceed their cutoffs.
px <- rbind(A = c(0, 5, 9), B = c(2, 0, 8), C = c(7, 7, 7))
colnames(px) <- c("s1", "s2", "s3")
pedges <- data.frame(from = c("A", "B", "A"), to = c("B", "C", "Z"))
absolute <- sample_network(px, pedges, "ppix", threshold = 0)
stopifnot(nrow(absolute) == 6L,  # unmeasured Z is dropped
          identical(absolute$weight, c(0, 1, 0, 0, 1, 1)))
wt <- sample_network(px, pedges, "ppix", threshold = 0, weighted = TRUE, samples = "s3")
stopifnot(identical(wt$weight, c(8, 7)))
rel <- sample_network(px, pedges, "ppix", prob = 0.5, samples = "s3")
stopifnot(identical(rel$weight, c(1, 0)))
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(sample_network(px, pedges, "ppix", reference = px)),
          fails(sample_network(px[, 1, drop = FALSE], pedges, "ppix")))
