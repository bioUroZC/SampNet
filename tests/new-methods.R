library(sampNet)
equal <- function(a, b, tol = 1e-10) isTRUE(all.equal(unname(a), unname(b), tolerance = tol))
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

set.seed(7)
x <- matrix(rnorm(6 * 20, 5, 2), 6, dimnames = list(LETTERS[1:6], paste0("s", 1:20)))
x[x < 0] <- 0

# --- auto reference network ------------------------------------------------
x2 <- x
x2["B", ] <- x2["A", ] + rnorm(20, sd = 0.1)       # A~B strongly correlated
auto <- suppressMessages(sample_network(x2, method = "ppix", samples = "s1", net_cutoff = 0.9))
stopifnot(nrow(auto) >= 1L, "A" %in% auto$from, "B" %in% auto$to)
ref_edges <- sampNet:::correlation_network(x2, "spearman", 0.9)
a <- suppressMessages(sample_network(x2, method = "mossn", samples = "s1", net_cutoff = 0.9))
b <- sample_network(x2, ref_edges, "mossn", samples = "s1")
stopifnot(identical(a, b))
top <- sampNet:::correlation_network(x2, "pearson", top = 3)
stopifnot(nrow(top) == 3L)
stopifnot(fails(sample_network(x2, ref_edges, "ppix", net_cutoff = 0.3)),
          fails(sample_network(x2, method = "ppix", net_cutoff = 1.5)))
sp <- suppressMessages(sample_network(x2, method = "sspgi", reference = x2[, 11:20],
                                      samples = "s1", net_cutoff = 0.9))
stopifnot(nrow(sp) == nrow(ref_edges))

# --- SWEET against a direct computation of Eqs. 1-3 --------------------------
n <- ncol(x)
sw <- sample_network(x, method = "sweet", samples = c("s3", "s9"), K = 0.1)
mu <- (rowSums(cor(x)) - 1) / (n - 1)
W <- (mu - min(mu) + 0.01) / (max(mu) - min(mu) + 0.01)
pair <- t(utils::combn(6, 2))
score <- function(s) {
    E0 <- cor(t(x))[pair]
    E1 <- cor(t(cbind(x, x[, s])))[pair]
    W[[s]] * n * 0.1 * (E1 - E0) + E0
}
e <- c(score("s3"), score("s9"))
stopifnot(equal(sw$weight, e), equal(sw$z, (e - mean(e)) / sd(e)),
          equal(unique(sw$sample_weight[sw$sample == "s3"]), W[["s3"]]))
stopifnot(fails(sample_network(x[, 1:3], method = "sweet")),
          fails(sample_network(x, method = "sweet", K = 0)),
          fails(sample_network(x, method = "sweet", reference = x)))

# --- P-SSN against two separate SSN calls ---------------------------------
tumor <- x[, 1:6]
normal <- x[, 7:20]
colnames(tumor) <- paste0("T", 1:6)
colnames(normal) <- paste0("N", 1:14)
pairs <- setNames(paste0("N", 1:6), paste0("T", 1:6))
pe <- sample_network(tumor, method = "pssn", reference = normal, pairs = pairs,
                     samples = c("T1", "T4"), adjust = "none", alpha = 0.2)
tt <- sample_network(tumor, method = "ssn", reference = normal, samples = "T4", adjust = "none")
nn <- sample_network(normal[, "N4", drop = FALSE], method = "ssn",
                     reference = normal[, colnames(normal) != "N4"], adjust = "none")
d <- pe[pe$sample == "T4", ]
stopifnot(equal(d$p_tumor, tt$p_value), equal(d$p_normal, nn$p_value),
          equal(d$weight, as.numeric((tt$p_value < 0.2) != (nn$p_value < 0.2))),
          equal(d$delta_tumor, tt$weight))
stopifnot(fails(sample_network(tumor, method = "pssn", reference = normal)),
          fails(sample_network(tumor, method = "pssn", reference = normal,
                               pairs = setNames(rep("N1", 6), colnames(tumor)))))

# --- locCSN against a literal implementation of the paper's iteration --------
set.seed(11)
cnt <- matrix(rpois(5 * 40, 4), 5, dimnames = list(LETTERS[1:5], paste0("c", 1:40)))
cnt[1, 2] <- 0
lc <- sample_network(cnt, method = "locsn", samples = c("c2", "c10"), boxsize = 0.2)
literal <- function(xg, yg, j, boxsize, max_iter = 10) {
    N <- length(xg)
    bnd <- sampNet:::csn_bounds(rbind(x = xg, y = yg), colnames(cnt)[j] , boxsize)
    NULL
}
ref_z <- function(g1, g2, s) {
    bounds <- sampNet:::csn_bounds(cnt, s, 0.2)
    xg <- cnt[g1, ]; yg <- cnt[g2, ]; j <- match(s, colnames(cnt)); N <- 40
    Bx <- xg >= bounds$lower[g1, s] & xg <= bounds$upper[g1, s]
    By <- yg >= bounds$lower[g2, s] & yg <= bounds$upper[g2, s]
    first <- NULL
    for (t in 1:10) {
        sdx <- if (sum(By) > 1) sd(xg[By]) else 0
        sdy <- if (sum(Bx) > 1) sd(yg[Bx]) else 0
        Bxn <- abs(xg - xg[j]) <= sdx
        Byn <- abs(yg - yg[j]) <= sdy
        if (t == 1) first <- list(Bxn, Byn)
        done <- all(Bxn == Bx) && all(Byn == By)
        Bx <- Bxn; By <- Byn
        if (done) break
    }
    if (!done) { Bx <- first[[1]]; By <- first[[2]] }
    nx <- sum(Bx); ny <- sum(By); nxy <- sum(Bx & By)
    z <- (nxy / N - nx * ny / N^2) / sqrt(nx * ny * (N - nx) * (N - ny) / (N^4 * (N - 1)))
    if (xg[j] == 0 || yg[j] == 0) z <- 0
    z
}
for (s in c("c2", "c10")) {
    got <- lc[lc$sample == s, ]
    want <- mapply(ref_z, got$from, got$to, MoreArgs = list(s = s))
    stopifnot(equal(got$z, want, 1e-8))
}
stopifnot(all(lc$z[lc$sample == "c2" & (lc$from == "A" | lc$to == "A")] == 0))
stopifnot(all(lc$weight %in% c(0, 1)))
lw <- sample_network(cnt, method = "locsn", samples = "c10", boxsize = 0.2, weighted = TRUE)
stopifnot(identical(lw$weight, pmax(lw$z, 0)))
stopifnot(fails(sample_network(-cnt, method = "locsn")),
          fails(sample_network(cnt, method = "locsn", max_iter = 0)))
cat("new-method tests passed\n")

# --- Proteinarium (base-R Dijkstra) ---------------------------------------
g <- matrix(0, 5, 4, dimnames = list(LETTERS[1:5], paste0("s", 1:4)))
net5 <- data.frame(from = c("A", "B", "C", "A", "D"), to = c("B", "C", "D", "D", "E"))
unit <- sample_network(g, net5, "proteinarium", samples = "s1", seeds = list(s1 = c("A", "D")))
stopifnot(identical(unit$weight, c(0, 0, 0, 1, 0)))               # direct A-D edge wins
net5$score <- c(1, 1, 1, 0.1, 1)                                  # A-D is low confidence
conf <- sample_network(g, net5, "proteinarium", samples = "s1", seeds = list(s1 = c("A", "D")))
stopifnot(identical(conf$weight, c(1, 1, 1, 0, 0)))               # detour A-B-C-D
short <- sample_network(g, net5, "proteinarium", samples = "s1", max_length = 2,
                        seeds = list(s1 = c("A", "D")))
stopifnot(all(short$weight == 0))
cnt3 <- sample_network(g, net5, "proteinarium", samples = "s1", weighted = TRUE,
                       seeds = list(s1 = c("A", "C", "D")))
stopifnot(identical(cnt3$weight, c(2, 2, 2, 0, 0)))               # 3 seed pairs, paths A-B-C, A-B-C-D, C-D
one <- sample_network(g, net5, "proteinarium", samples = "s1", seeds = list(s1 = "A"))
stopifnot(all(one$weight == 0))
# expression-derived seeds: A and D are high in s1 relative to the cohort
e <- matrix(1, 5, 6, dimnames = list(LETTERS[1:5], paste0("s", 1:6)))
e[, 2:6] <- e[, 2:6] + rnorm(25, sd = 0.1)
e[c("A", "D"), "s1"] <- 9
auto_seed <- sample_network(e, net5[, 1:2], "proteinarium", samples = "s1", seed_z = 1.5)
stopifnot(identical(auto_seed$weight, c(0, 0, 0, 1, 0)))
stopifnot(fails(sample_network(g, net5, "proteinarium", seeds = list(zz = "A"))),
          fails(sample_network(g, net5, "proteinarium", seeds = list(s1 = "A"), max_length = 0)))
# built from a coexpression reference when no edges are given
auto_net <- suppressMessages(sample_network(x2, method = "proteinarium", samples = "s1",
                                            seed_z = 0.3, net_cutoff = 0.4))
stopifnot(all(auto_net$weight %in% c(0, 1)))
cat("proteinarium tests passed\n")
