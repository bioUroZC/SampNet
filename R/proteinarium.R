# Proteinarium-inspired sample network (adapted; NOT the original tool).
# Proteinarium (Armanious et al. 2020, Genomics) maps each sample's seed genes
# onto the STRING interactome and connects them with Dijkstra shortest paths
# over high-confidence edges. Here seeds default to features that are high in
# the sample relative to the cohort (z > seed_z), the background network is the
# user's edge list (or the coexpression network), and an optional `score`
# column (larger = more confident) gives path costs 1 / score. Base R only.
proteinarium_network <- function(x, i, j, score, samples, seeds = NULL, seed_z = 1,
                                 max_seeds = 100L, max_length = Inf, weighted = FALSE) {
    nv <- nrow(x)
    ne <- length(i)
    if (!is.numeric(seed_z) || length(seed_z) != 1L || !is.finite(seed_z)) stop("seed_z must be a number.")
    if (!is.numeric(max_seeds) || length(max_seeds) != 1L || max_seeds < 2) stop("max_seeds must be >= 2.")
    if (!is.numeric(max_length) || length(max_length) != 1L || max_length < 1) stop("max_length must be >= 1.")
    if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) stop("weighted must be TRUE or FALSE.")
    if (!is.null(score) && (anyNA(score) || any(score <= 0))) stop("Edge scores must be positive.")
    cost <- if (is.null(score)) rep(1, ne) else 1 / score
    if (is.null(seeds)) {
        if (ncol(x) < 2L) stop("Expression-derived seeds need at least two cohort samples; supply seeds.")
        spread <- apply(x, 1, stats::sd)
        spread[spread == 0] <- Inf
        z <- (x - rowMeans(x)) / spread
    } else if (!is.list(seeds) || !all(samples %in% names(seeds))) {
        stop("seeds must be a list named by sample, e.g. list(S1 = c(\"A\", \"B\")).")
    }

    # Compressed adjacency lists: neighbours of v are slots start[v] + 1 .. start[v + 1].
    ends <- c(i, j)
    order_ends <- order(ends)
    ends <- ends[order_ends]
    nbr <- c(j, i)[order_ends]
    edge_id <- rep(seq_len(ne), 2)[order_ends]
    step <- c(cost, cost)[order_ends]
    start <- c(0L, cumsum(tabulate(ends, nv)))

    # Dijkstra from `src`; stops once every vertex in `targets` is settled.
    dijkstra <- function(src, targets) {
        dist <- key <- rep(Inf, nv)
        prev_edge <- prev_vertex <- integer(nv)
        dist[src] <- key[src] <- 0
        need <- logical(nv)
        need[targets] <- TRUE
        remaining <- sum(need)
        repeat {
            u <- which.min(key)
            if (!is.finite(key[u])) break
            key[u] <- Inf
            if (need[u]) {
                need[u] <- FALSE
                remaining <- remaining - 1L
                if (remaining == 0L) break
            }
            if (start[u + 1L] > start[u]) {
                slot <- (start[u] + 1L):start[u + 1L]
                reach <- dist[u] + step[slot]
                better <- reach < dist[nbr[slot]]
                if (any(better)) {
                    b <- nbr[slot][better]
                    dist[b] <- key[b] <- reach[better]
                    prev_edge[b] <- edge_id[slot][better]
                    prev_vertex[b] <- u
                }
            }
        }
        list(dist = dist, prev_edge = prev_edge, prev_vertex = prev_vertex)
    }

    out <- lapply(samples, function(s) {
        picked <- if (is.null(seeds)) {
            candidates <- which(z[, s] > seed_z)
            candidates[order(z[candidates, s], decreasing = TRUE)][seq_len(min(max_seeds, length(candidates)))]
        } else {
            unique(stats::na.omit(match(as.character(seeds[[s]]), rownames(x))))
        }
        used <- numeric(ne)
        for (a in seq_len(length(picked) - 1L)) {
            later <- picked[(a + 1L):length(picked)]
            found <- dijkstra(picked[a], later)
            for (target in later) {
                if (!is.finite(found$dist[target])) next
                path <- integer(0)
                v <- target
                while (v != picked[a]) {
                    path <- c(path, found$prev_edge[v])
                    v <- found$prev_vertex[v]
                }
                if (length(path) <= max_length) used[path] <- used[path] + 1
            }
        }
        data.frame(sample = s, from = rownames(x)[i], to = rownames(x)[j],
                   method = "proteinarium",
                   weight = if (weighted) used else as.numeric(used > 0))
    })
    do.call(rbind, out)
}
