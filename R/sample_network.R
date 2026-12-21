sample_network <- function(expr, edges = NULL,
                           method = c("mossn", "sspgi", "ssn", "iena", "csn", "ppix",
                                      "sweet", "pssn", "locsn", "proteinarium"),
                           reference = NULL, samples = colnames(expr),
                           adjust = "BH", net_cor = "spearman", net_cutoff = 0.5,
                           net_top = NULL, ...) {
    method <- match.arg(method)
    expr <- expression_matrix(expr, "expr")
    ids <- rownames(expr)
    if (!is.character(samples) || !length(samples) || anyDuplicated(samples) ||
        any(!samples %in% colnames(expr))) {
        stop("samples must contain unique sample names from expr.")
    }
    if (!method %in% c("ssn", "pssn") && !missing(adjust)) stop("adjust applies only to SSN and PSSN.")
    if (!method %in% c("mossn", "csn", "ppix", "sweet", "pssn", "locsn", "proteinarium") && ...length()) {
        stop("Additional tuning parameters do not apply to this method.")
    }
    if (!is.null(edges) && !(missing(net_cor) && missing(net_cutoff) && missing(net_top))) {
        stop("net_cor, net_cutoff and net_top apply only when edges is NULL.")
    }
    if (is.null(edges) && method %in% c("mossn", "sspgi", "ppix", "proteinarium")) {
        edges <- correlation_network(expr, net_cor, net_cutoff, net_top)
        message(method, ": no edges supplied; building a coexpression reference network ",
                "from expr (", net_cor, ", ",
                if (is.null(net_top)) paste("|r| >=", net_cutoff) else paste("top", net_top, "edges"), ").")
    }
    score <- NULL
    if (is.null(edges)) {
        if (length(ids) < 2L) stop("At least two features are required.")
        pairs <- utils::combn(seq_along(ids), 2)
        from <- pairs[1, ]
        to <- pairs[2, ]
    } else {
        if (!is.data.frame(edges) || !all(c("from", "to") %in% names(edges))) {
            stop("edges must be a data frame with from and to columns.")
        }
        from <- match(as.character(edges$from), ids)
        to <- match(as.character(edges$to), ids)
        score <- if ("score" %in% names(edges)) as.numeric(edges$score) else NULL
        if (method %in% c("mossn", "ppix", "proteinarium")) {
            keep <- !is.na(from) & !is.na(to)
            from <- from[keep]
            to <- to[keep]
            score <- score[keep]
        }
        if (!length(from) || anyNA(from) || anyNA(to)) {
            stop("Supply at least one edge and match its endpoints to expr row names.")
        }
        if (any(from == to)) stop("Self-loops are not supported.")
        first <- !duplicated(data.frame(i = pmin(from, to), j = pmax(from, to)))
        from <- from[first]
        to <- to[first]
        score <- score[first]
    }
    vertices <- unique(as.vector(rbind(from, to)))
    # SSPGI signs refer to the first supplied orientation of an undirected pair.
    if (method != "sspgi") {
        lower <- pmin(from, to)
        to <- pmax(from, to)
        from <- lower
    }
    i <- match(from, vertices)
    j <- match(to, vertices)
    x <- expr[vertices, , drop = FALSE]
    if (method %in% c("mossn", "csn", "ppix", "sweet", "locsn", "proteinarium")) {
        if (!is.null(reference)) stop(method, " does not take a reference matrix.")
        if (method == "proteinarium") return(proteinarium_network(x, i, j, score, samples, ...))
        if (method == "sweet") return(sweet_network(x, expr, i, j, samples, ...))
        if (method == "locsn") return(locsn_network(x, i, j, samples, ...))
        if (method == "ppix") return(ppix_network(x, i, j, samples, ...))
        if (method == "mossn") return(mossn_network(x[, samples, drop = FALSE], i, j, ...))
        return(csn_network(x, i, j, samples, ...))
    }

    reference <- expression_matrix(reference, "reference")
    if (any(samples %in% colnames(reference))) stop("Target and reference samples overlap.")
    if (!all(rownames(x) %in% rownames(reference))) stop("Reference is missing edge endpoints.")
    background <- reference[rownames(x), , drop = FALSE]
    if (method == "ssn") {
        return(ssn_network(x, i, j, samples, background, adjust))
    }
    if (method == "pssn") {
        return(pssn_network(x, i, j, samples, background, adjust, ...))
    }
    weight <- switch(method,
                     iena = iena_weights(x, i, j, samples, background),
                     sspgi = sspgi_weights(expr, ids[from], ids[to], samples, reference))
    data.frame(sample = rep(samples, each = length(i)), from = rep(ids[from], length(samples)),
               to = rep(ids[to], length(samples)), method = method, weight = as.vector(weight))
}

expression_matrix <- function(x, label) {
    if (!is.matrix(x) || !is.numeric(x) || !length(x) || any(!is.finite(x))) {
        stop(label, " must be a nonempty finite numeric matrix.")
    }
    for (ids in list(rownames(x), colnames(x))) {
        if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
            stop(label, " requires unique nonempty row and column names.")
        }
    }
    x
}
