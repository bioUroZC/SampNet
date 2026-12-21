\name{sample_network}
\alias{sample_network}
\title{Construct sample-specific molecular networks from expression data}
\usage{
sample_network(expr, edges = NULL,
               method = c("mossn", "sspgi", "ssn", "iena", "csn", "ppix",
                          "sweet", "pssn", "locsn", "proteinarium"),
               reference = NULL, samples = colnames(expr), adjust = "BH",
               net_cor = "spearman", net_cutoff = 0.5, net_top = NULL, ...)
}
\arguments{
\item{expr}{Finite numeric matrix with unique feature and sample names in rows
and columns, respectively. CSN requires nonnegative measurements.}
\item{edges}{Data frame with \code{from} and \code{to} columns. Each
undirected pair is scored once. Self-loops raise errors. MOSSN keeps edges with
both endpoints measured. The other methods require all endpoints to match.
MOSSN, SSPGI, PPIX and Proteinarium need a background network. If \code{edges}
is NULL for these four, a coexpression network is built from \code{expr}
(see \code{net_cor}). An optional \code{score} column (larger = more confident)
sets Proteinarium path costs to 1/score. SSN, iENA, CSN, SWEET and locCSN
score all feature pairs when \code{edges} is NULL. For SSN, iENA and CSN, omitting
this argument evaluates all unordered pairs, with quadratic output size.}
\item{method}{Single-omics network scoring method. The default is MOSSN.}
\item{reference}{Named feature-by-sample matrix for SSPGI, SSN and iENA.
Target and reference samples must be distinct and on comparable scales.
Required reference sizes are at least one, three and two samples, respectively.
These are computational minima.}
\item{samples}{Character vector of target sample names, in output order.
CSN uses all columns in \code{expr} to define neighborhoods.}
\item{net_cor, net_cutoff, net_top}{Used only when \code{edges} is NULL and the
method needs a background network. The reference is the cohort (all columns of
\code{expr}) coexpression network: pairs with absolute correlation (\code{"spearman"}
or \code{"pearson"}) of at least \code{net_cutoff}, or the \code{net_top}
strongest pairs. This is a data-derived network, not curated interactions.}
\item{adjust}{SSN and PSSN multiple-testing method for \code{stats::p.adjust}, applied
within each sample.}
\item{...}{Method-specific parameters. SWEET: \code{K = 0.1}, \code{z_cutoff = 1.96}
(suggested absolute z threshold; the returned table is not filtered).
PSSN: \code{pairs} (named character vector, target sample to its normal column
in \code{reference}) and \code{alpha = 0.05}. locCSN: \code{boxsize = 0.1},
\code{alpha = 0.05}, \code{max_iter = 10}, \code{weighted = FALSE}. Proteinarium:
\code{seeds} (list named by sample), \code{seed_z = 1}, \code{max_seeds = 100},
\code{max_length = Inf}, \code{weighted = FALSE}. MOSSN accepts \code{lam = 2} (nonnegative correction strength),
\code{rwr_alpha = 0.3} (restart probability), \code{seed_quantile = 0.9},
and the logical switches \code{use_seed}, \code{use_rwr}, \code{use_correction}
(all TRUE by default). For CSN, \code{boxsize = 0.1} selects the neighborhood
fraction and \code{alpha = 0.01} the one-sided significance threshold.
\code{weighted = TRUE} returns the positive part of the statistic instead of
the default binary call. For PPIX, \code{prob = 0.25} sets the per-feature cohort
quantile cutoff, \code{threshold} (a scalar or a vector named by feature)
replaces it with absolute cutoffs, and \code{weighted = TRUE} returns the
smaller endpoint expression for retained edges instead of 1.}
}
\description{Score undirected feature pairs using expression from one omics
layer. Supply a protein interaction network, gene association network or
other candidate network with IDs matching the measured features.}
\details{
MOSSN runs independently per sample. Center expression on retained nodes by
its median and divide by its interquartile range (use 1e-6 for zero IQR).
The corrected edge weight is the nonnegative part of
1 + lam * (logistic(z_i + z_j) - 0.5). Walks restart uniformly on nodes
strictly above the seed quantile, falling back to all nodes for an empty seed
set. Propagation stops at an L2 change below 1e-4 or after 50 iterations.
Multiply the corrected weight by the sum of endpoint ranks scaled to [0,1].
Exact ties receive successive ranks by first node appearance in the edge list.
NumPy's sort in the reference implementation may order ties differently.
Weights are rounded to five decimal places.

SSPGI ranks all features shared between expression and reference within each
target, in ascending order with average ties. The benchmark ranks the feature
means across reference samples. Subtract the benchmark rank difference from
the target rank difference (from minus to). Reversing an edge reverses its
sign. The first supplied orientation is retained.

SSN returns the change in Pearson correlation after adding each target to n
reference samples. For reference correlation r, the approximate test uses
z = (n-1) weight / (1-r squared) and a two-sided standard normal tail.
Zero variance yields missing weights. Reference correlations numerically equal
to 1 or -1 yield missing test statistics.

iENA returns the sPCC node-network score (Equation 5), the product of endpoint
deviations standardized using reference means and population standard
deviations. Zero reference variance yields a missing weight.

CSN (at least two cohort columns) counts joint membership in the two
endpoint neighborhoods. Bounds use the nonzero count and groups of equal
expression values as in the original single-cell implementation. The binary
call uses the upper standard-normal quantile.

PPIX is an adaptation inspired by PPIXpress, not a reimplementation. PPIXpress
prunes a reference interaction network per sample using transcript-level
expression and domain interactions. PPIX applies the same pruning idea to
gene or protein expression: a feature is expressed in a sample when its value
exceeds its cutoff (the \code{prob} quantile across all columns of
\code{expr}, strictly greater), and an edge is retained (weight 1, otherwise 0)
when both endpoints are expressed. Edges with an endpoint absent from
\code{expr} are dropped. All columns of \code{expr} define the cutoffs.

SWEET (Chen et al. 2023) weights each sample by its mean genome-wide correlation
with the others (Eq. 1, constant 0.01), appends a copy of the sample to the
cohort, and returns W * n * K * (perturbed - aggregate PCC) + aggregate PCC
(Eq. 2). The reported \code{z} standardizes scores over all edges of all target
samples (Eq. 3). The returned table keeps every scored edge; a common call
is abs(z) > \code{z_cutoff}. All columns of \code{expr} are the cohort.

PSSN adapts the Paired-SSN step of Guo et al. (2019). The target and its paired
normal sample each get an SSN against \code{reference} (the normal cohort, the
paired normal removed from its own reference). An edge scores 1 when its
adjusted p-value is below \code{alpha} in exactly one of the two. Use
\code{adjust = "none"} for raw p-values.

locCSN (Wang, Choi and Roeder 2021) starts from the CSN box and iterates
window widths set to the standard deviation of one feature within the other's
window until the windows stop changing. Edges that do not stabilize within
\code{max_iter} use the first iteration. The z statistic is 0 when either
feature is zero in the target. The iteration limit, upper-tail rule and default
alpha are choices made here, not stated in the paper.

Proteinarium is an adaptation, not the original tool. Seeds are features with a
cohort z-score above \code{seed_z} in the sample (highest \code{max_seeds}) or
user-supplied \code{seeds}. Seed pairs are joined by Dijkstra shortest paths
(base R) over the background network; retained edges score 1, or the number of
paths through them if \code{weighted = TRUE}. Paths longer than
\code{max_length} edges are dropped.

}
\value{A data frame with \code{sample}, \code{from}, \code{to}, \code{method}
and \code{weight}. SSN also returns \code{z}, \code{p_value}, and \code{p_adj}.
CSN and locCSN also return their unthresholded signed \code{z} statistic. SWEET
returns \code{z} and the sample weight. PSSN returns \code{delta_tumor},
\code{delta_normal}, \code{p_tumor} and \code{p_normal}.}
\references{
SWEET: Chen et al. (2023). \doi{10.1093/bib/bbad032}.

Paired-SSN: Guo et al. (2019). \doi{10.1371/journal.pcbi.1007520}.

locCSN: Wang, Choi and Roeder (2021). \doi{10.1073/pnas.2113178118}.

Proteinarium: Armanious et al. (2020). Genomics (concept only).

PPIXpress (concept only): Will and Helms (2016). Bioinformatics 32(4):571.

MOSSN: Chen Z, Wang Z, Frishman D (2026).
MOSSN: a multi-omics framework for sample-specific protein interaction
networks in cancer. Bioinformatics Advances 6(1):vbag346.
\doi{10.1093/bioadv/vbag346}.

SSPGI: Chen et al. (2021). \doi{10.1093/bib/bbaa268}.

SSN: Liu et al. (2016). \doi{10.1093/nar/gkw772}.

iENA: Yu et al. (2017). \doi{10.1093/nar/gkx787}.

CSN: Dai et al. (2019). \doi{10.1093/nar/gkz172}.
}
\examples{
set.seed(8)
x <- matrix(runif(120), 4, dimnames = list(LETTERS[1:4], paste0("s", 1:30)))
net <- data.frame(from = c("A", "A"), to = c("B", "C"))
target <- x[, "s30", drop = FALSE]
ref <- x[, 1:29]
sample_network(target, net, "mossn")
sample_network(target, net, "sspgi", reference = ref)
sample_network(target, net, "ssn", reference = ref)
sample_network(target, method = "iena", reference = ref)
sample_network(x, method = "csn", samples = "s30")
}
