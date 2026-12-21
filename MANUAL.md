# sampNet user manual

This manual describes how to prepare data, choose a method, run
`sample_network()`, and read the edge table. The R help page
`?sample_network` is the argument reference. This document is the
worked guide.

## 1. What the package does

sampNet scores undirected feature pairs for individual samples. The
usual inputs are:

1. a feature-by-sample expression matrix;
2. optionally, a background edge list;
3. for some methods, a reference matrix.

The package does not convert identifiers, impute missing values, or
draw networks. Harmonise gene or protein IDs before scoring. Downstream
ranking, differential analysis, and visualisation stay outside the
package.

All methods return one row per sample and scored edge. The `weight`
column is method-specific.

## 2. Installation

```r
install.packages("remotes")
remotes::install_github("bioUroZC/SampNet")
library(sampNet)
```

From a local checkout of this repository:

```bash
R CMD INSTALL .
```

Confirm the install:

```r
packageVersion("sampNet")
help(sample_network)
```

## 3. Data rules

### Expression matrix

`expr` must be a numeric matrix with:

- unique, non-empty row names for features;
- unique, non-empty column names for samples;
- finite values only.

A data frame is rejected. Convert it first:

```r
expr <- as.matrix(expr_df)
storage.mode(expr) <- "double"
```

CSN and locCSN need non-negative values. Count matrices, TPM, and other
non-negative abundance measures are suitable. Signed, centred, or
z-scored matrices are not suitable for those two methods.

### Target samples

`samples` defaults to every column of `expr`. Pass a character vector to
score a subset, in the order you want in the output.

```r
sample_network(expr, net, "csn", samples = c("S12", "S3"))
```

For CSN, locCSN, SWEET, PPIX and Proteinarium, the other columns of
`expr` still define the cohort statistics.

### Background network

`edges` is a data frame with `from` and `to`. Optional column `score`
must be positive when supplied to Proteinarium.

Rules applied to every method:

- each undirected pair is kept once;
- the first orientation is kept for SSPGI, because that method is signed;
- other methods store endpoints in a stable order;
- self-loops raise an error;
- MOSSN, PPIX and Proteinarium drop edges whose endpoints are absent
  from `expr`;
- the other methods require every endpoint to be present.

### Reference matrix

`reference` is required for SSPGI, SSN, iENA and P-SSN. It uses the same
matrix rules as `expr`. Target sample names must not appear in
`reference`. Features used by the scored edges must be present.

Computational minima:

| Method | Minimum reference samples |
| --- | ---: |
| SSPGI | 1 |
| iENA | 2 |
| SSN | 3 |
| P-SSN | 3 normal samples after any leave-one-out step |

These minima let the code run. SSN P values use a large-sample
approximation, so small reference groups need cautious interpretation.

## 4. The shared interface

```r
sample_network(
  expr,
  edges = NULL,
  method = c("mossn", "sspgi", "ssn", "iena", "csn", "ppix",
             "sweet", "pssn", "locsn", "proteinarium"),
  reference = NULL,
  samples = colnames(expr),
  adjust = "BH",
  net_cor = "spearman",
  net_cutoff = 0.5,
  net_top = NULL,
  ...
)
```

`adjust` applies only to SSN and P-SSN. `net_cor`, `net_cutoff` and
`net_top` apply only when `edges` is omitted and the method needs a
background network. Extra arguments in `...` are method-specific.

### Automatic coexpression network

MOSSN, SSPGI, PPIX and Proteinarium need edges. If `edges` is `NULL`,
sampNet builds a cohort network from all columns of `expr`:

- `net_cor = "spearman"` or `"pearson"`;
- keep pairs with absolute correlation at least `net_cutoff`, or
- keep the `net_top` strongest pairs.

This network comes from the same expression data. It is a practical
fallback. It is not a curated interaction map. The function prints a
message when it builds this network.

```r
sample_network(expr, method = "mossn", samples = "S30",
               net_cor = "spearman", net_top = 3)
```

SSN, iENA, CSN, SWEET and locCSN score every unordered feature pair when
`edges` is omitted. Output size grows with `p * (p - 1) / 2`.

## 5. Methods

The examples below use the same simulated matrix unless noted.

```r
library(sampNet)
set.seed(42)
x <- matrix(runif(120), nrow = 4,
            dimnames = list(LETTERS[1:4], paste0("S", 1:30)))
net <- data.frame(from = c("A", "B", "B"), to = c("B", "C", "D"))
target <- x[, "S30", drop = FALSE]
ref <- x[, 1:29]
```

### MOSSN (`method = "mossn"`)

MOSSN reweights a fixed background network for each sample. It does not
add new interactions.

For each sample, sampNet:

1. keeps nodes that appear in both the matrix and the edge list;
2. centres expression by the sample median and scales by the IQR
   (or `1e-6` when the IQR is zero);
3. sets the corrected edge weight to the non-negative part of
   `1 + lam * (logistic(z_i + z_j) - 0.5)`;
4. runs random walk with restart, seeded on nodes strictly above
   `seed_quantile`, or on every node if that set is empty;
5. ranks node probabilities onto `[0, 1]` and multiplies the corrected
   weight by the sum of the two endpoint ranks.

Weights are rounded to five decimal places. Tied propagation scores are
ranked by first appearance in the edge list.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `lam` | `2` | Strength of the expression correction |
| `rwr_alpha` | `0.3` | Restart probability |
| `seed_quantile` | `0.9` | Seed threshold |
| `use_seed` | `TRUE` | Use expression seeds |
| `use_rwr` | `TRUE` | Use the random walk |
| `use_correction` | `TRUE` | Use the expression correction |

```r
sample_network(target, net, "mossn")
sample_network(x, net, "mossn", samples = c("S1", "S30"),
               use_rwr = FALSE)
```

MOSSN runs independently per sample. A one-column matrix and a cohort
matrix give the same scores for the same sample.

### SSPGI (`method = "sspgi"`)

SSPGI compares within-sample expression ranks with a reference
benchmark. Features shared by `expr` and `reference` are ranked in
ascending order with average ties. The benchmark ranks the mean
reference expression. The edge score is the target rank difference
minus the benchmark rank difference, using `from - to`. Reversing an
edge reverses the sign.

```r
sample_network(target, net, "sspgi", reference = ref)
```

A positive score means the `from` feature ranks higher, relative to
`to`, than in the reference benchmark.

### SSN (`method = "ssn"`)

SSN measures how much the Pearson correlation of an edge changes after
the target sample is added to the reference group.

Returned columns:

- `weight`: correlation after adding the sample, minus the reference
  correlation;
- `z`: `(n - 1) * weight / (1 - r^2)`;
- `p_value`: two-sided standard normal tail of `z`;
- `p_adj`: `p_value` adjusted within the sample by `adjust`.

Zero reference variance gives a missing weight. A reference correlation
numerically equal to `1` or `-1` gives a missing test statistic.

```r
ssn <- sample_network(target, net, "ssn", reference = ref, adjust = "BH")
subset(ssn, p_adj < 0.05)
```

### iENA (`method = "iena"`)

This implementation returns the sPCC node-network score from equation 5
of the iENA paper. Each endpoint is standardised with the reference mean
and population standard deviation. The edge score is the product of
those two deviations. Zero reference variance gives a missing weight.

```r
sample_network(target, net, "iena", reference = ref)
```

A positive score means both endpoints deviate from the reference in the
same direction.

### CSN (`method = "csn"`)

CSN builds a neighbourhood for each feature from the cohort. For a
target sample it counts samples that fall in both endpoint
neighbourhoods and converts that count to a Z statistic.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `boxsize` | `0.1` | Neighbourhood fraction |
| `alpha` | `0.01` | One-sided significance threshold |
| `weighted` | `FALSE` | If `TRUE`, return `max(z, 0)` instead of a binary call |

```r
csn <- sample_network(x, net, "csn", samples = "S30")
subset(csn, weight == 1)
sample_network(x, net, "csn", samples = "S30", weighted = TRUE)
```

The default `weight` is `1` when `z` exceeds the upper normal quantile
for `alpha`, otherwise `0`. The signed statistic is always returned in
`z`.

### SWEET (`method = "sweet"`)

SWEET builds a sample-weighted single-sample network from the whole
cohort.

1. Each sample receives a weight from its mean correlation with the
   other samples.
2. A copy of the target sample is appended to the cohort.
3. The edge score combines the aggregate correlation and the perturbed
   correlation.
4. `z` standardises those scores over all returned edges of all target
   samples in the current call.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `K` | `0.1` | Perturbation strength, in `(0, 1]` |
| `z_cutoff` | `1.96` | Suggested absolute z threshold for calling an edge |

SWEET needs at least four cohort samples and non-constant samples.
`z_cutoff` is checked, and the returned table still contains every
scored edge. Call edges yourself:

```r
sweet <- sample_network(x, net, "sweet", samples = c("S29", "S30"))
subset(sweet, abs(z) > 1.96)
```

Because `z` is computed over the edges returned by that call, score one
analysis set at a time and keep that set fixed when you apply a
threshold.

### P-SSN (`method = "pssn"`)

P-SSN adapts the paired-SSN step used for tumour-normal pairs. For each
target sample, sampNet builds:

- an SSN for the tumour against the normal cohort;
- an SSN for the paired normal, after removing that normal from its own
  reference.

`weight` is `1` when the adjusted P value is below `alpha` in exactly
one of the two networks.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `pairs` | required | Named vector: tumour sample to normal column in `reference` |
| `alpha` | `0.05` | Significance cutoff |
| `adjust` | `"BH"` | Adjustment applied inside each SSN |

```r
tumor <- x[, 21:30]
normal <- x[, 1:20]
colnames(tumor) <- paste0("T", 1:10)
colnames(normal) <- paste0("N", 1:20)
pairs <- setNames(paste0("N", 1:10), paste0("T", 1:10))

pssn <- sample_network(tumor, net, "pssn", reference = normal,
                       pairs = pairs, samples = "T1")
subset(pssn, weight == 1)
```

Use `adjust = "none"` to threshold raw P values. Each normal sample can
pair with only one target.

The published Paired-SSN description leaves some choices open. This
implementation removes a paired normal from its own reference and
documents that choice.

### locCSN (`method = "locsn"`)

locCSN starts from the CSN neighbourhood and then iterates local
windows. The width of one feature's window is the standard deviation of
that feature inside the other feature's current window. Iteration stops
when the windows stay the same, or after `max_iter`. Edges that do not
stabilise use the first iteration.

If either endpoint is zero in the target sample, `z` is set to `0`.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `boxsize` | `0.1` | Starting CSN neighbourhood |
| `alpha` | `0.05` | One-sided threshold for the binary call |
| `max_iter` | `10` | Iteration limit |
| `weighted` | `FALSE` | If `TRUE`, return `max(z, 0)` |

```r
counts <- matrix(rpois(4 * 30, 4), nrow = 4,
                 dimnames = list(LETTERS[1:4], paste0("S", 1:30)))
sample_network(counts, net, "locsn", samples = "S30")
```

The iteration limit, upper-tail rule and default `alpha` are choices
made in this package. The paper does not specify them.

### Proteinarium adaptation (`method = "proteinarium"`)

The original Proteinarium tool maps seed genes onto an interactome and
connects them by shortest paths. This adaptation keeps that path idea
for a user matrix and background network.

Seeds are either:

- features with cohort z-score above `seed_z` in the sample, keeping at
  most `max_seeds` of the highest; or
- a list named by sample, for example `list(S30 = c("A", "D"))`.

Seed pairs are joined by Dijkstra shortest paths. Path cost is `1` on
every edge, or `1 / score` when `edges$score` is present. Edges on a
retained path receive `weight = 1`, or the number of paths through the
edge when `weighted = TRUE`. Paths longer than `max_length` edges are
dropped.

```r
sample_network(x, net, "proteinarium", samples = "S30",
               seeds = list(S30 = c("A", "D")))
```

A sample with fewer than two seeds returns zero weights.

### PPIX (`method = "ppix"`)

PPIXpress prunes a reference network with transcript and domain
information. PPIX keeps the pruning idea and accepts a gene- or
protein-level matrix.

A feature is expressed in a sample when its value is strictly greater
than its cutoff. An edge is retained only when both endpoints are
expressed.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `prob` | `0.25` | Cohort quantile used as the cutoff |
| `threshold` | `NULL` | Absolute cutoff, a scalar or a named vector |
| `weighted` | `FALSE` | If `TRUE`, retained edges store the smaller endpoint value |

```r
sample_network(x, net, "ppix", samples = "S30", prob = 0.25)
sample_network(x, net, "ppix", samples = "S30", threshold = 0.2)
```

Quantile cutoffs use every column of `expr`. Edges with an unmeasured
endpoint are dropped.

## 6. Reading the edge table

```r
fit <- sample_network(target, net, "ssn", reference = ref)
head(fit)
```

Useful downstream steps:

```r
# strongest absolute SSN changes
fit[order(-abs(fit$weight)), ]

# CSN calls only
csn <- sample_network(x, net, "csn", samples = "S30")
csn[csn$weight == 1, c("from", "to", "z")]

# write a table for another tool
write.csv(fit, "S30_ssn_edges.csv", row.names = FALSE)
```

Convert one sample to an adjacency matrix when a later step needs a
matrix:

```r
one <- fit[fit$sample == "S30", ]
nodes <- sort(unique(c(one$from, one$to)))
adj <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
adj[cbind(one$from, one$to)] <- one$weight
adj[cbind(one$to, one$from)] <- one$weight
```

Interpret scores within one method, one preprocessing pipeline, and one
background network. Record the method, parameters, identifier system,
and network source with the result table.

## 7. A small complete workflow

```r
library(sampNet)

expr <- as.matrix(read.csv("expression.csv", row.names = 1, check.names = FALSE))
edges <- read.csv("network.csv", stringsAsFactors = FALSE)
stopifnot(all(c("from", "to") %in% names(edges)))

# Score two methods on the same candidate edges.
mossn <- sample_network(expr, edges, "mossn")
csn <- sample_network(expr, edges, "csn", boxsize = 0.1, alpha = 0.01)

# Keep method-specific calls or ranks separately.
csn_calls <- csn[csn$weight == 1, ]
mossn_top <- mossn[order(mossn$sample, -mossn$weight), ]

write.csv(mossn, "mossn_edges.csv", row.names = FALSE)
write.csv(csn_calls, "csn_calls.csv", row.names = FALSE)
```

If you have a reference group:

```r
ref <- as.matrix(read.csv("reference.csv", row.names = 1, check.names = FALSE))
ssn <- sample_network(expr, edges, "ssn", reference = ref, adjust = "BH")
ssn_hits <- ssn[ssn$p_adj < 0.05, ]
```

## 8. Common errors

| Message | Cause | What to do |
| --- | --- | --- |
| `must be a nonempty finite numeric matrix` | `expr` or `reference` is not a numeric matrix, or contains `NA`/`Inf` | Convert the object and remove or impute missing values |
| `requires unique nonempty row and column names` | Missing or duplicated IDs | Set unique feature and sample names |
| `edges must be a data frame with from and to columns` | Edge list columns are named differently | Rename the endpoint columns |
| `match its endpoints to expr row names` | Network IDs and matrix IDs differ | Use one identifier system |
| `Self-loops are not supported` | An edge connects a feature to itself | Remove those rows |
| `Target and reference samples overlap` | A target name also appears in `reference` | Split the matrices so the sets are disjoint |
| `does not take a reference matrix` | `reference` was supplied to a cohort method | Drop `reference` for MOSSN, CSN, PPIX, SWEET, locCSN or Proteinarium |
| `CSN needs ... nonnegative expression` | Negative values in a CSN or locCSN run | Use a non-negative matrix |
| `pssn requires pairs` | Tumour-normal pairing is missing | Supply a named `pairs` vector |
| `No feature pair passes the correlation cutoff` | Automatic network is empty | Lower `net_cutoff` or supply `edges` |

## 9. Reproducibility notes

- Set a seed before any simulation. The scoring functions themselves
  are deterministic for a fixed input.
- MOSSN tie-breaking can differ from a NumPy argsort when propagation
  scores are exactly equal.
- Automatic coexpression networks depend on the cohort in `expr`,
  including samples that are not listed in `samples`.
- SWEET z values depend on which samples and edges are included in the
  call.
- PPIX quantile cutoffs also use every column of `expr`.

## 10. References

- MOSSN: Chen Z, Wang Z, Frishman D (2026). MOSSN: a multi-omics
  framework for sample-specific protein interaction networks in cancer.
  *Bioinformatics Advances* 6(1):vbag346.
  [doi:10.1093/bioadv/vbag346](https://doi.org/10.1093/bioadv/vbag346)
- SSPGI: Chen et al. (2021). *Briefings in Bioinformatics*.
  [doi:10.1093/bib/bbaa268](https://doi.org/10.1093/bib/bbaa268)
- SSN: Liu et al. (2016). *Nucleic Acids Research*.
  [doi:10.1093/nar/gkw772](https://doi.org/10.1093/nar/gkw772)
- iENA: Yu et al. (2017). *Nucleic Acids Research*.
  [doi:10.1093/nar/gkx787](https://doi.org/10.1093/nar/gkx787)
- CSN: Dai et al. (2019). *Nucleic Acids Research*.
  [doi:10.1093/nar/gkz172](https://doi.org/10.1093/nar/gkz172)
- SWEET: Chen et al. (2023). *Briefings in Bioinformatics*.
  [doi:10.1093/bib/bbad032](https://doi.org/10.1093/bib/bbad032)
- Paired-SSN: Guo et al. (2019). *PLOS Computational Biology*.
  [doi:10.1371/journal.pcbi.1007520](https://doi.org/10.1371/journal.pcbi.1007520)
- locCSN: Wang, Choi and Roeder (2021). *PNAS*.
  [doi:10.1073/pnas.2113178118](https://doi.org/10.1073/pnas.2113178118)
- Proteinarium: Armanious et al. (2020). *Genomics*. Concept only.
- PPIXpress: Will and Helms (2016). *Bioinformatics* 32(4):571.
  Concept only.

## 11. Citation

```r
citation("sampNet")
```

When using `method = "mossn"`, cite Chen, Wang and Frishman (2026).
Cite the package and the paper for each additional method used in an
analysis.
