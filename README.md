# sampNet

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R](https://img.shields.io/badge/R-%3E%3D%203.5-276DC3.svg)](https://www.r-project.org/)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://github.com/bioUroZC/SampNet)

**sampNet** builds sample-specific undirected molecular networks from a
single-omics expression matrix. One function, `sample_network()`, scores
candidate interactions for each target sample. The matrix can hold gene
expression or protein abundance. Candidate edges can come from a PPI,
a functional association network, or a user-supplied edge list.

The package keeps a shared input contract and a tidy edge table. Each
method keeps its own score definition, so weights are interpreted within
one method.

Full usage is in the [user manual](MANUAL.md). Function-level help is
`?sample_network`.

## Highlights

- Ten sample-specific scoring methods behind one interface
- Base R only: `stats` and `utils`
- Feature-by-sample matrices with matching feature IDs
- Optional background network, or a cohort coexpression network when a
  method needs edges and none are supplied
- Pairwise methods can score every measured feature pair
- Output is a long edge table ready for filtering, ranking, or export

## Methods

| Method | `method` | Input | Edge score |
| --- | --- | --- | --- |
| [MOSSN](https://doi.org/10.1093/bioadv/vbag346) | `"mossn"` | One sample or a cohort, plus a background network | Non-negative score from within-sample expression correction and random walk with restart |
| [SSPGI](https://doi.org/10.1093/bib/bbaa268) | `"sspgi"` | Target sample, reference group, background network | Change in the endpoint rank difference relative to the reference benchmark |
| [SSN](https://doi.org/10.1093/nar/gkw772) | `"ssn"` | Target sample and reference group | Change in Pearson correlation after adding the sample, with a two-sided approximate P value |
| [iENA](https://doi.org/10.1093/nar/gkx787) | `"iena"` | Target sample and reference group | sPCC node-network score: product of standardized endpoint deviations |
| [CSN](https://doi.org/10.1093/nar/gkz172) | `"csn"` | Non-negative cohort matrix that contains the target | Binary edge, or the positive part of the Z statistic |
| [SWEET](https://doi.org/10.1093/bib/bbad032) | `"sweet"` | Whole cohort | Sample-weighted correlation-change score and z value |
| P-SSN, adapted from [Paired-SSN](https://doi.org/10.1371/journal.pcbi.1007520) | `"pssn"` | Tumour samples, normal cohort, and pairing | `1` when the edge is significant in exactly one of the paired networks |
| [locCSN](https://doi.org/10.1073/pnas.2113178118) | `"locsn"` | Non-negative expression matrix | Local-window CSN statistic and binary edge |
| Proteinarium adaptation | `"proteinarium"` | Expression matrix and background network | Edges on shortest paths between seed features |
| PPIX, adapted from [PPIXpress](https://sourceforge.net/projects/ppixpress/) | `"ppix"` | Target sample, cohort matrix, background network | `1` when both endpoints are expressed in that sample |

PPIX and Proteinarium follow the published ideas. They are adaptations
for gene- or protein-level matrices. See the [user manual](MANUAL.md)
for the exact rules used here.

## Installation

Install from GitHub after the repository is published:

```r
install.packages("remotes")
remotes::install_github("bioUroZC/SampNet")
```

Install from a local source tree:

```r
install.packages("sampNet", repos = NULL, type = "source")
# or, from the directory that contains DESCRIPTION:
# R CMD INSTALL .
```

From a source tarball:

```bash
R CMD INSTALL sampNet_0.2.0.tar.gz
```

sampNet needs R 3.5 or later and uses only packages that ship with R.

## Quick start

The example uses four features and 30 simulated samples. Rows are
features and columns are samples.

```r
library(sampNet)

set.seed(42)
x <- matrix(runif(120), nrow = 4,
            dimnames = list(LETTERS[1:4], paste0("S", 1:30)))
net <- data.frame(from = c("A", "B", "B"), to = c("B", "C", "D"))
target <- x[, "S30", drop = FALSE]
ref <- x[, 1:29]

sample_network(target, net, "mossn", lam = 2, rwr_alpha = 0.3, seed_quantile = 0.9)
sample_network(target, net, "sspgi", reference = ref)
sample_network(target, net, "ssn", reference = ref, adjust = "BH")
sample_network(target, net, "iena", reference = ref)
sample_network(x, net, "csn", samples = "S30", boxsize = 0.1, alpha = 0.01)
sample_network(x, net, "ppix", samples = "S30", prob = 0.25)
```

A typical result looks like this:

```text
  sample from to method  weight
1    S30    A  B  mossn 0.23737
2    S30    B  C  mossn 1.00000
3    S30    B  D  mossn 2.10841
```

SSN, iENA and CSN can omit `edges` and then score every feature pair.
Each target sample produces `p * (p - 1) / 2` rows. MOSSN, SSPGI, PPIX
and Proteinarium need a background network. If `edges` is omitted for
those four methods, sampNet builds a cohort coexpression network and
prints a message.

## Input format

**Expression matrix.** A finite numeric matrix with unique feature names
in rows and unique sample names in columns. Missing values are rejected.

```text
     S1   S2   S3
A   4.2  5.3  6.1
B   7.1  6.4  5.8
C   3.5  2.8  4.0
```

**Edge list.** A data frame with `from` and `to`. Feature IDs must match
the matrix row names. Duplicate and reverse edges are collapsed.
Self-loops are rejected. An optional `score` column, where larger means
more confident, sets Proteinarium path costs to `1 / score`.

```text
from  to  score
A     B    0.97
B     C    0.91
B     D    0.88
```

**Reference matrix.** SSPGI, SSN, iENA and P-SSN need `reference`.
Target samples and reference samples must be distinct and on comparable
scales. Features are aligned by name.

## Output

Every method returns a data frame with at least:

| Column | Meaning |
| --- | --- |
| `sample` | Target sample name |
| `from`, `to` | Edge endpoints |
| `method` | Method name |
| `weight` | Sample-specific edge score |

Some methods add columns:

| Method | Extra columns |
| --- | --- |
| SSN | `z`, `p_value`, `p_adj` |
| CSN, locCSN | signed `z` |
| SWEET | `z`, `sample_weight` |
| P-SSN | `delta_tumor`, `delta_normal`, `p_tumor`, `p_normal` |

Keep only the edges you need after scoring. For example, retain CSN
calls with `weight == 1`, or SWEET edges with `abs(z) > 1.96`.

## Choosing a method

| Question | Start with |
| --- | --- |
| Reweight a fixed PPI for one sample | MOSSN |
| Compare a sample with a reference group on a background network | SSPGI |
| Test whether adding one sample changes an association | SSN |
| Score node-pair deviation from a reference group | iENA |
| Build a binary network for one cell or sample from a cohort | CSN or locCSN |
| Estimate a sample-weighted single-sample correlation network | SWEET |
| Find edges that differ between a tumour and its paired normal | P-SSN |
| Prune a reference network by sample expression | PPIX |
| Connect sample-high features through a background network | Proteinarium |

Read the score definition before comparing methods. A MOSSN weight, an
SSN correlation change, and a CSN binary call are different quantities.

## Documentation

- [User manual](MANUAL.md): data rules, each method, parameters,
  interpretation, and worked examples
- `?sample_network`: argument reference and method notes
- [NEWS.md](NEWS.md): version history

## Citation

If you use sampNet, cite the package. If you use MOSSN, also cite:

Chen Z, Wang Z, Frishman D (2026). MOSSN: a multi-omics framework for
sample-specific protein interaction networks in cancer.
*Bioinformatics Advances* 6(1):vbag346.
[doi:10.1093/bioadv/vbag346](https://doi.org/10.1093/bioadv/vbag346)

```r
citation("sampNet")
```

References for the other methods are listed in `?sample_network` and in
the [user manual](MANUAL.md).

## License

sampNet is released under the GNU General Public License, version 3.
See [LICENSE](LICENSE).
