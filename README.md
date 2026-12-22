# sSID: Sign-augmented Structural Intervention Distance

**sSID** is an R package for evaluating and comparing causal graph structures based on signed directed acyclic graphs (DAGs).  It generalizes the Structural Intervention Distance (SID) framework by incorporating sign (positive or negative) information, often found in biological databases.

## Installation

Use `BiocManager` to install sSID from GitHub with its CRAN and Bioconductor
dependencies, including `pcalg`, `igraph`, `Matrix`, and `RBGL`.

```r
# Run the first line only if these installation tools are missing.
install.packages(c("BiocManager", "remotes"))
BiocManager::install("noriakis/sSID", update = FALSE)
```

## Usage

Use the same node order in all four matrices. Entry `[i, j]` represents
the edge from node `i` to node `j`. Pass the reference and estimated DAGs
as **binary adjacency matrices** (0 or 1) in the first two arguments.
Pass their signs separately in the next two arguments (+1 or -1 for
an edge, 0 for no edge).

In this example, the estimated graph `H1` adds the edge 3 → 4 and
reverses the sign of the edge 2 → 5.

```r
library(sSID)

G <- rbind(c(0,1,1,1,1),
           c(0,0,1,1,1),
           c(0,0,0,0,0),
           c(0,0,0,0,0),
           c(0,0,0,0,0))

H1 <- rbind(c(0,1,1,1,1),
            c(0,0,1,1,1),
            c(0,0,0,1,0),
            c(0,0,0,0,0),
            c(0,0,0,0,0))
H1[2, 5] <- -1

# Here abs() gives binary adjacency matrices because all edges are +1 or -1.
result <- sSID(abs(G), abs(H1), sign(G), sign(H1))
weighted_result <- sSID(abs(G), abs(H1), sign(G), sign(H1), weighted = TRUE)

result$score           # 1
weighted_result$score  # 2
```

## Acknowledgements

This package is derived from the original SID R package developed by
Jonas Peters and maintained by Fred Gruber.

The original implementation has been extended to incorporate regulatory
sign information through the sign-augmented Structural Intervention
Distance (sSID) and its weighted variant (wsSID).

- [Original SID package on CRAN](https://CRAN.R-project.org/package=SID)
- [Original source code](https://github.com/fkgruber/SID_cran)

## License

This package is distributed under the FreeBSD license. The original
copyright notices have been retained in the corresponding source files.
See [COPYING](COPYING) for the full license terms.

## References

Peters, J. and Bühlmann, P. (2015).
[Structural Intervention Distance for Evaluating Causal Graphs](https://doi.org/10.1162/NECO_a_00708).
*Neural Computation*, 27(3), 771–799.
