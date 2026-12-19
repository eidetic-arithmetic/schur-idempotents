# Research draft: incidence intervals

**Work in progress. Not independently reviewed.**

## Explicit intervals from incidence masks of biregular graphs

This thread asks how far the two-ones-per-row interval extends and how
early any interval can start. See questions 1, 2 and 6 in the
Etz–Gray paper.
Write $R_{k,l}$ for the set of Schur multiplier norms of zero–one masks
with at most $k$ ones per row and $l$ per column. Omit the second index
when columns are unrestricted. Countable masks suffice.

### Explicit bounds

$$
[1.31399,1.31432]\subset R_{2,3},\qquad
[1.37786,1.407]\subset R_{2,52},\qquad
[1.37786,\sqrt 2]\subset R_2.
$$

All these realizations can be sums of two blocky masks (disjoint unions
of rectangles). The first inclusion gives an explicit interval below the paper’s 1.3372 cutoff. The third inclusion extends
its 1.407 cutoff. On this entire interval the minimum row bound is two,
since a mask with at most one entry per row has norm at most one.
Every point in either nondegenerate interval belongs to every iterated
derived set of the unrestricted spectrum, since the interval itself has
no isolated points.

The proof uses an extra incidence operation. Start with a bipartite
graph of degrees $a,b$, then make its **edges** the rows of the mask
and its **vertices** the columns. For $(2,3)$ this amounts to replacing
each edge of a cubic graph by a path of length four in the mask graph.
The two endpoint types let us use different weights in both norm tests.
