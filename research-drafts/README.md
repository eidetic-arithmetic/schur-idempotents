# Schur idempotent norms: research drafts

**Work in progress.** These notes are separate from [Paper I](../README.md#paper-i--row-degree-and-the-set-of-norms-of-schur-idempotent-multipliers). The new mathematical claims have not been independently reviewed or formalized in Lean. The numerical checker tests the Bridge inequalities given the formulas; it does not verify the analytic proof.

| Draft | Files |
| --- | --- |
| A Schur norm interval across the square root of two and one-sided accumulation | [PDF](bridge.pdf) · [TeX](bridge.tex) · [numerical checker](bridge.py) |
| Two more edges and the second accumulation point | [PDF](accumulation.pdf) · [TeX](accumulation.tex) |
| The second derivative of the Schur norm spectrum | [PDF](kernel.pdf) · [TeX](kernel.tex) |
| Fifteen sequences just below the first Schur interval | [PDF](fifteen.pdf) · [TeX](fifteen.tex) |
| Fifteen sequences below each late accumulation point | [PDF](recur.pdf) · [TeX](recur.tex) |

The [factorization appendix](accumulation.pdf) proves the real Gram completion and compactness facts used throughout. Related PDFs include [Comb](comb.pdf), [Connected interpolation](connected.pdf), [Ports](ports.pdf), [Rays](rays.pdf), [Spacing](spacing.pdf), and [Tripod](tripod.pdf).

Cited companion notes are included as draft LaTeX sources, along with the [incidence interval guide](incidence-intervals.md). Some citations refer to earlier work outside this collection. Paper I’s citable version remains unchanged. To rebuild a selected PDF, run `latexmk -pdf -halt-on-error NAME.tex` in this directory. The Bridge checker uses Python 3 and NumPy.

## The exact half-line (new research draft)

[The exact half-line and the order of the Schur idempotent norm spectrum](exact-half-line/) joins the first interval to the entire half-line at the attained endpoint approximately 1.27470512367257, including the fixed-girth perfect-kernel result. Includes the original paper and a separate certificate and dependency package; see its own verification limits. This does not replace the published Paper I or any older draft.

## An amenable left interval at the balanced cubic tree

[New research draft](amenable-left-interval/) proposes actual six-shift indicator Schur norms throughout a punctured left neighborhood of the balanced cubic tree on countable virtually solvable groups of arbitrarily large prescribed finite girth. It extends the earlier finite-group closure construction. The endpoint and right neighborhood in the actual amenable spectrum remain open. Includes the original manuscript, five directly cited proofs and selected companions. See its separate verification record; the analytic proof awaits independent review.

## Constrained spectra and central quotient neighborhoods (December 26, 2026)

[Nine further research notes](constrained-and-central-spectra/) cover the high-girth maximum, density of constrained interiors, unequal-degree forest intervals, open subcubic tree neighborhoods, and a corrected row-two derived-set classification. They also give two-sided neighborhoods of the balanced cubic tree via central quotient families, simultaneous prices for double covers, and signed long-path and return estimates. Exact amenable realization at and above the balanced-tree endpoint remains open, and the exact row-two rank-three conclusion is conditional. See the dated source table and finite verification record.

## Actual amenable intervals and derived Schur spectra (December 26, 2026 UTC — later research checkpoint)

[Twenty new research manuscripts](amenable-interval-and-derived-spectra-2026-12-26/) now propose actual six-shift translation Schur norm attainment on both sides of the balanced cubic tree (including the endpoint), even on residually finite solvable groups, strengthening the earlier left-only and Fourier–Stieltjes constructions. The package also develops simultaneous prime-cover prices, optimal logarithmic actual derived length and four virtual derived steps; an effective word-problem degree range; the proposed exact ordinal height at derived length three, Cantor lifting at length four, and virtual wreath criteria; and a computed row-two derived-set gap, isolated finite-mask values, and grounded-ray stability. Previous release notes are historical descriptions at their own checkpoints. All source dates and exact original files are recorded; these are research drafts with distinct verification limits, not a new independent referee or Lean certificate.

## Critical groups, binary covers and constrained tree/row spectra (December 26, 2026 UTC — further research checkpoint)

[Ten additional manuscripts](critical-group-and-constrained-spectra-2026-12-26/) propose an octagonal separation excluding derived-length-three minimizers at the first perfect group price, the exact first two critical honeycomb face minima, a simultaneous actual amenable binary central-cover cube, a connected subcubic interval extension through 1.291204, and two new necessary tests for persistent singleton masses. The general first perfect group price, remaining subcubic interval and full row-two classification remain open. See the dated source provenance, citation crosswalk and verification boundaries. Earlier releases remain historical checkpoints.

## Persistent column ratios (December 26, 2026 UTC — later research checkpoint)

[Two additional original notes](persistent-column-ratios-2026-12-26/) propose a weighted Green matrix inequality for grounded incidence rays and a two-price comparison eliminating constant-ratio persistent singleton profiles on compact subintervals of the lower row-two window. The remaining rank-three obstruction requires persistent variation of column ratios themselves. See dated source identities, direct dependencies and the original numerical certificate scope; the interval replay and full analytic proof have not been rerun here.

## Local singleton patterns and sharp fork cutoff (December 26, 2026 UTC — later research checkpoint)

[Two original research notes](sharp-fork-cutoff-2026-12-26/) propose a uniform local solution of the translated price equations for every singleton pattern near the bare crossing and a sharp finite cutoff at column 23 for grounded forks with the stated early marks. Their source-reported certificates count 1,043 early-mark family norms and 997 first-derived points of the row-two spectrum in the specified upper interval, with no second-derived points there. Full rank-three classification and realization of arbitrary translated solutions remain open. Exact notes, numerical checkers, compressed data, direct proof dependencies and verification limits are supplied. Earlier releases remain unchanged.

## Incidence-ray rigidity and short-period exclusions (December 26, 2026 UTC — continuation)

[The updated sharp-fork collection](sharp-fork-cutoff-2026-12-26/#december-26-2026-utc--incidence-ray-rigidity-and-short-period-exclusions) includes two additional original notes: recovery of comparable exponentially decaying incidence-ray profiles from the full Gram, uniform trace-deficit curvature, uniqueness on finite grounded bipartite cores with an exterior gap, and exclusion of positive singleton profiles of periods one through three throughout the stated lower row-two window. Period four outer coverage and unrestricted persistent-profile exclusion remain open. See the separate verification boundaries and original checker.

## Row-two derivative and probability stability (December 26, 2026, late UTC)

[The row-two synthesis and optimizing-probability stability](row-two-derivative-2026-12-26/) collects the finite-cutoff theorem, geometric bare-end approximants, pointwise ratio and mean-slope bounds, the new many-ray deficit theorem, and the latest explicit partition: 348 of 366 lower cylinders covered (16,944 leaves). The full rank-three conclusion remains conditional on the remaining 18 cylinders. See the fresh limited finite checks and provenance in the collection.

## Row-two sharp transport and localized rigidity (December 26, 2026, further UTC checkpoint)

[Updated row-two collection](row-two-derivative-2026-12-26/#26-december-2026-2354-utc--further-research-checkpoint): localized rigidity and finite switching with strict tail slack, a one-amplitude expansion assuming convergence, and the refined $m+939$ cutoff for passing fork records. The partition now comprises 362/366 lower cylinders (31,578 leaves), with four left. Source-reported certificates, exact bytes and verification scope are supplied; rank-three classification remains conditional.

## Row-two rank three: completed partition (December 26, 2026, 23:58 UTC source)

[Revised research manuscript and complete certificate](row-two-derivative-2026-12-26/#26-december-2026-2358-utc-source--complete-partition-and-exact-rank-three) gives the proposed exact Cantor–Bendixson rank three for row degree at most two, every column bound at least three and every girth bound including forests. All 366 lower cylinders (34,343 leaves) are covered by source-reported numerical tests; the finite partition contingency in previous checkpoint notes is discharged. Exact original files and checksums supplied; this is a computer-assisted research draft pending independent full proof and numerical audit.
