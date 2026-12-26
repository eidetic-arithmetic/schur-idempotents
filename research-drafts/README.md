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
