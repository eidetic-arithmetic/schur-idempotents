# Row-two derived spectrum and stability of optimizing probabilities

**Research drafts — 26 December 2026, late UTC checkpoint.** These are additions to the earlier [sharp fork cutoff](../sharp-fork-cutoff-2026-12-26/) and [persistent column ratios](../persistent-column-ratios-2026-12-26/) packages. Earlier editions and Paper I remain unchanged.

## Principal papers

- [The third derivative of the row-two Schur spectrum](rank-three.pdf) ([LaTeX](rank-three.tex), [technical appendices](rank-three-estimates.tex)): a proposed reduction of $D'''=\operatorname{Perf}(D)$, with exact second derivative, to verification of a finite partition of **366** lower cylinders. The manuscript's theorem is conditional on completing all 366. The quantitative local rigidity and bounded final active singleton (index at most 1569) are asserted independently for verified words. The later computational checkpoint includes **348 of 366** cylinders, with 16,944 leaves; 18 remain. See [coverage](fork-coverage.md) and [continuation](fork-continuation.md).
- [Two finite approximations](ray-terminal.pdf) ([LaTeX](ray-terminal.tex), [integer checker](ray-terminal.py)): geometric scales from both sides for bare ends, with explicitly bounded finite approximants.
- [The first distant mark](ray-switch.pdf) ([LaTeX](ray-switch.tex), [checker](ray-switch.cpp), [data](ray-switch.dat)): first-derivative classification near unmarked bipartite ends by a geometric sequence.
- [The unmarked ends](bare-ends.pdf) ([LaTeX](bare-ends.tex)): companion identification of possible ungrounded end prices, used in the synthesis.
- [How much can a maximizing probability move?](ray-masses.pdf) ([full text](ray-masses.md)): under a fixed mask consisting of a connected finite core with finitely many rays, the exterior gap and norm below √2, the draft asserts uniqueness of the optimizing probability and two-sided deficit control by the weighted local mass-change functional plus inactive-row slack. It separates uniform square-root ℓ1 stability from the stronger Hellinger comparison, which needs lower bounds on active relative masses and inactive-row slack. No convergence assumption on consecutive mass ratios is used. This is an independent analytic draft argument, not a completed referee audit.

## New technical tools

[Whole-line cutoff](ray-depth.md) · [Pointwise rigidity](ray-edge.md) · [Scalar calibration](ray-pair.md) · [Chord penalty](ray-penalty.md) · [Mean-slope Gram bounds](ray-jensen.md) · [Marked mean-slope bounds](ray-jensen-marked.md) · [Voltage endpoints](ray-ratio.md). The quantitative continuation certificate, its inputs and C++ kernels are included alongside the original source. Some retained TeX and Markdown links point to private original paths; the public counterparts are colocated here, except the internal history links in the ray-masses narrative, which are not required to read its theorem.

## Status and reproduction

The latest source's full real-variable verification is source-reported. A fresh replay of the two small integer checkers was successful, and a separate structural examination of the compressed partition found exactly the advertised leaves and cylinders. This is not an independent replay of the full numerical interval calculation, nor a full analytic or Lean audit. See [VERIFICATION.md](VERIFICATION.md). All retained source files are original bytes; [source manifest](SOURCE-BLOBS.tsv) and [SHA-256 checksums](SHA256SUMS) record the exact versions. No newer unverified private research notes or organizational history are copied.  
