# Schur idempotents

**Recent research drafts: Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The latest draft collections carry the named research-program credit in standalone manuscripts. Each revised collection records attribution-only changes and the exact previous source snapshot in CREDIT-EDITION.tsv. Earlier papers and formal verification artifacts are unchanged.

## Mixed-sign covariance continuation — 28 December 2026 UTC

[New row-two research drafts](research-drafts/row-two-derivative-2026-12-26/README.md): corrected determinant normalization, joint mixed-term payment, sharp scalar sign cost, full covariance and uniform finite-band approximation. The strict comparison required for unrestricted nonlinear rigidity remains open.

## Cut response and sharp grounding costs — 27 December 2026 UTC

[Latest row-two draft continuation](research-drafts/row-two-derivative-2026-12-26/README.md): positivity and locality of the ordinary spine-cut Gram, a nearest-neighbor reduction of the physical weighted response, a strictly positive corrected pure-shunt trace cost, and sharp convex bounds on both spectral endpoints. The two mixed terms and unrestricted weighted response sign remain open. The finite coefficient checker was freshly replayed; these are not new Lean-certified theorems.

## Distant-diagonal recovery and spectral boundaries — 27 December 2026 UTC

[New continuation](research-drafts/row-two-derivative-2026-12-26/README.md): sharp graded-line diagonal recovery and successive inverse boundaries, exact tests for the corrected cut sign. The general nonlinear mixed-profile rigidity question remains open.

## Sharp all-fork cutoff and pressure continuations — 27 December 2026 UTC

The [row-two research draft](research-drafts/row-two-derivative-2026-12-26/README.md) now gives the sharp last active singleton column 154 on every simple fork above the transition, with strict slack from 155. The source team reports the stronger fixed-cut and continuation replay on all 34,343 leaves. The unrestricted mixed-profile rigidity problem remains open. Earlier editions and rank results are retained.

## Sharp accumulation catalogue and rigidity continuations — 27 December 2026 UTC

The [row-two research draft](research-drafts/row-two-derivative-2026-12-26/README.md) identifies the first 6,144 accumulation prices above the transition and proves a sharp last-active index 154 on the sixteen longest lower prefixes. All-fork optimal cutoff and unrestricted mixed-profile rigidity remain open. These are draft source-reported results, distinct from the earlier formally verified paper; no new Lean or full independent numerical audit is claimed.

Papers and Lean formalizations on idempotent Schur multipliers and the values taken by their norms.

## Paper I — Row degree and the set of norms of idempotent Schur multipliers

Nick Etz and Jason Gray.

[Read the paper (PDF)](papers/row-degree/Row-Degree-and-Schur-Idempotent-Norms.pdf) · [LaTeX source](papers/row-degree/Row-Degree-and-Schur-Idempotent-Norms.tex) · [Proof audit](papers/row-degree/PROOF-AUDIT.md)

Version 1.0 is archived at [doi:10.5281/zenodo.25303561](https://doi.org/10.5281/zenodo.25303561). The DOI [10.5281/zenodo.25303560](https://doi.org/10.5281/zenodo.25303560) always leads to the latest version.

A zero–one matrix $A$ acts on bounded operators by entrywise multiplication, $T\mapsto A\circ T$. When this map is bounded it is an idempotent Schur multiplier. Let $\mathcal N$ be the set of norms that arise. The paper addresses two questions.

**How is the norm related to the number of ones in the rows?**

- **A. Few ones per row.** A matrix with at most $k$ ones in each row has norm at most $\sqrt k$. For $x\ge1.4645$ and for $1.407\le x\le\sqrt2$ this is the only restriction: some matrix of norm $x$ has at most $k$ ones in each row if and only if $x^2\le k$. In particular these numbers all belong to $\mathcal N$.
- **B. Degree four.** If the columns are distinct and the norm is less than $9/7$, every row has at most four ones. The constant $9/7$ is sharp.

**What does the set $\mathcal N$ look like?**

- **C. Below $4/\pi$.** A connected matrix without repeated or zero rows and columns, of norm at most $4/\pi$, is a cycle or a path with bounded pieces at its ends. The number of norms up to $4/\pi-\delta$ has exact order $\delta^{-1/2}$.
- **D. No interval near $4/\pi$.** There is an explicit $\sigma>1.2746>4/\pi$ such that $\mathcal N$ has only finitely many accumulation points below each $t<\sigma$. So no interval of norms starts below $\sigma$.
- **E. Closedness.** $\mathcal N$ is closed, with an explicit bound for the size of a finite matrix that attains the right end of a gap.

## Related work

Levene asked whether $4/\pi$ is the least accumulation point of $\mathcal N$, whether $\mathcal N$ is closed, and where half-lines and intervals of norms occur. Zixuan He answered these questions independently, and his preprints appeared first: [Discrete and continuous regions of the Schur idempotent norm spectrum](https://doi.org/10.5281/zenodo.25148165) and [Two block masks already produce intervals of Schur idempotent norms](https://doi.org/10.5281/zenodo.25144627), both deposited on December 13, 2026. They prove finiteness below $4/\pi$, closedness, and the half-line $[\sqrt{26}/3,\infty)$. The introduction of the paper describes the overlap in detail.

Paper I leaves open Levene's question whether some accumulation point is approached only from above. A [separate research draft](research-drafts/bridge.pdf) proposes a negative answer; its analytic proof has not been independently reviewed or formalized in Lean. See the [research drafts](research-drafts/) for that note and related work.

## Main formal statements

All are in [`Main.lean`](Lean/SchurIdempotents/Main.lean), in terms of bounded operators on complex $\ell^2$ spaces.

| Paper | Lean declarations |
| --- | --- |
| A — few ones per row | `main_half_line`, `main_half_line_subset`, `main_blocky` |
| B — degree four | `main_row_degree`, `main_col_degree`, `main_degree_sharp` |
| C — below 4/π | `main_structure`, `main_least_accumulation`, `main_order_type`, `main_count` |
| D — no interval near 4/π | `main_sigma`, `main_finite_accPt`, `main_accPt_below`, `main_no_interval` |
| E — closedness and finite witnesses | `main_closed`, `main_witness`, `main_closed_row`, `main_closed_blocky` |

Every numbered theorem, proposition, lemma, and corollary is formalized, in Lean 4.36.0 with Mathlib v4.36.0. The [axiom audit](Lean/AXIOM-AUDIT.txt) covers 131 declarations, which depend only on propositional extensionality, classical choice, and quotient soundness. The [proof audit](papers/row-degree/PROOF-AUDIT.md) gives the Lean name of each claim, the differences in form, and the numerical remarks that are not proved.

## Reproduce

Install [elan](https://github.com/leanprover/elan). From the repository root, the following checks file integrity, checks the numerical certificates in exact arithmetic, builds the library, and compares the axiom dependencies with the recorded audit.

```sh
bash scripts/verify.sh
```

The script prints the directory that holds its logs. Set `VERIFY_LOG_DIR` to choose it. To skip Lean and run only the integrity and certificate checks, use `bash scripts/verify.sh --checks-only`.

For the Lean build alone:

```sh
cd Lean
lake exe cache get
lake build
lake env lean Audit.lean
```

To build the manuscript:

```sh
cd papers/row-degree
latexmk -pdf -halt-on-error Row-Degree-and-Schur-Idempotent-Norms.tex
```

## Credits and license

Assisted by OpenAI Astra and Anthropic Claude.

The Lean formalization, code, and certificate data are distributed under the [MIT License](LICENSE). The manuscript (PDF and LaTeX source) is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Historical Zenodo preprint mirror — 2 January 2027

- **Well-ordering and closure of Fourier norms at bounded exponent** — preliminary historical manuscript, Jason Gray; fixed-exponent ordinal spectrum and trace-norm closure. Six supporting Lean modules and finite checker accompany the written proof; no fresh kernel replay or peer review is claimed. [Zenodo v0.1](https://doi.org/10.5281/zenodo.25776301). [Manuscript, proof scope and source manifest](research-drafts/fourier-norms-at-bounded-exponent/README.md).
