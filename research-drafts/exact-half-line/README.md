# The exact Schur half-line and the order of the norm spectrum

**Research draft — not a new version of Paper I.** The manuscript and its companion files are taken byte-for-byte from the Math research program's source snapshot `875255dc2e08c39fcf55c6a598bc08be4efe71f1`. This is a written proof with computational interval certificates, not an independently refereed paper or a full Lean formalization. It preserves the original research note and its wording.

[Main paper (PDF)](spectrum.pdf) · [LaTeX source](spectrum.tex) · [Source-object manifest](SOURCE-BLOBS.tsv) · [SHA-256 checksums](SHA256SUMS) · [Local citation crosswalk](CITATIONS.md) · [Verification record](VERIFICATION.md) · [Join checker](spectrum.py) · [Interval replay](spectrum.sh)

For the set $\mathcal N_g$ of finite norms of zero–one Schur multipliers, allowing infinite masks whose incidence graph has girth at least a fixed positive integer $g$, the draft proves that
``
sigma = 1.274705123672569848…
N_g'' = Perf(N_g) = [sigma, infinity) ⊆ N_g.
```
Here sigma is the norm of the double ray with one extra leaf. The exact first possible interval and half-line begin at the same attained endpoint. Prescribing finite girth loses only finitely many isolated values. Theorems 1.2–1.3 address order type, strict approach of accumulation points on both sides, and end/attainment structures. The degree-bounded and forest corollary has **finite** upper endpoints 1.303639 and 1.290464 respectively, not the whole unrestricted ray.

## Reading the proof

The local version of each directly cited written companion is included here, together with the recursively cited local source files (104 TeX notes in the citation crosswalk), so older private hyperlinks in the archived PDF and source can be resolved by matching the filename to the local companion. Paper I remains [available in its own release](../../papers/row-degree/Row-Degree-and-Schur-Idempotent-Norms.pdf).

| Interval | Principal proof(s) |
|---|---|
| sigma to sigma + 10^-12 | [Two spacings](doublet.pdf), [precision](precision.pdf), [ratios](ratios.pdf), [source](doublet.tex) |
| 1.274705123673335 to 1.274937642416162 | [Fine](fine.pdf), [scales](scales.pdf), [stencil](stencil.pdf), [link-grid source](linkgrid.tex), [response source](response.tex) |
| 1.274925581 to 1.2790084 | [Paving](paving.pdf), [links](links.pdf) |
| T13 to 1.290464 | [Bands](bands.pdf), [periodic-runs source](runs.tex), [interval3 source](interval3.tex), [extension7 source](extension7.tex), [interval9 source](interval9.tex), [asymmetric source](asymmetric.tex) |
| 1.290464 onward at any prescribed finite girth | [Decorated](decorated.pdf), [girth](girth.pdf) |
| Order and ends | [Fifteen](fifteen.pdf), [rays](rays.pdf), [one-end](one-end.pdf), [infinity](infinity.pdf), [dirichlet](dirichlet.pdf), [rigid](rigid.pdf), [escape](escape.pdf), [unique](unique.pdf), [two scales](two-scales.pdf) |

## Verification and limits

The supplied `spectrum.sh` reproduces the new continuous interval joins, including the exact rational endpoint adjacency from parsed binary64 values, fine-grid constants, the two-spacing integer recursion, and compiled finite interval tests. The analytic estimates, endpoint bounds and older periodic bands require the individual written proofs and their own checks. The original script expects Bash, Python 3, g++ (C++17), and xz, under the arithmetic/rounding assumptions in `stencil.tex` and `fine.tex` (including binary long double with at least 64 bits of precision). Do not substitute a finite search or uncontrolled floating-point rounding for this proof.

```sh
python3 spectrum.py
python3 fine_grid.py
bash spectrum.sh
```

The archived combined input describes 258 finite range records, comprising 36,672 closed pieces. The earlier periodic band certificates involve additional large historical compressed archives (`runs{5,7,9,11}-*.json.xz`, `interval7.json.xz` and `interval9.json.xz`); those are not part of the freshly mirrored join package. Their mathematical proof texts remain in the collection. The smaller asymmetric-reflection archive and relevant supporting scripts are included; no fresh replay of that archive is claimed. This package does not assert a fresh replay of those historical certificates. The existing [Lean declaration map](../../README.md#main-formal-statements) applies to Paper I, including the lower obstruction and previous half-line results; it does not verify the optimal-endpoint theorem or Theorems 1.2–1.3 in this draft.

## Attribution

Paper I is by Nick Etz and Jason Gray; its manuscript, author credits and release tags are unchanged. Levene's 2013 [questions](https://arxiv.org/abs/1302.4849v2) already include the relevant accumulation/closedness/interior problems. The November 2026 work [arXiv:2611.08419v1](https://arxiv.org/abs/2611.08419v1) gives a sufficiently high half-line. Zixuan He's December 13 deposits [Discrete and continuous regions of the Schur idempotent norm spectrum](https://doi.org/10.5281/zenodo.25148165) and [Two block masks already produce intervals of Schur idempotent norms](https://doi.org/10.5281/zenodo.25144627) are earlier located public answers to overlapping first-accumulation, closedness and sufficient-half-line questions; Paper I expressly acknowledges influence on its closedness presentation. This draft's change is the **optimal** starting endpoint and the exact second derivative/perfect kernel at every fixed finite girth, not mere existence of an interval or half-line. No first-discovery priority is claimed.
