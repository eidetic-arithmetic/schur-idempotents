# Proof audit: Row degree and the set of norms of idempotent Schur multipliers

Numbers refer to the compiled paper. Lean names are in the namespace `SchurIdempotents`.

- **[L]** Checked in [Lean](../../Lean/) (Lean 4.36.0, Mathlib v4.36.0), with dependencies only on `propext`, `Classical.choice`, and `Quot.sound`.
- **[C]** Cited from the literature, not proved here.
- **[W]** Written proof in the paper only.
- **[N]** Numerical observation, described as such in the paper and not used in any proof.

## Claims

| Claim | Status | Lean |
| --- | --- | --- |
| Theorem A | [L] | `main_half_line`, `main_half_line_subset`, `main_blocky` |
| Theorem B | [L] | `main_row_degree`, `main_col_degree`, `main_degree_sharp` |
| Theorem C | [L] | `main_structure`, `main_least_accumulation`, `main_order_type`, `main_count` |
| Theorem D | [L] | `main_sigma`, `main_finite_accPt`, `main_accPt_below`, `main_no_interval` |
| Theorem E | [L] | `main_closed`, `main_witness`, `main_closed_row`, `main_closed_blocky` |
| Lemma 3.1 | [L] | `crectBound_iff`, `RectBound.of_components`, `RectBound.transpose`, `RectBound.of_vectors`, `RectBound.reindex`, `crnorm_eq_rnorm`, `mem_leveneSet_iff` |
| Lemmas 3.2, 3.3 | [L] | `rowSparse_bound`; `opBound_of_rowSum`, `certified_sound` |
| Lemma 4.1, Proposition 4.2, Theorem 4.3 | [L] | `light_row`; `exists_witness`; `normSetOf_isClosed` |
| Lemma 5.1 | [L] | `liftMask_row`, `liftMask_col`, `pred_unique` |
| Proposition 5.3 | [L] | `tree_bound`, `small_bound` |
| Lemma 5.4 | [L] | `factor32`, `factor33`, `factor34`, `factor36`, `factor_three`, `factor_four`, `factor_two` |
| Lemma 5.6, Proposition 5.7 | [L] | `sign_test`; `bulk_bound`, `bulk_quad` |
| Lemma 5.8 | [L] | `low32`, `low33`, `low34`, `low36` |
| Theorem 6.1, Proposition 6.3 | [L] | `interpolation_class`; `interval_three`, `interval_to_sqrt` |
| Proposition 6.4, Lemmas 6.5, 6.6 | [L] | `interval_two`; `factor_col_two`; `bulk_two` |
| Proposition 6.7, Lemma 6.2, Proposition 6.8 | [L] | `main_interval`; `RowSparse.isBlockySum`; `main_finite_lt` |
| Lemmas 7.1, 7.2 | [L] | `rnorm_fiveStar`; `split_certified`, `star_certified` |
| Lemma 8.1 | [L] | `rnorm_cycle`, `kappa_even_strictMono`, `kappa_even_upper`, `kappa_even_lt`, `kappa_even_ge`, `kappa_odd_bounds`, `pathF_lower`, `pathF_lower_quad`, `rnorm_lineMask` |
| Lemmas 8.2, 8.3, Theorem 8.4 | [L] | `pend_lower`, `sigma_gt`, `sigma_le`; `inner_nbr`; `Mid.path_case`, `Mid.cycle_case` |
| Lemma 8.5 | [L] | `thin_lower`, `thin_upper`, `near_limits` |
| Proposition A.1 | [L] | `uniform_row_degree` |
| The idempotent Schur multipliers are the masks | [L] | `idempotent_iff_mask` |
| 𝒩 is the same for countable and for arbitrary index sets | [L] | `natNormSet_eq`, `leveneSet_eq` |
| An accumulation point below σ is the norm of a one-sided infinite graph (Section 9) | [L] | `main_accPt_below` |
| Remark 5.5, how the tables were found, and the closed-form bounds near 1.466 | [N] | |
| Numerical value σ = 1.27470…, and the norm of Y₁₂ (Section 8.2) | [N] | |
| Remark 8.6, σ as the least accumulation point of the set of accumulation points | [N] | |
| The intervals for (a, 2) appear to overlap from a = 18 (Section 6.2) | [N] | |
| Experiments with two kinds of columns (Section 9) | [N] | |
| Exact norm of the mask F_k in Appendix A | [C] | Levene |
| The spectral radius of Y_∞ is √(2+√5) (related work; not used in any proof) | [W] | |
| Results described under related work | [C] | |

## Differences in form

- Lemma 5.1 constructs the graphs as in the paper, and states high girth in the form in which it is used. Propositions 5.3 and 5.7, Lemma 6.6 and Theorem 6.1 are stated for these graphs.
- Lemma 5.6 is not a separate declaration. Its content is `sign_test` together with its use in `bulk_bound`.
- In the count of Theorem C(iii), Lean allows cycles with up to 2L + 1 vertices in place of exactly 2L.
- Lemma 8.5 is stated as closeness of the norms of all sufficiently long components to a finite set of limits. Two consecutive layers of the path are deleted at a time, and the limit for cycles is identified as the norm of the infinite path.

## Certificates

[certificates.json](anc/certificates.json) contains the integer tables. [check_certificates.py](anc/check_certificates.py) checks them independently of Lean, in exact arithmetic, with the Python standard library. The Lean kernel checks the same data.
