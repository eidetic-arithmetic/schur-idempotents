# An amenable left interval at the balanced cubic tree

**Research draft, December 24, 2026.** This is a new research note, not a replacement for Paper I or the [exact Schur half-line](../exact-half-line/). The original manuscript and selected supporting mathematical notes are preserved byte-for-byte at Math source revision `14898912f73d65f1d3d8822b32079f9a0e273068`.

[Manuscript (PDF)](amenable-left.pdf) · [TeX](amenable-left.tex) · [Source blobs](SOURCE-BLOBS.tsv) · [SHA-256 checksums](SHA256SUMS) · [Local citation guide](CITATIONS.md) · [Verification record](VERIFICATION.md)

## Claimed advance and boundary

Theorem 1.1 proposes that, for every sufficiently large integer girth bound $g$, every value in the punctured left interval $[T-2^{-g},T)$, for the **balanced** cubic tree value $T=1.33800991813542141722\ldots$, is an actual indicator translation Schur norm on a countable virtually solvable group. Six shifts suffice; the simple bipartite cubic incidence graph has girth at least $g$, and the group has a normal subgroup of finite index with derived length at most four. The construction is also a limit of finite marked groups with the same lower girth bound. It does not assert that all finite approximants are solvable of derived length four.

The crucial distinction from the preceding [finite-group closure theorem](axis.pdf) is actual amenable realization, rather than just membership in a closure. Fixing one moving word before choosing a finite factor provides a uniform central-quotient correction interval (Lemma 2.1); another family of long relations preserving the solvable factor supplies the first approximation (Lemma 3.1), and the diagonal adjustment in Section 4 reaches the exact target. The missing endpoint is necessary within the bipartite construction. The actual amenable endpoint and an actual amenable right neighborhood remain open. The balanced cubic tree value is distinct from the ordinary incidence norm of the infinite cubic tree in [universal.pdf](universal.pdf).

## Supporting manuscripts

| File | Role |
| --- | --- |
| [Axis](axis.pdf) · [TeX](axis.tex) | Two-sided neighborhood in the closure of finite-group indicator norms; absolute relation increment bound and finite approximability |
| [Filling](filling.pdf) · [TeX](filling.tex) | Positive-width left interval in the finite-group closure; long-relator diagrams and weights |
| [Fourth](fourth.pdf) · [TeX](fourth.tex) | Solvable honeycomb path extension, central interpolation, finite approximations and digit check |
| [Tuning](tuning.pdf) · [TeX](tuning.tex) | Subgroup-mass interpolation from independent displacements |
| [Universal](universal.pdf) · [TeX](universal.tex) | Balanced graph formula invoked in the new draft |

All five directly cited TeX sources match their individually pinned citations. Selected second-level notes and related finite-check inputs are supplied to provide the proof context. The package does not mirror every transitive reference in the broader research bibliography. Original source hyperlinks have not been modified; use the local citation guide.

## Verification scope

This is a written research argument awaiting independent adversarial review, not a claim of a full Lean proof. We independently reproduced the 20-place balanced-tree numerical bracket using exact rational walk counts and the same finite sum as [fourth.py](fourth.py). This checks the numerical constant, not the infinite small-cancellation construction or the central-quotient argument. See [VERIFICATION.md](VERIFICATION.md). No first-discovery priority determination has been made.
