# Verification record

Release date: December 26, 2026 UTC. Source tree: `14d4cf83792073c86fa94f1c0b28b3d5bb182447`. The 60 original files are copied without changing their bytes. Original Git blob SHAs are recorded in SOURCE-BLOBS.tsv. SHA-256 checksums are in SHA256SUMS.

## Fresh finite checks

* The original unmodified `python3 fork-prices-tail.py` ran successfully with Python's exact Fraction arithmetic: **Diagonal dominance verified on 121 rational intervals covering [0, 71/100].**
* `fork-prices.py` and `fork-finite.py`, together with their compressed data files and `fork-finite-small.py`, are provided unchanged. The computational environment was read-only and did not contain python-flint or NetworkX; the complete fork certificates were not independently replayed here. NumPy and SciPy were available. Do not confuse inclusion of the source certificates with a fresh independent verification.
* `sided-rays.cpp` is the original interval-enclosure checker, included for reproducibility. It was not compiled/replayed in the read-only environment.
* Earlier supplemental `gates.py`, `gates.json.xz`, and `tilt.py` are supplied as published proof dependencies, not newly verified.
* Exact originals include the independently readable LaTeX and PDF files. No fresh LaTeX rebuild, full analytic audit, external priority determination, or Lean formalization of these research notes is claimed.

## Reproduction

Run the relevant Python 3 finite scripts with NumPy, SciPy, python-flint, and NetworkX as named by their source. For the rays checker the original compilation instructions are:

```sh
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off sided-rays.cpp -o rays
./rays
```

Use `sha256sum -c SHA256SUMS` in this package. These finite tests do not establish all analytic, arithmetic, or group-theoretic claims.

## Dependency and portability update — December 26, 2026

* `lambert.py` is restored exactly from the archival source snapshot, blob `6dc52726d16f1ce69c6dc81e139eef28e44c9630` (original checkpoint 2026-12-25 23:50:38 UTC). A fresh execution of the exact original helper passed: "Lambert crossing, price, Fourier coefficient and slope bounds passed."
* The independent source-side audit (`85c64b2255`, follow-up `7d0d450888`) reports that adding this unchanged helper permits the original `fork-prices.py` to replay all **610 cylinders**, with rounded enclosing bounds 1.275074125585776425770873 and 1.275074125585776425995616. The stated exclusion interval [1.27507412558577642580, 1.27507412558577642586] remains unchanged and concerns the derived spectrum D′, not exclusion of all points of D. This replay is source-audit evidence, not a new full execution in this release environment (python-flint unavailable).
* The same audit found a separate floating-proposal portability issue in `fork-finite.py`: on SkylakeX OpenBLAS 0.3.30, the fifth upper proposal overshoots by about 5.43e-27 and the exact checker rightly rejects it. With `OPENBLAS_CORETYPE=Haswell python3 fork-finite.py` (or Sandybridge), the unchanged source is reported to pass. Alternatively the proposal target alone can be reduced by 1e-26 on SkylakeX; the printed interval is unchanged. The independent 256-bit Arb checks report all ten strict endpoint inequalities passed. The certificate code, data, and bounds are preserved exactly. The audit used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0, NetworkX 3.5. No fresh full analytic or Lean audit is claimed.
