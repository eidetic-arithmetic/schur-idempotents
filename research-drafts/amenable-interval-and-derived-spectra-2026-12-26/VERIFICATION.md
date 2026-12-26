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
