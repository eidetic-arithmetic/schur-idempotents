# Verification record — December 26, 2026 UTC

The original source and PDF blobs are copied without editing from Math revision `5d4b23dea4b188169d942820a78c306b69c1e422`; all transferred files have their Git blob IDs and byte lengths in SOURCE-BLOBS.tsv. The directory checksum manifest covers the original and supplemental files (excluding the manifest itself).

## Fresh finite certificate checks

1. Ran original `python3 -B sided-girth.py` using Python 3.12.16; exit 0. The six integer floors (millionths) for degree pairs (3,3), (3,4), (3,5), (4,4), (5,5), and (6,6) were 1517047, 1569141, 1621656, 1726803, 1809961, and 2011444. Each exceeds the required threshold in the source checker. These are the finite lower bounds in the written high-girth proof.
2. The exact original `sided-fans.py` requires python-flint, which was unavailable in the fresh environment. A separate [rational replay](verify-fans-rational.py) replaces Arb cosine enclosures by exact Machin-formula and alternating-series bounds for pi and cosine, uses Python integer matrices instead of FLINT, and preserves the source's trial amplitudes and SVD-rounding verification. NumPy 2.3.5 was used only to propose integer certificates; matrix products and residual/cost tests used exact integers and rational arithmetic. All checks passed, incl. four cell sizes, 128 frequency points per cell, and the final rational recursion check. The intervals in millionths were:

| Vertices per cell | Lower floor | Upper ceiling |
| --- | ---: | ---: |
| 2 | 1342609 | 1343444 |
| 4 | 1371199 | 1372052 |
| 7 | 1374503 | 1375360 |
| 33 | 1397635 | 1398572 |

Run `python3 -B sided-girth.py` and `OPENBLAS_NUM_THREADS=1 python3 -B verify-fans-rational.py`. The supplied original fan checker can also be run with NumPy and python-flint.

## Limitations

These computations test the finite inequalities used by the respective proofs. No other full analysis proof, infinite graph or group construction, full Lean audit, or fresh PDF compilation is certified here. The central-quotient results rely on the written small-cancellation and signed-walk arguments. The conditional reduction for the exact rank-three row-two conclusion remains conditional. No claim of novelty priority over all earlier literature is made.
