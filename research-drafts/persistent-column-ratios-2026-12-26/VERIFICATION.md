# Verification and replay scope

The two original Markdown notes and two checker files were archived as exact Git blobs. The five directly cited TeX dependencies are already public in the preceding dated collections, match their Math snapshot Git blobs, and are copied here to preserve original relative citations. SHA-256 digests below refer to exact archival bytes.

- `green_pair.py` tests the finite weighted matrix inequality by checking positive normalized smallest eigenvalues on 960 seeded random Markov matrices. This is a floating-point diagnostic, not a certificate of the general inequality. It was not freshly executed in this archival release.
- `two-prices.md` reports the original C++ interval certificate completed 11,218 final rectangles across 128 closed ratio strips covering [0.768,0.96], with each lower-bound test greater than 10^-4 before the 10^-6 quadrature allowance. The source gives directed padding, monotonicity and sector/quadrature error bounds. The full interval computation was not repeated here. The check applies under the stated binary64 assumptions and to the two-price comparison derived in the note, not to every possible row-two profile.
- No independent analytic proof audit, Lean kernel check, full numerical replay or new theorem discovery was performed in this archival maintenance run. Earlier checks do not certify this new result.

For replay from this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B green_pair.py
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off two-prices.cpp -o /tmp/two-prices
/tmp/two-prices
```

The Python diagnostic requires NumPy. The C++ interval check requires an IEEE 754 binary64 round-to-nearest environment, no fast math or floating-point contraction. See the proof's numerical bounds and source header. This release includes no speculative handoff, private research notes unrelated to the stated proof, or unfinished searches.
