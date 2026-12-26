# Verification boundaries

The original Markdown notes, two Python checkers, C++ checker and compressed trial data are transferred byte-for-byte. The pinned source also had eight direct proof dependencies already present in earlier public collections; these have been copied to preserve relative links. The Git blob identity and SHA-256 digest of each file were checked during publication. The mathematical arguments are research claims awaiting independent specialist review.

The source records these numerical runs:

- [ray-linear.py](ray-linear.py): with NumPy and python-flint, ball bounds for the weighted inverse at the geometric crossing. The source reports residual below 0.0000033, last-column error below 0.000089, central coefficient approximately 5.34449 and weighted off-center sum below 3.415. Only the proposed inverse uses floating point Fourier inversion; residual checks use balls and the note states separate analytic truncation bounds.
- [fork-boxes.py](fork-boxes.py), [C++ finite model](fork-boxes.cpp) and [compressed trials](fork-boxes.txt.xz): 1,047 leaves (629 unmarked tips, 305 one prescribed tip, 101 both and 12 allowing all choices), plus test of the comparison fork U. The reported largest measured price residual is below 2.46e-16, product residual below 5.40e-6 and smallest extra slack above 2.19e-6. The proof uses round-to-nearest, extended precision, no fast math or contraction, and separate bounds for the infinite price map and finite derivative evaluation. See the manuscript's numerical inequalities and platform requirements.

The full expensive numerical certificate was **not freshly rerun during this synchronization**. The earlier source-reported checks are not a new independent adjudication of the analytic proof; no Lean proof or full analytic audit is represented by this release.

## Replay commands

Run in this directory, with Python, NumPy, python-flint and x86-64 Linux with a C++17 compiler satisfying the original checker precision assertions.

```sh
sha256sum -c SHA256SUMS
python3 -B ray-linear.py
g++ -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off fork-boxes.cpp -o /tmp/fork-boxes.so
OPENBLAS_NUM_THREADS=1 python3 -B fork-boxes.py /tmp/fork-boxes.so
```

## December 26 continuation: Gram rigidity and periods

The two new notes and checker are byte-identical to the pinned originals. All direct relative-file links resolve using previously public exact dependency blobs, including the two additional local copies of balance.tex and sided-high.tex. This is a finite numerical replay and byte-identity verification; it is not an independent review of the infinite operator arguments or their analytic quadrature/error bounds. No full Lean proof is claimed. The new periodic checker uses widened binary64 intervals, not exact rational arithmetic. Build with the original flags and replay the completed periods:

```sh
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-periods.cpp -o /tmp/schur-periods
/tmp/schur-periods 2
/tmp/schur-periods 3
```

The source reports period two: 2,815 visited boxes, 2,570 networks, 3 local boxes, depth 36; period three: 86,913 visited boxes, 80,995 networks, 19 local boxes, depth 70. It reports all 15 local crossing checks at period four, not the completed outer coverage. The fresh replay below distinguishes these scopes.

**Fresh original checker replay, December 26 UTC.** Exact compiled source Git blob `f29b060289ce9e8d49cf71d4e92bb7b7aaae90fa`; C++17, -O3, -fno-fast-math, -ffp-contract=off. Both processes exited 0. All IEEE binary64 and interval assertions in the checked runs passed. The per-mask results reproduce the source table exactly.

| Period | Mask | Visited boxes | Networks | Local crossing boxes | Depth |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 600 | 511 | 1 | 35 |
| 2 | 2 | 475 | 408 | 1 | 31 |
| 2 | 3 | 1740 | 1651 | 1 | 36 |
| 3 | 1 | 12639 | 11591 | 4 | 56 |
| 3 | 2 | 10060 | 9206 | 4 | 60 |
| 3 | 3 | 20201 | 19261 | 2 | 67 |
| 3 | 4 | 5359 | 4753 | 4 | 57 |
| 3 | 5 | 7730 | 6762 | 2 | 61 |
| 3 | 6 | 5750 | 4995 | 2 | 62 |
| 3 | 7 | 25174 | 24427 | 1 | 70 |

No period-four search or derivative replay was attempted in this synchronization; its local crossing checks are source-reported only. No other older expensive replay was rerun. The fresh replay covers the checker under its stated interval and truncation hypotheses; no full analytic proof audit or Lean audit is claimed.

## Further December 26 continuation (19:09–20:36 UTC)

The sixteen later original notes/checkers/data are reproduced byte-for-byte, using same-identity local copies of three earlier dependencies for relative links and data loading. The previous period-four local-only boundary refers to the earlier edition. The expanded period-four theorem now reports 15 masks, 4,526,480 visited boxes, 4,351,274 networks, 65 terminal crossing boxes, maximum depth 91; this expensive replay is source-reported, not a fresh independent execution. The checker is unchanged.

The original `ray-cuts.py` was executed freshly: all nine exact integer trace/sturm trials passed. The compressed fork-cover manifest was also freshly decompressed and counted: 545 records, 286 consecutive indices 80–365. These are **only** a count and distinct-index check, not an independent verification of its partition against the lower-cylinder roots or of the real-variable assertions. The checker and data are supplied exactly for that purpose. The source reports completed coverage of 206+80 lower cylinders. The first 80 remain outside the supplied manifest. The numerical rigidity/admission scripts and full fork-cover real-variable tests were not rerun in this snapshot. No full independent analytic or Lean audit claimed.

Replay using the requirements and arithmetic assumptions in each original note:

```sh
python3 -B ray-cuts.py
python3 -B ray-tube.py
python3 -B ray-admit.py
python3 -B ray-small.py
OPENBLAS_NUM_THREADS=1 python3 -B fork-cover.py --start 80 --coverage-only
OPENBLAS_NUM_THREADS=1 python3 -B fork-cover.py --start 80
/tmp/schur-periods 4
```
