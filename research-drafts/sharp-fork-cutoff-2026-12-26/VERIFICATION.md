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
