# Verification scope

- All 32 selected original files were fetched from the pinned Math snapshot and copied byte-for-byte into the public repository; their Git blob IDs and sizes were checked against the source tree. All ten PDFs had PDF headers. SHA-256 digests were computed on the exact payload bytes. The direct research-note citations resolve to the same Git blob as at the source snapshot.
- Fresh check during the public archival release: `python3 -B amenable-bottom-octagon.py` exited 0 and printed **Octagon upper bound and both lower minorants verified.** This checks rational inequalities, not the arguments deriving the return counts.
- The full `face-minimum.cpp | face-minimum.py` walk and Arb replay, `sided-high.cpp` and `sided-middle.py` binary64 certificates, and both subcubic rooted cone/data replays were **not** repeated for this release. The selected environment lacks python-flint; no new dependency install or expensive computation was started.
- The earlier exact-half-line and amenable-left independent replay does not certify these ten new notes. The source's stopping record reports successful original face-count/Arb, full-and-advanced subcubic, zero-atom, and finite octagon runs. It reports 383,417,428,449,497,529,399,330 accepted high-ray boxes and 279,287,310,318,332,358 accepted middle strips, with an interrupted independent repeat finishing the middle strips and first five high strips. Those are source-reported results, not fresh checks in this release. The separate experimental girth-eight surface search previously used an unsafe cutoff; its replacement was stopped without a completed result. No exclusion from that unfinished search is included here. No fresh LaTeX rebuild, complete proof audit or Lean formalization of this extension has been performed. The separate Paper I release is unchanged.

## Commands for a fuller numerical replay

Use the compiler and rounding assumptions stated in the individual notes. From this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B amenable-bottom-octagon.py
g++ -O3 -std=c++17 face-minimum.cpp -o /tmp/face-minimum
/tmp/face-minimum | python3 -B face-minimum.py
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off sided-high.cpp -o /tmp/high
/tmp/high
python3 sided-high.py
python3 sided-middle.py > /tmp/middle.cpp
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off /tmp/middle.cpp -o /tmp/middle
/tmp/middle
```

The face and sided Python scripts require python-flint; sided-high also uses NumPy/SciPy. For the subcubic extensions, copy the original [exact-half-line package](../exact-half-line/) to a separate working directory (its `interval3.py`, `interval7.py`, `greedy.py`, their imports and original certificate data are required), then place the `subcubic-low*` source/data artifacts from this directory alongside them. The original five directly reused inputs (`interval3.py`, `interval7.py`, `greedy.py`, `interval3.json.xz`, `interval3.json`) match the source snapshot. Run `python3 subcubic-low.py --full --advanced` and `python3 subcubic-low-ports.py` there. The second command checks the failed zero-atom comparison rather than proving further coverage.
