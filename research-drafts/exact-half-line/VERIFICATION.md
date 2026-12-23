# Reproducibility record (23 December 2026)

The first published snapshot `8d5dc711030c2f55a4bdf1a44ff604951852ffdc` was cloned from public GitHub into a fresh temporary workspace. All 136 original source files matched the manifest byte lengths and Git object identities independently. The exact `spectrum.py` and `fine_grid.py` checks completed successfully on Python 3.12.16. Their observed output was:

```
scales-a through fine ranges 45 gaps 51 401 endpoints 1.2747051236733342 1.2749376424161627
paving through paving-59 ranges 213 gaps 9 71 endpoints 1.27492558 1.2790085
Strict overlaps exceed 2e-13, 1.2e-5, 9e-8
All joins passed. 258 finite ranges, 36672 pieces.
Grid and weight relative errors below 2^-70
fine.dat.xz 5 299 401
scales-b.dat.xz 7 173 311
scales-a.dat.xz 33 51 185
Connected ranges 1.2747051236733342 1.2749376424161627
```

These reproduce endpoint joins, exact parsed binary64 adjacency and the fine-grid constant bounds. The compiled `spectrum.sh` replay under g++ 14.2.0 passed the two-spacing integer recursion (`intervals 280 longest 45 worst 8996568/10000000`). The larger continuous interior tests did not complete within the allocated 240-second replay. The invocation reached the compiled integer-recursion success line above and then terminated with timeout exit status 124; no failing mathematical test was reported before timeout, and no successful completion of the remaining C++ interval checks is claimed. Run the full script without this short time limit for that separate verification. This is computational evidence under the proof's assumptions, not independent verification of the analytic ingredients, previously archived large periodic bands, or the whole theorem in Lean.

At the second public snapshot `7f7ad66e9ef0e7f1dc568e75bfcc071b8180fb6b`, a fresh checkout matched all 220 source-manifest byte lengths and Git SHA-1 blobs; SHA-256 of each source object is recorded in `SHA256SUMS`. The local citation crosswalk resolves all 103 distinct Schur PDF targets detected recursively from the 104 TeX source files. `pdfinfo` reads the original four-page synthesis PDF successfully. To check these exact source files, run `sha256sum -c SHA256SUMS` from this folder.

The further public snapshot `b079dfafee21167ef52dce2f79fa37d9432c79ed` includes eight additional historical support files (including the asymmetric-reflection data). A fresh public checkout verified all 228 source-object SHA-1 values and sizes and generated the complete SHA-256 source manifest. The large historical compressed input archives named in README remain outside this package; the fresh compiled replay concerns the new joins rather than the entire historical proof chain.
