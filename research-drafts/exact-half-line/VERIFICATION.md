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

These reproduce endpoint joins, exact parsed binary64 adjacency and the fine-grid constant bounds. A separate compiled `spectrum.sh` replay has been started under g++ 14.2.0; no completion claim is made here. This is computational evidence under the proof's assumptions, not independent verification of the analytic ingredients, previously archived large periodic bands, or the whole theorem in Lean.
