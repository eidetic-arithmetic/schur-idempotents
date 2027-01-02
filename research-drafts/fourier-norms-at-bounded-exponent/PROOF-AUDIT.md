# Proof scope

Six Lean 4.19 and Mathlib modules cover spectral assembly, trace duality, coset overlap, quotient coefficients, phase defects, and orbit and order lemmas. The extraction argument, Cantor–Bendixson induction, and full spectrum theorem have written proofs. The general proof uses Sanders’s decomposition and restricted Burnside. The exact finite checker passed on the supplied examples.

The archive preserves historical material. No fresh Lean replay, independent peer review, or certification of the full manuscript is claimed.

The historical project pins Lean 4.19.0 and Mathlib v4.19.0. From `support/`, run `lake exe cache get` followed by `lake build`.

Run the Python scripts in `support/` with Python 3 and assertions enabled. Some checks require SymPy. They test finite examples or identities only.
