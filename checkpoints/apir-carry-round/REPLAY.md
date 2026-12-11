# Replaying this checkpoint

Run from this checkpoint directory. Python 3.12 was used. The first five commands need only the standard library. The static two-role calibration uses SymPy 1.14.0. Optional integral nullspace regeneration and Hermite lattice computations use python-flint 0.9.0.

~~~sh
python3 -B digits/check.py
python3 -B actual/check.py
python3 -B spectral/check.py
python3 -B mixed-phase/check.py
python3 -B actual/color_repair.py
python3 -B positive/check.py
~~~

To reproduce both exact ranks and the lattice-index checks in `actual/exact.log`, copy `actual` to a scratch directory and run the following. The `--regenerate` option overwrites the witness in *that copy* using exact integer nullspace computations. The routine verifier above just reads the witness and checks every row.

~~~sh
scratch=$(mktemp -d)
cp -R actual "$scratch/"
python3 -B "$scratch/actual/check.py" --regenerate --hnf
sha256sum "$scratch/actual/witness.json"
~~~

The recorded witness SHA-256 is `dc3a38f3c7567ed6351849d96089fb07553d0a46da85cf17ddecc3b69e63ecdb`. On the original machine, the interpreter containing FLINT is `/workspace/pir-dec03/rank-tools-v11/bin/python`. The integer null vector is valid independently of FLINT or of the choice of nullspace basis.

~~~sh
./formal/verify.sh
~~~

The script uses the existing Lean 4.19.0 Mathlib environment. Set `LAKE_WRAPPER` to the corresponding Lake wrapper on another machine; equivalently run `lake env lean` on each of `TwoPhase.lean` and `TwoDiagonals.lean` from that Mathlib project. The log records the compiler version, exit status and axiom audits. The first file formalizes the tensor contrast on the Boolean cube. The second formalizes the field identity supporting the two-diagonal rank argument. Fourier extraction, the graph/density and communication bounds, uniform construction and the all-parameter extensions of the examples are mathematical proofs in the linked notes.

`digits/exact.log` enumerates **all** physical roots in a four-record fixture. `actual/exact.log` constructs a **particular** obstructing physical edge of a different four-block design, and checks its **entire** prescribed menu at all physical cuts. `positive/exact.log` tests two physical roots of an overlapping cover and all its targets and columns, distinct from the proof for every root. `mixed-phase/exact.log` checks the matrix identity with asymmetric non-circulant matrices, including irregular nonzero diagonal supports, the restricted-row rank argument and target-dependent channel choices on all 32,768 edges of a calibration graph. None of these finite tests is an execution of the full asymptotic circuit generator.
