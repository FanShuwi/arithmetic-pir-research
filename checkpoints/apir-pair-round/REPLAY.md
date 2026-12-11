# Reproduce the independent-pair checkpoint

From this directory, run the ten exact Python checks. The runner compares stdout byte-for-byte against the committed logs. It needs only Python 3's standard library. The optional eleventh check uses python-flint, imports the archived code from the sibling apir-carry-round/actual directory, and rederives the minimum integer scale 6 on the 256-column restriction.

```sh
python3 -B replay.py
python3 -B replay.py --flint-python /workspace/pir-dec03/rank-tools-v11/bin/python
```

The first set includes all joint slots for the small matrix query, exact named endpoint marginals, signed integer contractions, the independent-intersection example, the exterior torsion test, real and nonuniform support examples, alternating cycles, and the additional dense and sparse comparison tests. The displayed degrees and constants in the growth theorems use the proofs in the linked reports. The samples do not establish an asymptotic bound.

With Lean 4.19.0 and Mathlib c44e0c8ee63ca166450922a373c7409c5d26b00b, run the command below. Supply a local Lake wrapper which executes its arguments inside the configured Mathlib project; alternatively run `lake env lean /absolute/path/to/file.lean` for each of the five files. The complete rerun is recorded in [lean-audit.log](lean-audit.log); each compilation prints its actual axioms and exit status. [exact-replay.log](exact-replay.log) records the file comparisons.

```sh
python3 -B replay.py --only-lean --lake-wrapper /workspace/pir-dec03/pir-mathlib/lakew
```

| File | What the code checks |
|---|---|
| [Tagged.lean](lift/Tagged.lean) | Splitting the signed difference on one bit over a ring under the stationary/zero-gate hypotheses |
| [TensorGlue.lean](tensor/TensorGlue.lean) | Expansion into mixed tensor terms, simultaneous membership modulo a submodule, and two contractions of an invisible rank-one input |
| [Cycle.lean](operator/Cycle.lean) | The cancellation contradiction on an alternating cycle |
| [Flat.lean](adaptive/Flat.lean) | Combining local rows with a public basis spanning the indicator of a flat to extend its target unit to all columns |
| [ForcedCut.lean](bundles/ForcedCut.lean) | The wrap test and a uniquely forced cut |

The integral quotient identification, prime-branch sampling proof, the circuit and communication counts, and the growing information-theoretic obstructions are paper proofs. Work's original 4,096-column HNF witness and its nine-offset, three-case repair were not rerun here. The distinct four-block and 4,096-cell checks in this checkpoint have their own narrower claims.

The primary construction is in [LIFT.md](lift/LIFT.md). The support restriction permitting arbitrary answers is in [RECTANGLE.md](operator/RECTANGLE.md). For full coupled translations see [RADON.md](operator/RADON.md). [Tensor criteria](tensor/RESULT.md), [sparse comparisons](adaptive/RESULT.md), [dense comparisons](adaptive/DENSE.md), [fixed child contractions](bundles/RESULT.md) and [entropy of moving operator rows](local-update/ENTROPY.md) state the hypotheses of the additional obstructions separately.
