# Reproducing the histogram degree audit

From the repository root, with Python 3 and SymPy 1.14.0, run

```sh
python3 -B checkpoints/apir-growth-audit/replay.py
```

The driver uses the existing sibling characteristic-three checkpoint for the original finite row constructions. It checks fresh output against the committed logs. Some lattice witnesses depend on the Smith basis chosen by SymPy; the checker verifies the transformation and the witness products algebraically before printing them. The complete run on the archive is recorded in [REPLAY.log](REPLAY.log).

| Evidence | What is checked |
|---|---|
| [Residue paths](core/verify_paths.log) and [integer degree](symmetry/exact.log) | Two independently computed collisions at moduli 4 and 5 on the same original six-bit honest edge. Exact rational ranks and integer Hermite membership determine its degree. |
| [Coefficient transport](symmetry/exact.log) and [a changed projection](core/projection.log) | The original lowering algebra in the eight-position example. Changing only the legal projection can spoil histogram symmetry on an honest seed. |
| [Integer torsion](actual/native_torsion.log) | Native local rows on two actual seeds. Integer and modular coefficient vectors and prime-power annihilators are multiplied back into the matrices. |
| [Short witnesses](paths/exact.log) and [true mask reconstruction](freedom/exact.log) | Selecting a basis of actual off-target columns and realizing simultaneous lookup values with the target seed bit specified. |
| [Averaging on true projected tables](growthrank/averaging.log) | Checks the use of a common table and reindexing right-hand coefficients in the target-degree identity. |

The growing obstruction is proved in [the multistage note](symmetry/RESULT.md). The [exception bound](core/ROBUST.md) applies to arbitrary auxiliary choices under its explicit small-exception hypothesis. Neither is inferred from the size of a finite example. No full growing circuit was enumerated. The constructive algorithms in the notes give ways of verifying a path or checking an integral row lattice at a specified edge. The pre-existing Lean proofs cover local lowering identities in the sibling checkpoint. There is no new Lean proof in this round.
