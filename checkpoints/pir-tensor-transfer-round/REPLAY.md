# Replay and verification boundaries

From this directory run

~~~bash
bash replay.sh
~~~

No network, prior checkpoints or optional packages are required for the finite tests. The harness disables bytecode writes, fixes the hash seed, enables Python assertions and compares fresh stdout with the committed logs. It was tested on CPython 3.12.14. For the five optional local Lean checks, use a prepared Mathlib checkout with Lean 4.19.0 and Mathlib `c44e0c8ee63ca166450922a373c7409c5d26b00b`:

~~~bash
LEAN_PROJECT=/path/to/mathlib LAKE=lake bash replay.sh
~~~

`LAKE` names a Lake executable accessible from the Mathlib project directory. Elaborator output (including universe names and line wrapping) may vary if the version is changed. To check a theorem independently, run `lake env lean /absolute/path/to/Align.lean` from that checkout, and similarly for the other files. No library or compiled object is vendored here.

## What the checks do

| Arguments | Executable evidence |
|---|---|
| [Design obstruction](FIBRES.md), [low-degree shifts](LIFT.md) | [cell derivatives](fibres_check.py) with [output](fibres.log), [shift lifts](lift_check.py) with [output](lift.log), and [Partition](Partition.lean) with [axioms](partition-lean.log) |
| [Simultaneous alignment](BOTH.md), [private probes](DENSE.md) and [sharp image bound](ALIGN-LIMIT.md) | [banks](banks_check.py) with [output](banks.log), [all arrays of the two-by-two mask](alignment_check.py) with [output](alignment.log) |
| [Rectangular series](RECTANGLE.md) and [mixed shift span](MIXED-PADS.md) | [rectangles](rectangle_check.py) with [output](rectangle.log), [mixed pads](mixed_pads_check.py) with [output](mixed-pads.log) |
| [Prefix trees](FOREST.md) and [frontier](PAD-FRONTIER.md) | [forest](forest_check.py), [prefix](prefix_check.py), [pads](pad_check.py) and [cylinders](cylinder_check.py) with [forest](forest.log), [prefix](prefix.log), [pad](pads.log) and [cylinder](cylinder.log) logs |
| [One-bit translations](BALANCED.md), [several moduli](MIXED.md), [noncommuting products](MOVES.md) | [alignment count](pairing_check.py), [half-cubes](halfcube_check.py), [units](unit_check.py) with [first](pairing.log), [second](halfcube.log) and [third](units.log) logs |
| [Boolean designs](COVERS.md), [crossing](CROSSING.md), [minors](MINORS.md), [charts](CHARTS.md), [stars](STARS.md), [orbits](ORBIT.md) and [multiplicity](FLAT.md) | [design](design_check.py), [minors](minors_check.py), [carry](carry.py), [star](star_check.py), [orbit](orbit_check.py), [flat](flat_check.py) with [design](design.log), [minors](minors.log), [carry](carry.log), [star](star.log), [orbit](orbit.log), [flat](flat.log) logs |

[Align](Align.lean) verifies the finite reindexing and sum-of-squares inequality, [HalfCube](HalfCube.lean) the cube parity cancellation and group equalities, [Carry](Carry.lean) the local carry counts and cyclic product bound, and [Forest](Forest.lean) orientation, permutations, telescoping, second differences and cancellation. See the logs for [Align](align-lean.log), [HalfCube](halfcube-lean.log), [Carry](carry-lean.log) and [Forest](forest-lean.log). In addition, [Partition](Partition.lean) proves the entire finite existence and counting inequality for the literal design identity using a recursive test, including the two different coefficient functions, all masks and the dictionary costs. The scripts do not formalize the entropy bounds, asymptotic estimates, recursive upper bounds or theorems cited from the literature. The general results are mathematical proofs in the linked notes. A finite check tests indexing, coefficients or the scope of a putative argument. It does not certify an asymptotic claim.

## Independent modulation check

The later [spectral test](MODULATE.md) has an independent script. Run `node modulate.mjs | diff -u modulate.log -` with Node available. The original finite check ran the same ECMAScript functions in V8 with output captured in memory. This check is outside the Python and Lean harness.

## Formal split and repeated labels

Run `node formal.mjs | diff -u formal.log -`. The archived [script](formal.mjs) ran in the ECMAScript V8 environment with the [recorded output](formal.log). On $\mathbb F_{64}$ with $x^6+x+1$ it expands $(Y+Z)^{63}$ at $Z=Y+t$ in two ways, putting terms with at most two exponent digits in $Z$ on the first side. This gives caps 2 and 3, attaining equality in [the digit bound](FORMAL-SPLIT.md) (4) for $S=1$. It checks all 4,096 pairs and separately all 4,096 label and split choices, including 3,906 formal choices that are not physical masks. It also checks a nondiagonal basis change over the extension, all its translation entries, and the power ranks on two small examples. The [repeated-label graph](REPETITION.md) test checks local two-wise independence and the affine projection on the three-dimensional flat for $k=2$. The threshold arithmetic checks a few boundary constants at $k=12$. The general inequalities use proofs on paper, including the covariance and graph descent.
