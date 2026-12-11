# Reproduction and independent checks

Start with `RESULT.md`. `global/RESULT.md` contains the growing-rectangle lower bound and the general floor-of-dual protocol. `construction/RESULT.md` contains the block protocol with logarithmic download width O(n/a). `finite/RESULT.md` explains the independent finite Boolean and linear lower certificates. Everything needed for the standalone replay, including the original eight-address seed and edge definitions, is in this directory.

Run from the unpacked directory:

```sh
python3 -B replay.py
```

The replay uses Python 3.10+ standard-library integer arithmetic, fractions, and the bundled gzip RUP certificate. It makes a temporary copy for scripts that regenerate their small local JSON. `REPLAY.log` is the captured stdout. `global/anchored.py` alone reconstructs every vertex, seed pair, target, integer routing and role reversal in the 98-site enlargement. `global/full.py` tests the entire three- and four-bit singleton graphs, including full multiplicities and one-site privacy distributions. The supplementary score and affine-lookup results each state their row-space assumptions.

The optional two Lean files use `Std` and `bv_decide` with Lean 4.19.0. With the existing toolchain:

```sh
/workspace/pir-dec03/pir-mathlib/lakew env lean "$PWD/finite/NoWidthOne.lean"
/workspace/pir-dec03/pir-mathlib/lakew env lean "$PWD/finite/ProjectiveSupport.lean"
```

The bit-vector input builders and a separate exact proof checker are included in `finite/`. `finite/BUILD.log` contains the actual tool version, commands, return codes and axiom reports. The infinite-family proofs, matroid argument, characteristics and uniform generation accounting are mathematical proofs in the reports, not formally verified end to end. No private token, research dependency tree, external link required to run the checks, or Git metadata is included.
