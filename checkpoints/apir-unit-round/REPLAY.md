# Verification

Run from this checkpoint directory with Python 3. The scripts use only the standard library. Each line below was run against its saved output; all five comparisons exited zero.

```bash
set -o pipefail
python3 -B cover/check.py     | diff -u cover/exact.log -
python3 -B support/check.py   | diff -u support/exact.log -
python3 -B pencils/check.py   | diff -u pencils/exact.log -
python3 -B transport/check.py | diff -u transport/exact.log -
python3 -B rank/vector.py     | diff -u rank/vector.log -
```

* **Integer recovery.** Three four-label-bit fixtures check 73,728 integer column coefficients. All endpoint parity classes are tested at lifts that exercise dyadic wraparound. One fixture has a leftover slice and a mixed name, one has subsets tied at half weight, and one has four disjoint blocks. The tested replies depend only on these parity classes. The fixtures do not generate a large ternary compiler or establish its growing name bounds.
* **Underlying support.** Four target directions, all 64 sites of a small dyadic graph, 256 admissible cuts, and 3,840 complete packed decodes on binary, ternary and five-symbol alphabets. The check includes both whole marginals. The five-symbol case tests the set-theoretic coding comparison.
* **Matrix functions.** A mixed-wrap quadratic-moment star attains degree-two binary rank 11, while a genuine zero star gives an odd-cleared Cauchy matrix of rational rank 16 and binary rank 1. The variable even-denominator fixture checks all 16,384 entries of the binary identity on its chosen center. Its other center and 490 signed integer quotients test the boundaries of this obstruction.
* **Two effective views.** The genuine 32,768-site example verifies common-quotient lifts and true integer scales, including edges on which the attainable scale ideal is 3Z. This is an eight-target example.
* **Joint group buckets.** The two-register fixture evaluates all 32,768 columns and checks an integer null vector with target entry one in both complete joint histograms.

The small hierarchies in these tests are specified explicitly. They use true edges of their stated moment dictionaries. The cross-scale assertions for the original growing dictionary follow from the proofs and the bounds in the earlier native ternary checkpoint.

**Lean.** The verified toolchain was Lean 4.19.0, commit `6caaee842e94`, with Mathlib `c44e0c8ee63ca166450922a373c7409c5d26b00b`. In a Lake project with these dependencies, run

```bash
lake env lean /absolute/path/to/cover/Disjoint.lean
```

The existing project's `lakew env lean` was used for the saved [version, exit status and axiom report](cover/lean.log). The two audited theorems are the integer zeta/sign/zeta entry formula and the integer inverse column selecting only the top coefficient on an arbitrary finite down-set. No additional axioms beyond `propext`, `Classical.choice` and `Quot.sound` appear in the Lean output. The use of these identities in the protocol, extraction of the growing cover, privacy, uniformity and all obstruction theorems are paper proofs. The finite replays are independent checks of the indicated cases.
