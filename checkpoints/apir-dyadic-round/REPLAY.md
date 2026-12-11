# Replay

From the root of the private archive, run

```sh
python3 -B checkpoints/apir-dyadic-round/replay.py
```

The six checks use the Python standard library. The runner compares each entire stdout with its committed receipt and exits on any difference. [Replay receipt](REPLAY.log).

| Check | What is verified |
|---|---|
| [Transport](symmetry/check.py) | 16 and 4,096 integer unit identities with both roles on quotient coordinates lifted to moment queries. |
| [Coverage](symmetry/density.py) | The width-one equality case, all four targets and all 4,096 honest addresses per target, including the mixed moment. |
| [Cyclic descent](scores/cyclic_check.py) | Three reference-subtraction/halving steps on 32,768 actual calibration columns and a signed four-record witness checked directly in the original two 32-bucket vectors. |
| [Weighted score](scores/check.py) | One true supported edge, 16 signed records, 56 zero sums, target coefficient one. |
| [Arithmetic gluing](scales/check.py) | Three mixed-exponent quotient checks and both roles on the complete one-label-bit graph; the same two offsets give gcd one on all 32 edges. |
| [Odd-primary spectrum](spectral/check.py) | An explicitly generated set of 96 offsets, all 4,096 translations for the gcd test, six exact interpolation ranks over three odd primes, and the parity-subgroup counterexample. |

The finite direction dictionaries verify the stated algebraic cases. The bound for the archived growing dictionary follows from the proven uniform theorems, not an enumeration of its protocol. No Lean build or end-to-end AIS circuit compilation was performed for this round.
