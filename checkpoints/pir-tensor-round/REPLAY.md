# Replaying this checkpoint

The files here stand alone. The tests use only Python's standard library and exact integer, bit-mask and rational arithmetic. The logs were obtained with Python 3.12.14. Use CPython with assertions enabled.

```bash
cd checkpoints/pir-tensor-round
bash replay.sh
```

The script compares the output of all thirteen Python files with the committed logs. It creates a temporary directory and deletes that directory on exit. The largest symbolic computation is the full local truth-function calculation in `pass_check.py`. No protocol generator enumerating asymptotic parameter sizes is bundled.

To repeat the two Lean checks use Lean 4.19.0 and a prepared Mathlib project at revision `c44e0c8ee63ca166450922a373c7409c5d26b00b`. From the checkpoint directory set `LAKE_BIN` to an absolute executable wrapper which changes directory to the prepared project and invokes Lake, preserving its arguments. The command below shows both the wrapper's contents and its use.

```bash
# /absolute/path/to/lake-in-project
#!/usr/bin/env bash
set -eu
cd /absolute/path/to/prepared-mathlib-project
exec lake "$@"
```
```bash
LAKE_BIN=/absolute/path/to/lake-in-project bash replay.sh
# Equivalently from inside the prepared project
lake env lean /absolute/path/to/pir-tensor-round/Jets.lean
lake env lean /absolute/path/to/pir-tensor-round/Balance.lean
```

No Lean build products or dependency trees are needed in this repository. The algebraic proofs other than the named Lean statements are paper proofs.

## What the checks actually cover

| File | Test and boundary |
|---|---|
| [Jets.lean](Jets.lean) | For arbitrary finite sets of positions and labels, the paired-position reservation, isolation and triviality of every dependence for the probe incidence matrix. The short proof in [JETS](JETS.md) identifies its entries with evaluations of products of linear forms. |
| [Balance.lean](Balance.lean) | Independence on consecutive layers over additive groups, the balanced case, the active-size arithmetic, finite-sequence accounting, a weighted inequality, a rational estimate for its factor and the auxiliary two-step numerical lemma of [ROW](ROW.md). The whole schedule, the quotient lift, protocol and bounds are not formalized. |
| [Jets.log](Jets.log), [Balance.log](Balance.log) | The `#print axioms` outputs use only `propext`, `Classical.choice` and `Quot.sound` or a subset. |
| [jet_check.py](jet_check.py) | Exact binary elimination on ordered pure and perturbed tensors around the threshold. Computes the AND functional when possible and checks every Boolean translate of the resulting row polynomial. Tests demonstrate why a lower bound for arbitrary prescribed values is insufficient for AND. |
| [sweep_check.py](sweep_check.py) | Expands both parts of 35 dyadic moves in the original basis, with 7,605 differences. Checks rational bounds for the separate slope and communication constants. |
| [balance_check.py](balance_check.py) | All arrangements with two or more active slots through ten total slots. Catches an overly strong rounding at four slots. Checks flat weights on sorted inputs and the two schedules via exact inequalities. The logs include finite normalized costs, which need not lie below their limiting coefficients. |
| [pass_check.py](pass_check.py) | Solves (1) directly on three and four ordered factors, introducing noncoordinate forms, occupied and zero-valued marks and tilted affine charts. Computes the full difference after lowering answer degree 6 to 4 as a Boolean multilinear polynomial in 30 or 38 formal bits. Checks both repeated names and input rows overlapping the answer set. |
| [end_check.py](end_check.py) | Two genuine odd-cycle lifts and one explicitly solved small $3\to2$ replacement. This is a finite demonstration, outside the conservative sufficient cutoffs. Symbolically checks the global identity on seven match bits and 28 abstract table bits. For the physical 128-record case, also tests four complete masks, all targets and unit databases, 65,536 coefficients, widths $(98,98,99,99)$ bits. No claim of savings at this size. |
| [lower_check.py](lower_check.py) | 2,916 sign-cube checks over $\mathbb F_3$, including the direct-column case and diagonal change. 960 native cubic probe tests over $\mathbb F_5$. A genuinely decodable binary example on which a naive formal-gradient argument fails. |
| [odd_check.py](odd_check.py) | Smith-module issue over $\mathbb Z/9$, CRT layers modulo 45, 2,408 digit-subtraction cases, failure of adding digits without handling carries, and degree computation over all $3^8$ trit inputs. |
| [binary_check.py](binary_check.py) | Exact binary Walsh spectra of a dense bipartite interaction and odd cycles. All parities and minimum radical defects for the three-block counterexample through group size three. |
| [`cluster_check.py`](cluster_check.py) | Rank-metric partition on a seven-edge path with a common rank-32 summand and a nonzero radical defect. Checks all radius and center-order choices, then one common space for eight residuals and projective alignment over $\mathbb F_4$. The path is a lemma test, without a privacy claim. |
| [`slice_check.py`](slice_check.py) | All 161,051 input tuples of a characteristic-eleven example, the two-variable gradient slice, and inversion of Frobenius on 14,400 pairs with nonzero denominator over $\mathbb F_{121}$. |
| [rational_check.py](rational_check.py) | Finite image and successful-fiber counts and a degree-five inseparability example. |
| [hasse_check.py](hasse_check.py) | Hasse extraction at orders two, five and four including twists on both sides. |
| [fiber_check.py](fiber_check.py) | An exceptional component with different values of a redundant output, the degree boundary over $\mathbb F_9$, and a prime-field example using multiplicative powers. The latter groups the nonzero masks by exact output multiplicity. |

Only the upper construction claims a positive protocol here. Calibration edges that illustrate the lower proofs have no implied private completion.
