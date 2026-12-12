# Replaying this checkpoint

Run from `checkpoints/pir-shared-stage-round`. All checks are local. The checked-in logs came from CPython 3.12.14, g++ 14.2.0 with C++17, and Lean 4.19.0 with Mathlib at `c44e0c8ee63ca166450922a373c7409c5d26b00b`. No solver, package install, external data or network is needed for the first two commands.

```sh
./replay.sh check
./replay.sh discover
# Optional, in an already prepared Mathlib environment
LEAN_PROJECT=/path/to/project ./replay.sh lean
# Set LAKE=/absolute/path/to/lake-or-wrapper if needed.
```

Each command compares against its own expected output, [exact.log](exact.log), [discovery.log](discovery.log) or [lean.log](lean.log). Scratch outputs go to a fresh temporary directory. Keep Python assertions and C++ assertions enabled.

## Exact local certificates

The assumptions about the three local identities in [PACKETS](PACKETS.md) can be checked directly from the text files. Each is an ordinary list of unsigned integers. [local/verify.py](local/verify.py) performs Boolean-ring expansion with all independent row shifts. [local/truth.cpp](local/truth.cpp) instead computes the truth table by a subset transform, then checks all row toggles for all inputs. The 28-bit table uses 32 MiB of packed bits. The finite certificates and the exact algebraic checker are sufficient for those three finite lemmas. The asymptotic statement additionally uses the induction and dimension estimates in the proof.

The optional discovery step regenerates all three text files byte for byte. [local/findsmall.py](local/findsmall.py) solves the first system by column elimination. [local/discover.cpp](local/discover.cpp) uses sparse row elimination for the other two. Here is the searched space, to distinguish existence from any assertion of minimality.

* Try the required lead and lower terms using every coordinate somewhere, each row present, with point degree strictly below $b-q$. Limit total degree to $d+b+1$ for the two-row cases and $d+b+2$ for the three-row case. The three-row generator also permits the last row mask to be empty in some candidates.
* Form orbit sums under the odd-order rotations specified in [PACKETS](PACKETS.md). Each equation says one coefficient of one row difference is zero. For the larger cases, represent the $\mu$ rotations in the constraints by their minimum word. In an orbit sum every member gives the same orbit of outputs, with odd stabilizer. For the three-row search, row symmetry also permits just the first derivative equation family.
* Include the leading column with weight one, and solve the remaining sparse system. Discovery is optional. The two independent checks use every derivative and no assumption about the search space. These calculations prove neither impossibility at a smaller width nor optimality of a schedule.

## Composition and scope of the checks

* [fibers.py](fibers.py) constructs the quotient identity for three rows with simple empty-donor splits. The two small cases cover all ordered test inputs and all point monomials up to the specified degree, 308,792 and 4,036,424 scalar conditions. It checks the marked minor, the unmarked annihilators and the dimension inequalities. It does not try to test the asymptotic geometric-weight proof by sampling.
* [compose.py](compose.py) combines actual local certificates over a common pool at $(d,q)=(3,2),(6,1)$, with leading product and with zero indicator. It also compiles the 624 leaves for $m=11,h=3,D=3$ and checks the resulting degree for sampled rows, testing 48 endpoint pairs including nonvanishing differences. It uses whole point truth tables for each sampled row assignment. This is a regression test, not an exhaustive verification of all rows.
* [protocol.py](protocol.py) checks every seed and every unit column at the two compressed interfaces in three toy lifts. The lengths there refer to the toy dictionaries of those lifts. In particular the $N=64$ test sends all answer coefficients up to degree three. It also checks the one-degree reduction in two small fields and verifies the integer schedule inequalities at four lift counts, with no floating point arithmetic. The small instances do not implement the large-parameter protocol at realistic sizes.
* [checks.py](checks.py) distinguishes combined from separate terms, checks an actual two-round protocol including complete views and a failed zero-dummy shortcut, tests the prefix moment identity, and checks the quadratic-direction substitution and its cubic obstruction. [ADAPTIVE](ADAPTIVE.md), [TABLES](TABLES.md), [MERGE](MERGE.md), [GLOBAL](GLOBAL.md) and [PREFIX](PREFIX.md) state the assumptions where the proofs apply.
* [Spare.lean](Spare.lean) proves the common-pool telescoping identity and its degree estimate over an abstract filtered commutative ring, and the final arithmetic for fitting one leaf. For the Boolean instance use the ring of functions under pointwise binary operations with the point-degree filtration. In the dimension estimate charge the slope correction $12\ell/J$ to the overhead in the hypothesis. The Lean file does not prove the local searches, Boolean substitution, the geometric sweep, the PIR theorem or any of the negative results.
