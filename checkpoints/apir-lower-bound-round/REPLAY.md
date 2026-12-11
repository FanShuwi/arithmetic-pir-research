# Reproduce the checks

From this directory run:

```sh
python3 -B replay.py
bash flag/verify.sh
```

The Python programs use only the standard library. The runner checks stdout against all five recorded outputs. The Lean wrapper runs Lean 4.19.0 and Mathlib c44e0c8ee63ca166450922a373c7409c5d26b00b. Override LAKE_WRAPPER to use another checkout of that environment, or run `lake env lean /absolute/path/to/flag/Alignment.lean` there. [Python output](exact-replay.log) and [Lean output, axioms and exit status](flag/lean.log) are included. The Lean proof is the field-generic simultaneous alignment on two local prefixes when one common syndrome is attainable. The probabilities, partial Ragavan argument and asymptotic bounds have paper proofs.

| Program | What it tests |
|---|---|
| [Four blocks](flag/block_check.py) | Honest edges, local prefixes with different lengths, failed cuts, forced projections |
| [Random matrix address](flag/matrix_check.py) | All 16,384 target/seed pairs in a separate binary matrix example, plus smaller protected subsets |
| [Flag probabilities](soft/check.py) | Conditional common-syndrome probability and two local rank checks, by direct flag counting and an independent product formula |
| [Integer mask construction](forced/check.py) | All columns and signed corrections, unique local coefficients in a small instance, evaluation and query ranks |
| [Wrapper](wrapper/check.py) | Opposite auxiliary halves on every true seed, all physical basis coefficients and named marginals, local Vandermonde and polynomial tests |

The rank proofs use the unaltered private marginals. The limited-support proof devices never become a claimed all-seed scheme. The actual counterexample protocols have all-seed integer decoders.
