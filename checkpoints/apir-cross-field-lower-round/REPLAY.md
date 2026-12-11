# Replay and verification boundary

From this directory, use Python 3.10+ and SymPy for the symbolic geometry and rank fixtures. The remaining tests use the standard library. These scripts construct the displayed witnesses and true query laws locally.

```bash
set -o pipefail
for dir in affine bad geometry jets parameter rings; do
  python3 -B "$dir/check.py" | diff -u "$dir/exact.log" - || exit 1
done
python3 -B affine/prime_check.py | diff -u affine/prime.log -
```

* **affine/** distinguishes a two-branch mixture over F₂ from its extension, tests the two-by-two sampling second moment, and builds the full characteristic-three cut for 81 labels. The extra fixture preserves or loses an explicit integral minor at different primes; it checks the covariance of cells sharing a sampled endpoint.
* **bad/** checks all true seeds in the 32-record restricted-right example, including the fieldwise short decoders in four characteristics, both full named marginals, 524,288 integer coefficients for the common decoder with repaired left width, and the hidden mod-4 target subgroup. All-seed correctness for the growing family is an integer proof, not a claim based on the tested primes.
* **parameter/** verifies integer Bézout coefficients at positive, negative and zero values of the native wire, 352 integer basis coefficients on one true star and the two-direction obstruction modulo ε². The unbounded k cost follows from rank A+dim ker A, not a finite search.
* **geometry/** explicitly compares generic product evaluation with a spurious point in the closure that is never an honest joint query. It also checks common latent coordinates and a three-target query with an actual bad characteristic. The generic proof retains the nonzero rank witness minors before specializing.
* **jets/** checks the nine-record aligned example, 1,440 honest draws, named single-server marginals and 12,960 integer coefficients. It verifies a confluent Vandermonde counterexample, and a joint augmented minor which vanishes at exactly 2 and 3.
* **rings/** checks genuine vs harmless rank loss, sharp supplementation in the small module fixture, affine ring-law class counts, and separation between native privacy and privacy over prime powers or product rings.

Growth and uniformity statements and the finite-local-ring criterion are paper proofs. No new Lean verification is claimed. The source sections and proofs used from the previous checkpoints are linked in RESULT.md and geometry/GEOMETRY.md.
