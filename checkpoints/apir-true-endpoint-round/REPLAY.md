# Reproduction

Run in this checkpoint directory with Python 3. All inputs, field arithmetic and rational weights in the five small checks are constructed in the scripts, with no network or third-party dependencies.

```bash
set -euo pipefail
for part in incidence classic threshold profile guard; do
  python3 -B "$part/check.py" | diff -u "$part/exact.log" -
done
```

* [Incidence directions](incidence/INCIDENCE.md). All 2,072 lowering identities and an eight-edge cycle of distinct labels on the exact fair-bit sampler at N=56. Both full-address components and input seed integers are checked.
* [Actual line and masked matrix queries](classic/CLASSIC.md). Twelve singleton and 24 pair addresses in each orientation, checked at characteristics 3 and 5. For the smaller binary matrix graph the script performs an exhaustive finite check of its formula, including the distinguishing sign over the integers.
* [General coupling](threshold/THRESHOLD.md). Exact joint laws with irregular degrees. An unweighted shared endpoint has positive indicator covariance; the normalized scores have the prescribed moments. The random growing direction-set result is an existence proof and is not invoked by the script.
* [Heavy marginal](profile/PROFILE.md). Deterministic left tables and right sampling with replacement, checked over a nonuniform literal-bit marginal.
* [Uniform BCH tags](guard/GUARD.md). Checks the power sums, both full named-address marginals and the cycle patterns, recovery with the original replies and distinct target counts. The small replay illustrates why repeated colors on a short cycle must be excluded.

The growing statements, the field quantifiers, deterministic generation for BCH, and the limitation of nonuniform random directions are established in the proofs. No new Lean build was used here.
