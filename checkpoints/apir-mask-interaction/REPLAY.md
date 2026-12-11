# Reproduction and provenance

The source audit used git objects eebc6d761ef27b8725738b325633309aa1559959 (pooled recursion) and 753fa0e1f8309fcaf68fa17ff6217ce732d7347a (four-axis cut). The original cuts directory is identical in both objects. From the repository root, replay the original four scripts with `python3 -B checkpoints/apir-pooled-recursion/replay.py` and the independent earlier cut fixture with `python3 -B checkpoints/apir-joint-edge-upper/cuts/check.py`.

Run the new exact checks from **this directory**:

```bash
set -euo pipefail
for part in seven cuts period axes fullmask; do
    python3 -B "$part/check.py" | diff -u "$part/exact.log" -
done
python3 -B period/fullrow.py | diff -u period/fullrow.log -
```

The seven-subset check derives the leaf cuts without consulting the archived hex answers, tests the signs and reconstructed missing color, and works a real four-slot ternary line on a 77,175-trit table. The cut replay separately checks the actual nonzero four-axis counterexample and extends it to one common right address for every target. The period fixtures reconstruct honest nonzero complete right and left addresses and give different lower and upper answers on the **same repeated sublibrary** depending on whether the raw table can be consulted. Axes checks reconstruct physical packed measurements, their anchored differences, explicit wrong-column cancellation and the one-sided fixed-database restriction. The fullmask script uses exact integers and prime-field arithmetic for the two local Hasse replies and their combined coefficient. General correctness, the large-period cost and the lower bounds are proved on paper, not inferred from these executions. No new Lean build was required.
