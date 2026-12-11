# Replaying the overlap checkpoint

From the repository root, run:

```sh
python3 -B checkpoints/apir-overlap-round/replay.py
```

The recorded interpreter uses Python 3 with SymPy 1.14.0, including integer column Hermite form and Smith decomposition with transformations. Everything else uses the standard library. There are no paid services, downloads, credential requirements or external inputs when these dependencies are present. The driver executes 16 individual programs in 14 groups, checks each exit status and compares each group's stdout against its saved log (ignoring only outer whitespace). The path to a differing output is printed in case of a discrepancy. The aggregate result is in REPLAY.log.

| Section | What was checked |
|---|---|
| core | Equal honest counts for candidate small supports, common selectors on the multi-face product, signed one-error decoding using exact exterior moments. |
| lifting | Two genuinely sampled overlapping comparison-table centers, 256 columns per target, original native trit delta, equality of integer column lattices, explicit primal and mod-2/mod-5 witnesses, and off-target paths on actual residue bins. |
| positive | The fixed-bijection quotient, refining signed bins into integer cuts, and honest full-query column signatures of the two-input archived local design. |
| lattices | Genuine integral cycles, higher-prime-power Smith obstructions for fixed decoders and a small regular-matroid example. |
| representation | Actual collisions, central moment ranks in different characteristics and the physical realization of an exposed product of checkerboard trades. |
| support | Signed sparse integer moment reconstruction on complete overlapping marginals. |
| partition | Edmonds scope, restricted independent-group estimates, one missing interaction, product cycles and comparisons of the two roles. |

The finite programs verify stated finite certificates. The proofs for growing parameters and for typical masks are in RESULT.md and its linked notes. No full all-seed integer width bound or new Lean formalization is supplied by this replay.
