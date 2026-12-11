# Research checkpoints after the quadratic-upload audit

The paths below preserve the sibling layout needed by the local replay scripts. Start with the question relevant to the intended review.

| Question | Proof and replay |
|---|---|
| Which replies on every true translation edge give an exact integer unit, and how much cross-block information do they need? | [All-edge construction and verdict](apir-unit-round/RESULT.md), [unimodular readout](apir-unit-round/cover/RESULT.md), [full-support test](apir-unit-round/support/RESULT.md), [low-rank update obstruction](apir-unit-round/pencils/RESULT.md), [replay](apir-unit-round/REPLAY.md) |
| Can short integral rows on the full dyadic translation support be transported or assembled from edge scales? | [Verdict](apir-dyadic-round/RESULT.md), [intrinsic symmetry and density](apir-dyadic-round/symmetry/DENSITY.md), [uniform arithmetic gluing](apir-dyadic-round/spectral/ODD.md), [replay](apir-dyadic-round/REPLAY.md) |
| Does a fully specified asymmetric compiler yield short integral replies, and can the dense query support be simplified? | [Verdict](apir-asymmetric-round/RESULT.md), [single-query obstruction](apir-asymmetric-round/MOVEMENT.md), [two-way dense-box reduction](apir-asymmetric-round/BOX.md), [replay](apir-asymmetric-round/REPLAY.md) |
| Can bounded-degree integer histograms at the two physical endpoints serve every honest edge of the growing ternary compiler? | [Growth obstruction and scope](apir-growth-audit/RESULT.md), [multistage symmetry proof](apir-growth-audit/symmetry/RESULT.md), [exact replay](apir-growth-audit/REPLAY.md) |
| Can real overlapping endpoints share integer rows and where do they fail? | [Overlap results](apir-overlap-round/RESULT.md), [finite certificates](apir-overlap-round/REPLAY.md) |
| Which integral readouts work jointly on the true edge? | [Edge-dependent integer decoding](apir-edge-round/RESULT.md), [replay](apir-edge-round/REPLAY.md) |
| Which conclusions need fixed client coefficients? | [Unwrapped counts](apir-indicator-round/UNWRAPPED.md), [indicator audit](apir-indicator-round/REPORT.md), [replay](apir-indicator-round/REPLAY.md) |
| How does the native ternary construction cover arbitrary extension degree? | [Ternary design](apir-char3-round/codes/TERNARY.md), [uniformity](apir-char3-round/carry/uniformity.md), [replay](apir-char3-round/REPLAY.md) |
| How do both endpoint replies depend on the full offset? | [Dense-reply audit](apir-dense-research/REPORT.md), [replay](apir-dense-research/REPLAY.md) |
| Which high-support components were isolated in the preceding audit? | [High-crossing audit](apir-high-crossing-review/AUDIT.md), [replay](apir-high-crossing-review/REPLAY.md) |

The square-root width lower bound in the edge checkpoint uses a separation of the physical index bits across the transmitted table names. It applies to the stated support. The unrestricted overlapping dictionary and general two-server arithmetic PIR remain open at the proposed all-characteristic quadratic-log communication bound. The native characteristic-three proof is present in full. There was no separate local original of the Work review for an arbitrary fixed finite characteristic set in this checkpoint; the latter is not presented here as a newly verified theorem.

## Why the partition count holds

Let the table dictionary list any nonempty family of names and include every key of each listed name. On the **full Boolean label cube**, translation of every label by the same XOR mask permutes the key rows within each table. Consequently, if a column basis of size r is translated uniformly, the expected size of its intersection with any set S of labels is r|S|/N, and that intersection is independent. This proves |S|≤ceil(N/r) rank(S) for every S, exactly the condition in Edmonds's matroid partition theorem. The floor-of-duals proof in [the global construction](apir-edge-round/global/RESULT.md) therefore holds. For an arbitrary preselected label set or non-transitive columns, use max over nonempty S of ceil(|S|/rank(S)), or prove the required density condition separately. Padding costs the width for the padded cube. Total rank alone does not suffice.

For a portable first check run `python3 -B checkpoints/apir-edge-round/replay.py` from the repository root. It verifies integer coefficients, actual seed edges, multiplicities, role order, named-query privacy and the included finite unsatisfiability certificate. Historical machine paths in individual build logs document the original toolchain. The local Lean sources, test inputs and scripts are included; the toolchain, credentials, build caches and dependency directories are not part of the archive.
