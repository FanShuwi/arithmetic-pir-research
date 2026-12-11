# Replay the characteristic-three handoff

In this private workspace, use these from /workspace/apir-char3-round.

    python3 -B codes/check.py
    python3 -B codes/protocol_example.py
    python3 -B independent/row_check.py
    python3 -B rows/ternary_review.py
    python3 -B carry/row_generator.py
    /workspace/pir-dec03/pir-mathlib/lakew env lean /workspace/apir-char3-round/independent/NativeTernary.lean
    /workspace/pir-dec03/pir-mathlib/lakew env lean /workspace/apir-char3-round/codes/Lowering.lean

The first two and the fourth and fifth Python programs need only Python's standard library. independent/row_check.py uses NumPy (tested with 2.3.5). The Lean compiler used was 4.19.0, Mathlib commit c44e0c8ee63ca166450922a373c7409c5d26b00b. Replacing the workspace paths with a local Mathlib 4.19 checkout and invoking lake env lean with the source path reproduces the individual proof checks.

The independent programs in descent, boxing, native and carry can also be executed as individual files. rows/check.py and native/check.py use SymPy. frobenius/check.py uses a small F729 reference implementation from the last round, included here for standalone reproduction. None of these tests requires a service or private online access.
