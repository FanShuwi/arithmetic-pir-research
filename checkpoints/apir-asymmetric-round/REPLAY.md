# Replay and scope

From the repository root run `python -B checkpoints/apir-asymmetric-round/replay.py` with Python 3, SymPy 1.14.0 and python-flint 0.9.0. This environment used its existing math-tool virtual environment. The driver regenerates the finite evidence and compares it byte-for-byte to the archived outputs. It reads the sibling native characteristic-three checkpoint. [Complete replay receipt](REPLAY.log).

| Program | Quantities recomputed |
|---|---|
| [basis.py](actual/basis.py) | The selected irreducible and power-basis stabilizer at one auxiliary degree. The assertion for all large degrees uses the proof. |
| [first_row.py](sym/first_row.py) | The lexicographic full-length unary code construction and polynomial-basis projection on honest masks in a first-row calibration. |
| [power_star.py](actual/power_star.py) | Physical eight-bit zero-mask edge, original short gap-two row, two independent coefficient calculations, rank over Q, integer Hermite index through the first unit, and the four-column modular dual. |
| [triad.py](positive/triad.py) | Three nonzero genuine integer-mask insertions making a projected address line. Native column identities, both-end binary intersections and failure of all three edges for the checked degrees. |
| [mini.py](box/mini.py) | Exact integer box corners, prescribed bits on reserved faces, nonwrap cut and reversed physical roles on a true example with 30 lookup cells. |
| [flow_test.py](integral/flow_test.py) | Integer and modular products for the optional common-lift criterion; these checks do not establish its every-edge hypotheses. |

The general asymmetry argument, the spectral two-column result and the two reductions between query supports are mathematical proofs in the notes. The computations calibrate their local algebra or their support hypotheses. There is no new full growing-circuit run, full protocol accepting every characteristic, or Lean proof in this checkpoint.
