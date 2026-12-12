# Offline replay and evidence boundaries

Run from the repository root. All paths use the sibling layout in this tree. Use Python 3.10 or later without optimization. The new Python checks require only the standard library.

```sh
cd checkpoints/apir-short-extension-round
python3 -B replay.py --with-base
```

Omit `--with-base` for the five new checks alone. The driver compares stdout byte for byte with each checked-in log and stops on failure. The optional base run checks `resolvent`, `integer`, `wrap` and `fair` from [the previous checkpoint](../apir-two-front-round/upper). It does not alter their files. Validation here used Python 3.12.14.

| File | What was actually exercised |
|---|---|
| [merge.py](native/merge.py) · [log](native/merge.log) | All pairs of individually low-degree inputs for three fields. In $p=2,e=12,D=7$ there are 1,440 joint successes among 5,776 such pairs. For 144, this algorithm used a trace of a higher power. In the logged basis $x^{12}+x^6+x^4+x+1$ the elements numbered 1006 and 1970 have degrees 6 and 4. The selected traces use powers 3 and 1 respectively. The sum 181 has degree 12. |
| [nodes.py](native/nodes.py) · [log](native/nodes.log) | Over the native field of size 16, $g$ generates the four-element field. $T^2+T+1$ fails the required unit-difference test on a pair of nodes, while $T^2+T+g$ splits over the native field and still has 240 ordered unit differences on the 16 nodes. The 384 eight-record recovery cases have no errors. Premature projection on the raw side fails 32 times. A further 64 checks use repeated letters and $H=5$. |
| [joined.py](native/joined.py) · [log](native/joined.log) | Regular core with two singleton blocks, $N=4$ and no early epoch. Two Moore digits per packed symbol, all public splits $\alpha$, three regular integer-pad patterns, four basis databases and one non-prime database, both Fourier alphabets and $9-2\cdot4=1$. For each of $\mathbb F_{16},\mathbb F_9,\mathbb F_{25}$, 780 branch tapes. The logical role is supplied separately in this local test. |
| [pool.py](native/pool.py) · [log](native/pool.log) | An exact outer-sampler test using a separate 3-record mask protocol. $D=2$, list $\{2,3\}$, 8 samples, all $4^8$ tuples classified directly over $\mathbb F_4$. This shorter tape satisfies the slot inequalities by explicit checks. For degrees 2, 3, 5 and 6 the test aggregates the exact tuple multiplicities by actual selected generator and class, with all ordinary tapes, orientations and record indices. It recovers each unit row including on marker edges, compares full physical names and merges the dummy with record zero. At degree 6, omitting the intersection class gives TV $3/2^{42}$ on both sides. Including it gives zero. Degree 5 is outside the union and retains positive TV. A separate integer test checks class counts through degree 160 with the theorem's sample lengths. Only this small verification enumerates subsets. |
| [signs.py](capacity/signs.py) · [log](capacity/signs.log) | Exact rational marginal trimming, signed means and second moments on all 16 databases in a two-record noisy example. This checks the local inequalities of [LIMITS](native/LIMITS.md). |

The code uses the previous `K` and `Series` classes as arithmetic oracles. Test-field coordinates, known field sizes for inversion inside the oracles, and loops over toy inputs are external checks. In the protocol they are replaced by native arithmetic and protected division, bounded Frobenius tests and equality tests on coded digits. The experiments do not simulate the full large-$m$ generator.

## Lean

[Core.lean](native/Core.lean) was checked on Lean 4.19.0 (commit `6caaee842e94`) with Mathlib `c44e0c8ee63ca166450922a373c7409c5d26b00b`. In an already built compatible Mathlib project, use the following with an absolute file name. No project or dependency directories are included here.

```sh
file="$PWD/native/Core.lean"
expected="$PWD/native/Core.log"
cd "$MATHLIB_PROJECT"
lake env lean "$file" > /tmp/short-extension-lean.log
diff -u "$expected" /tmp/short-extension-lean.log
```

Alternatively pass `--lean-wrapper /absolute/path/to/lakew` to the Python driver, where the wrapper changes into that project before running Lake. The [axiom log](native/Core.log) contains only `propext`, `Classical.choice`, `Quot.sound`. The two checked identities are listed below.

* `terminal` gives the expansion in any commutative ring with an inverse to the denominator. Substitute $1-zZ$ and its geometric inverse in the truncated algebra and then apply the linear functional.
* `excess` evaluates the signed sum for any finite set of available degrees, given equal weighted copies for all present nonempty classes. The empty-set term represents the failed tapes for one fixed $h$.

Existence and computation of the nodes, the sampler's class counts, whole-name privacy, the link to the archived recurrence, the uniform circuit and the asymptotic bounds are paper proofs. The complete protocol has not been mechanized.
