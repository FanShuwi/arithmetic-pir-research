# Replay and verification boundaries

From this directory run

~~~bash
bash replay.sh
~~~

The finite tests use Python, NumPy and SymPy (1.14.0 in the exact matrix test). They do not require network access or prior checkpoints. The harness disables bytecode writes, fixes the hash seed, enables Python assertions and compares fresh stdout with the committed logs. It was tested on CPython 3.12.14. For the ten optional local Lean checks, use a prepared Mathlib checkout with Lean 4.19.0 and Mathlib `c44e0c8ee63ca166450922a373c7409c5d26b00b`:

~~~bash
LEAN_PROJECT=/path/to/mathlib LAKE=lake bash replay.sh
~~~

`LAKE` names a Lake executable accessible from the Mathlib project directory. Elaborator output (including universe names and line wrapping) may vary if the version is changed. To check a theorem independently, run `lake env lean /absolute/path/to/Align.lean` from that checkout, and similarly for the other files. No library or compiled object is vendored here.

## What the checks do

| Arguments | Executable evidence |
|---|---|
| [Design obstruction](FIBRES.md), [low-degree shifts](LIFT.md) | [cell derivatives](fibres_check.py) with [output](fibres.log), [shift lifts](lift_check.py) with [output](lift.log), and [Partition](Partition.lean) with [axioms](partition-lean.log) |
| [Simultaneous alignment](BOTH.md), [private probes](DENSE.md) and [sharp image bound](ALIGN-LIMIT.md) | [banks](banks_check.py) with [output](banks.log), [all arrays of the two-by-two mask](alignment_check.py) with [output](alignment.log) |
| [Rectangular series](RECTANGLE.md) and [mixed shift span](MIXED-PADS.md) | [rectangles](rectangle_check.py) with [output](rectangle.log), [mixed pads](mixed_pads_check.py) with [output](mixed-pads.log) |
| [Prefix trees](FOREST.md) and [frontier](PAD-FRONTIER.md) | [forest](forest_check.py), [prefix](prefix_check.py), [pads](pad_check.py) and [cylinders](cylinder_check.py) with [forest](forest.log), [prefix](prefix.log), [pad](pads.log) and [cylinder](cylinder.log) logs |
| [One-bit translations](BALANCED.md), [several moduli](MIXED.md), [noncommuting products](MOVES.md) | [alignment count](pairing_check.py), [half-cubes](halfcube_check.py), [units](unit_check.py) with [first](pairing.log), [second](halfcube.log) and [third](units.log) logs |
| [Boolean designs](COVERS.md), [crossing](CROSSING.md), [minors](MINORS.md), [charts](CHARTS.md), [stars](STARS.md), [orbits](ORBIT.md) and [multiplicity](FLAT.md) | [design](design_check.py), [minors](minors_check.py), [carry](carry.py), [star](star_check.py), [orbit](orbit_check.py), [flat](flat_check.py) with [design](design.log), [minors](minors.log), [carry](carry.log), [star](star.log), [orbit](orbit.log), [flat](flat.log) logs |

[Align](Align.lean) verifies the finite reindexing and sum-of-squares inequality, [HalfCube](HalfCube.lean) the cube parity cancellation and group equalities, [Carry](Carry.lean) the local carry counts and cyclic product bound, and [Forest](Forest.lean) orientation, permutations, telescoping, second differences and cancellation. See the logs for [Align](align-lean.log), [HalfCube](halfcube-lean.log), [Carry](carry-lean.log) and [Forest](forest-lean.log). In addition, [Partition](Partition.lean) proves the entire finite existence and counting inequality for the literal design identity using a recursive test, including the two different coefficient functions, all masks and the dictionary costs. The scripts do not formalize the entropy bounds, asymptotic estimates, recursive upper bounds or theorems cited from the literature. The general results are mathematical proofs in the linked notes. A finite check tests indexing, coefficients or the scope of a putative argument. It does not certify an asymptotic claim.

## Independent modulation check

The later [spectral test](MODULATE.md) has an independent script. Run `node modulate.mjs | diff -u modulate.log -` with Node available. The original finite check ran the same ECMAScript functions in V8 with output captured in memory. This check is outside the Python and Lean harness.

## Formal split and repeated labels

Run `node formal.mjs | diff -u formal.log -`. The archived [script](formal.mjs) ran in the ECMAScript V8 environment with the [recorded output](formal.log). On $\mathbb F_{64}$ with $x^6+x+1$ it expands $(Y+Z)^{63}$ at $Z=Y+t$ in two ways, putting terms with at most two exponent digits in $Z$ on the first side. This gives caps 2 and 3, attaining equality in [the digit bound](FORMAL-SPLIT.md) (4) for $S=1$. It checks all 4,096 pairs and separately all 4,096 label and split choices, including 3,906 formal choices that are not physical masks. It also checks a nondiagonal basis change over the extension, all its translation entries, and the power ranks on two small examples. The [repeated-label graph](REPETITION.md) test checks local two-wise independence and the affine projection on the three-dimensional flat for $k=2$. The threshold arithmetic checks a few boundary constants at $k=12$. The general inequalities use proofs on paper, including the covariance and graph descent.

## Common multiplier

Run `node fold.mjs | diff -u fold.log -`. [The script](fold.mjs) and [its output](fold.log) cover four separate checks.

* For [Hasse probes](FOLD-HASSE.md), all $4^6$ monomial and slope pairs at $q=4,b=3$ include terms that wrap, and distinguish a zero exponent from a positive multiple of 3. For elementary symmetric pooling, all mixed coefficient parities on seven channels are tested separately from the sample evaluations.
* At $q=8$ a single pooled value is used as a lookup. The script checks both marginals, every actual edge on a binary basis, ranks, and the best rank after the decoder is allowed to ignore the bit on any subset of rows. At $q=256$ it illustrates that one monomial order can exhibit just one leading exponent despite actual column rank eight. This last example is not required for any theorem.
* A separate $q=8$ circuit uses different pools for different digits with consistent cyclic assignments. All $4,096$ left answers are rebuilt on the eight unit databases by interpolation. Of them, $3,192$ have support greater than one. All field moments are checked against those bit rows. The sums of the actual binary and moment ranks over all $4,096$ right queries are $24,367$ and $15,312$. The selected grids for [equation (10)](FOLD-TEST.md) are tested by explicit elimination, including one with no columns. The bound is proved for all grids on paper.
* On a diagonal degree-four matrix over the eight-element field every point is singular while the average rank is four, attaining the multiplicity bound. This illustrates why a nonsingularity test alone can fail. The general rank, entropy and communication bounds have not been formalized in Lean.

## Cyclic translations

[cycle_check.py](cycle_check.py), included in the Python harness, checks every seed and all eight databases for the three variants of [ONE-CYCLE](ONE-CYCLE.md) at radices 4, 8 and 32. It computes full query TV exactly and the shortest odd-syndrome cycle by breadth-first search on vertex, role and label parity. At radix 512 two distinct local projections saturate the fibre bound for the selected coefficient box. See [cycle.log](cycle.log). This is a finite check, not the proof of the rank-nullity bound, its bit consequences or the approximation theorem.

## Adaptive selection

* [routing_check.py](routing_check.py) checks the [two-contact construction](ROUTING.md) on all four-bit databases and all 8,192 tapes per target. See [routing.log](routing.log) for the traffic and a failed final-only pad.
* [neighbours_check.py](neighbours_check.py) checks a genuine two-phase, four-interaction scheme with two private server coins. One dummy first request is deliberately statistically biased. The public thinning rule recovers the exact overlap of the two first-view laws. The [log](neighbours.log) also distinguishes common replay from two separate endpoint matches.
* The entropy, description-length and group-theoretic bounds in [NEIGHBOURS](NEIGHBOURS.md) and [TRANSVERSALS](TRANSVERSALS.md) are mathematical proofs, not inferences from these finite instances. They have not been machine formalized.

## Nilpotent actions and block transports

[The action test](action_check.py) requires NumPy. It verifies all 256 ordered comparisons in a coupled lamp example, implements the scalar affine matrices from the product proof, checks the generator actions exhaustively for the indicated small spaces and tests a top nonzero graded commutator. The depth-two binary example uses all 65,536 letters of the full product and finds the two full fibres. Larger indicated cases in [the log](action.log) use 101 fixed sample points for generator invariance and all Boolean inputs for the marked product. The general degree equivalence, transport lemma and description counts are paper proofs. They do not follow from enumerating those orbits.

## All multiplication depths in the masked decoder

Run `python3 -B hadamard_check.py | diff -u hadamard.log -` with numpy. The [script](hadamard_check.py) evaluates the literal square-zero decoder and checks the exact integer matrix identity (1) of [HADAMARD](HADAMARD.md). The log distinguishes exhaustive coefficient arrays from fixed-seed choices of background. All row and column variables are enumerated in either case. It includes repeated positions, a reversed pair, addition and a fixed operand. It does not search general encoders or certify the communication consequence separately.

## Full interactive lower bound

Run `python3 -B dialogue_check.py | diff -u dialogue.log -` with the Python standard library. The [script](dialogue_check.py) uses two private finite server tapes and the order A, B, A. A first sees a uniform three-bit mask and returns database parity and a biased random bit depending on mask parity and database. B sees the mask with one target coordinate toggled and those two returned bits. It returns a database inner product and another random bit fed to A. A answers an inner product as well. The off-path rule for a wrong claimed parity makes B's random-bit output a deterministic function of the toggled mask. It creates target dependence at counterfactual paths despite exact privacy on every true run.

The check counts each full local transcript **with** its own tape, independently constructs all three probability kernels and compares (3) at every pair, including incompatible transcripts. It checks classical conditional means and second moments with exact weights, then (12)–(15) at four thresholds with all heavy flags set to light. These checks isolate the two estimates. They do not fit asymptotic constants on the toy protocol. All calculations after cancelling the square roots are rational. In the log the mass outside occupied labels includes output coordinates with wrong probability bins, illustrating why rows of the observable absent from the input state cannot be ignored. There is no quantum computer in the protocol.

## Affine feedback

Run `python3 -B feedback_check.py | diff -u feedback.log -` with standard Python. See [FEEDBACK §§5–6](FEEDBACK.md) for the model, actual costs, and the distinction between the active atoms and an expression that only gives their sum. The script verifies the input distributions and all tree normalization equations with rational weights. It does not numerically estimate a relative entropy.

## Crossing answers from two samples of a single side

Run `python3 -B unsampled_check.py | diff -u unsampled.log -` with standard Python. A four-bit protocol uses unequal nonuniform labels and an asymmetric decoder. All positive triples and databases are checked. For four databases the [script](unsampled_check.py) checks the matrix computed through the two independent B lists against the exact Gram expression through A. It separates the two one-sample and one joint contribution of the two-list covariance, verifies that each is present, and compares the matrix inequalities for four list sizes by rational elimination. It does not infer the lower bound from these examples.

## Conditioning the crossing test

Run `python3 -B condition_check.py | diff -u condition.log -`. For the same signals as [the unsampled test](unsampled_check.py) the [conditioning script](condition_check.py) sums out nuisance tags. It computes conditional mutual information of parity probes under independent names and through A. On each of four fixed choices of earlier names it computes the posterior metric, actual squared inner-product mean and product-law comparison. Because only the square of the inverse square root enters the inner product, the comparison needs rational arithmetic alone. The tested posterior second moments need not commute with pointwise moments. This is a check of (8)–(11) of [CONDITION](CONDITION.md), not a numerical proof of the existence of an advice length satisfying (8).

### Reading spaces

Run `python3 -B dictionary_check.py` and compare [dictionary.log](dictionary.log). This enumerates the diagonal-injective sections of the eight-point example, all 512 three-dimensional diagonal sections of symmetric binary matrices with three rows, the specialized ranks of a six-row polynomial difference over three fields, a two-by-two database and a tiny shared real reading space. The two-matrix PIR example tests its algebra and privacy, not random list concentration. The inequalities on growing dimensions in [POWER](POWER.md), [DEGREERANK](DEGREERANK.md) and [DICTIONARY](DICTIONARY.md) are proved on paper.

### Posterior jumps

Run `python3 -B jumps_check.py` and compare [jumps.log](jumps.log). This checks posterior paths symbol by symbol on a 32-point source and four observation names. It includes decreases, an additional restriction to see strictly dyadic rounding of a non-dyadic-bin event, a four-bit database test of both second-moment halves with a corrupt decoder and marked symbols, and exact exponent arithmetic. It does not check the asymptotic information or concentration estimates by enumeration.

### Pairwise decoder correlations

Run `python3 autocorrelation_check.py` with the standard library. It enumerates eight-bit databases and two rules picking one of two equal parity bits, using the Walsh basis of the two readings in the prewhitened identity at root zero. It compares the ordinary request law against the request augmented by the reading up to sign. The planted test also checks the bent transform and a small two-transitive group. It does not verify the matrix Rademacher inequality, the general approximation theorem, or the optimal choice of readout on the example.

Run `python3 permutations_check.py` to check the [permutation counterexamples](permutations.log). It uses exact rational projections on all 1,440 plans for each input weight, including the zero eigenvalue on the balanced table. It does not test approximate commutation numerically.

### Conditional threshold tests

Run `python3 -B thresholds_check.py | diff -u thresholds.log -`. The script checks equality of the two joint resampling laws on four disjoint two-bit blocks, with two adaptive affine probes and a list of signs. It also checks prime-field posterior and common multiplier examples, the maximum squared prediction bias for two parity tests on nine-bit majority and the weight-search obstruction. It does not verify the general average sensitivity theorem numerically.

### Completing dominated matchings

Run `python3 -B matching_check.py | diff -u matching.log -` with Python 3.10 or later. It computes both expansion ratios on 16 bins, tests the failure of four original Hall conditions, constructs perfect matchings with 32 seeds and checks every two-server view. The code checks the packet lemma and a few constants and hitting examples. The general parallel bisection and rounding of arbitrary marginals are paper arguments.

### Adaptive group sketches

Run `python3 -B torus_check.py | diff -u torus.log -` with standard Python. Integer cyclic convolution computes all probabilities up to one common denominator for a branching example with 50,000 independent interfering bits. All nonconstant low-energy first frequencies in the terminal branch have target size below the cutoff. The script checks virtual overlaps of a partition, 15,360 mixed-sketch selections and inputs, and 24,576 physical decodes with both low-bit obstructions inserted. It does not use floating trigonometric estimates to certify the frequency lemma or the reduction.

### Orders on actual paths

Run `python3 -B grouporders_check.py | diff -u grouporders.log -`. It checks valuation normalization including poles, the one-sided case on cyclic pairs of unequal orders and weighted prime budgets. A 1,024-bit test uses exact binomial counts, not Monte Carlo. This checks the local algebra and the square-root obstruction to counting nonzero phases. It does not certify the asymptotic curve bound by enumeration.

### Exact interactive repair

Run `python3 -B repair_check.py | diff -u repair.log -`. All probabilities use integer counts. In the three-bit example the old tape is eight bits, the left view contains a rare leak and the second request uses the first answer. The script exacts one extra bit on a flag. It enumerates the hash seed and ordinary tape and checks the incoming law at both servers conditional on every local guess. Its small example verifies (2) directly, without relying on the deliberately conservative asymptotic constants. It tests the wrong double-hit rule as a negative control. In the twelve-bit example, packed integers represent all $2^{12}$ possible words. The retained ticket laws on other words are translates of the tested ones. No full truth table of advice packets is needed.

`Repair.lean` proves the mass of the common law, the mass of the corrective laws and the equality of the conditional incoming counts at an arbitrary fixed label, for finite nonnegative tables with a common count denominator. See `repair-lean.log`. The choice and existence of the public sampling tables, the hashing step and the reduction to these counts are paper arguments.

### Short shared transcripts and partner lists

Run `python3 -B pathstars_check.py | diff -u pathstars.log -`. The adaptive example has three positions. A gets a uniform bit $a$ and gives the word to the user. B gets $a+X_i$ in binary addition. In the two-arm experiment the **whole** A transcript includes the word, not just $a$. Dropping $I(X;T\mid Y)$ from the upper estimate for the cross-entropy in (5) of [STARS-OF-TRAJECTORIES](STARS-OF-TRAJECTORIES.md) would be false even here. The script compares the entropies by exponentiating by the ticket count with base two, so all comparisons are of exact rational numbers. It also tests the necessity of the word in Section 4 of [BATCH](BATCH.md) on a four-position data array with two rotation bits, using a simpler parity PIR inside. The three data arms in this diagnostic are conditioned to be data requests. All one-arm marginals, including the two requests for bits of the rotation, are checked separately. The last two checks are the binary mask construction at $v=2$ and the dot product at $(p,d)=(3,2)$. None of these small instances is an improvement in communication.

### Simultaneous exact correction

Run `python3 -B simultaneous_check.py | diff -u simultaneous.log -`. The script checks exponents and exact binomial tails, then uses six labels, four slots and six coordinates, with one distinct selected coordinate per label. These small parameters test the mechanism directly by peeling, outside the asymptotic sufficient conditions of [SIMULTANEOUS](SIMULTANEOUS.md). Each of the 24,576 matching edges fails for at least one word, with 393,216 failures among 1,572,864 tests of actual triples of word, target and seed. The worst raw degree is six. The peeling width for each of the four possible failure graphs is two. After correction there are no failures. The last check illustrates the problem with naive direct powers, using the same failing slot for all labels and identity matchings.

[Peel.lean](Peel.lean) proves `ShortPaths.assign`. If every simple path has at most $r$ vertices and any nonempty set $S$ of at most $2r$ vertices spans fewer than $4|S|$ edges, each edge of a finite induced multigraph can be assigned to one of its endpoints with at most 15 assignments per vertex. See [the axiom report](peel-lean.log). This includes the graph separation, incidence bound and induction, not the probabilistic existence of a lift, the PIR conversion, cost estimates or computations on the toy protocol.

### Exposing only the training colours

Run `python3 -B lifts_check.py | diff -u lifts.log -`. The [eight-bit calculation](lifts_check.py) trains both surrogate records in order, allowing repeated partners, and checks each information potential increase by exponentiating by the cube size. The pointwise and posterior calculations agree on all 8,192 word-edge tests. It includes 1,071 swaps verifying the uniform conditional permutation coupling and two negative controls about unchecked adaptation and two-name identification. The last binary calculation reconstructs 160 simultaneous equations from 62 exposed rows while changing all 64 local linear forms. It tests basis selection on a structured graph. The constants of the probabilistic bounds are not informative at these tiny parameters, and their proofs are not extrapolations from the script.

### Real and circular measurements

Run `python3 -B precision_check.py | diff -u precision.log -`. Six exact examples use thousands of bits or less for the input integers, several choices of metric and both zero and positive maximum separation. All 86,784 comparisons of intervals and points agree with the error bounds, with 2,036 actual changes. This tests approximation, not exact computation of the original predicate. The covering proof on arbitrary inputs with uniform law and the application to adaptive paths are in [PRECISION](PRECISION.md).

### Empirical client selection

Run `python3 -B decoders_check.py | diff -u decoders.log -`. Enumerate all 4,096 triples of four-bit words at each of 36 toy triples of two endpoints and a colour. The empirical best score can be elevated even with nonlinear servers fixed. Check 1,024 falling-factorial moments for four-site permutations. Test all 65,536 assignments of two answer bits on one explicit list of eight words and compare two classes of readouts on the same three-bit assignment. The final line verifies a conservative numerical bound on [DECODERS (3)](DECODERS.md) using $\mathrm e<3$ and $\ln 2<1$, with no sampled graphs on the large parameters.

### From nonflat amplitudes to one local answer

Run `python3 -B weights_check.py | diff -u weights.log -`. The script checks all sign alignments on three shared trials, for two and three roles. Its restricted-word calculation sums the exact conditional law for one candidate tuple with densities $0,1,2^k$ in all combinations of five modes, allowing strong dependence, negative signed terms and high-density failures. The first test keeps all scales that can occur at the first role and uses exactly the corresponding trial multiplicities in [WEIGHTS §5](WEIGHTS.md). The second test keeps the extra intervening dyadic scales and rounds some multiplicities **up to a $k$th power** to keep this additional check rational. Both explicitly charge the change from deleting collisions. The numbers printed in millionths are enclosing rational intervals. The small test parameters are not chosen to meet the asymptotic constants. The integral padding test varies the active weights with the target and enumerates every role's 4,096 marginal slots at each of nine targets. The diagonal example has $2^N$ scalar sites and entries $T_i(a,\ldots,a)=(-1)^{a_i}$ for all $i$. Its signed multilinear norm always equals $N$, but optimizing only signs at the **flat** vector gives normalized value $\mathbb E|\sum_i Y_i|/N\le1/\sqrt N$. This is a check on naive unweighted evaluation, outside the theorem's large-message regime.

[Coherence.lean](Coherence.lean) proves `JointDraw.align` and `JointDraw.select` for arbitrary finite sets of trials and roles. Only assignments in which all roles use the same trial survive, for arbitrary signed integer coefficients. See [the axiom report](coherence-lean.log). This does not formalize the entropy, operator bounds, probabilistic method or resource estimates.

### Preserving the whole message

Run `python3 -B transport_check.py | diff -u transport.log -`. Check the centered channel on 4-sign laws with null prefixes, parity constraints, atoms, overlapping and disjoint supports. All $x,y$ pairs are used in each of 18 cases. The posterior sums and the mixture first moment are computed as exact fractions. Geometric means are enclosed by bounding an integer $k$-th root at mesh $2^{-80}$ from below, with upward error at most one mesh step. The assertions include the finite sums of these errors. Printed intervals are widened outward by one additional unit of $10^{-8}$. This checks both positive and negative centered signed targets, and loss of the full signal at a point mass. It does not simulate the very large constants in (2).

[Channel.lean](Channel.lean) verifies two local ingredients of [TRANSPORT §3](TRANSPORT.md) over an arbitrary linearly ordered commutative ring. `Centered.oldNew` at two roles with equal weights bounds the loss of binary affinity in (4) by $4c^2$ times the original binary deficit (a sharper constant in this case), using the square roots of the two binary laws as parameters. Indeed, for a fixed original child the probability difference in the emitted channel is up to sign $c$ times the difference of original probabilities, and each output probability is at least $1/4$. The theorem needs the resulting algebraic assumptions. `Centered.total` proves the combined bound on any finite binary tree with two possible channel affinities per node, assuming the local bounds. This works for general arity once the local hypothesis is available. [Axiom report](channel-lean.log). The weighted general case of the local estimate, the probability and entropy arguments, and the protocol transfer are paper proofs.

### Correcting the collision across many scales

Run `python3 -B scales_check.py | diff -u scales.log -`. The finite checks in [the log](scales.log) cover two through nine roles for the root-of-unity moments and the client/endpoint real projections. They include a deliberately invalid moment immediately past the permitted range, where wrapping matters. Exact subdivisions of the threshold interval cover all 3,900 tuples of five test laws at two through five roles. The exponent of the compensating multiplier minus union mass is always $-2k$. The last line checks the two-part cutoff integral using rational alternating-series enclosures at 18 log ratios. The Fourier and probabilistic arguments in [SCALES](SCALES.md) are analytic proofs. The script does not sample infinite precision public tables or claim to implement a small protocol from these examples.

### Induced sets

`python3 -B induced_check.py | diff -u induced.log -` first checks [INDUCED (3)](INDUCED.md) on a grid as Laurent polynomials in $\exp(1/4)$ with rational coefficients, using outward rational enclosures for monotonicity. A second test uses all 216 systems of three permutations on three names and all 49 pairs of nonempty induced subsets with a fixed sign rule, averaging exactly over the eight words. Only the assignment of reply signs may change with the word. On 29 graphs a proper induced pair strictly improves the normalized score over using all sites. On 200 graphs the invalid benchmark of reselecting the subsets separately on each word strictly improves over the best fixed sets. The example does not assume the entropy hypotheses of the transfer or claim that the large-dimension probability estimate is nonvacuous there.

### Readouts on crossed words and comparisons

Run `python3 -B readings_check.py | diff -u readings.log -`. The first example verifies both squared singular-value matrices, exact compatible middle factors, both mean squares and variable state norms in [READINGS (5)](READINGS.md), using SymPy radicals on all four-bit words. Both servers reveal the whole word in this test. The second is a counterexample to indiscriminate normalization without changing the law. A diagonal crossed score $x_i c_X$ has $c_X=1$ on six words and $-1/5$ on ten. Its true mean advantage $1/4$ becomes **negative** after simply normalizing at fixed uniform law. The weighted law restores the sign. These are algebraic checks with signed scores. They do not require a bounded dyadic tape implementing those particular means. The remaining tests check binary intervals at lengths up to 33, both directions in which the opposite letter selects an order, and a full-rank comparison. See [ORDINAL](ORDINAL.md) for the polynomial bound; neither the information inequality nor the lower bound follows by finite enumeration.

### Different databases in an adaptive calculation

`python3 -B script_check.py | diff -u script.log -` checks [SCRIPT §§3–5](SCRIPT.md) directly. On four bits it tests 2,048 honest histories, both entire single-role views, the effect of both feedback shifts, and the two factorizations of the same crossed matrix, including all different-copy inputs. It also verifies the forced uniform laws and the nonuniform echo counterexample. The interpolation to arbitrary schedules, the tilted information bound and the bound for any number of permutations are proved on paper.

### Path selection and the effect of feedback

The same `bash replay.sh` runs all of these. The estimates in the indicated notes are mathematical arguments. No large deviation bound is inferred from the logs.

* [SHATTER](SHATTER.md) and [REINDEX](REINDEX.md) use [shatter](shatter_check.py) and [reindex](reindex_check.py) ([outputs](shatter.log), [aligned and split paths](reindex.log)). These compare conditional mass ratios, errors on independent and real joint inputs, and traffic with and without server coins.
* [VOLTAGE](VOLTAGE.md) and [ROBUST](ROBUST.md) use [voltage](voltage_check.py), [trevisan](trevisan_check.py) and [robust](robust_check.py) ([outputs](voltage.log), [hybrid test](trevisan.log), [moment test](robust.log)). The checks include all 2,097,152 paths in the four-record example, and demonstrate what changes when only a limited number of the lookups are independent.
* [STEERING](STEERING.md) and [steering](steering_check.py) ([output](steering.log)) treat the exact probability ratio for the pair of requests, conditional private tapes, and the effect of fixing the public seed.
* [REALIZE](REALIZE.md) and [realize](realize_check.py) ([output](realize.log)) test the two field equations on all four-element field lookups, including many-to-one nominations. [EVERY](EVERY.md) and [every](every_check.py) ([output](every.log)) check weighted path reversal, self-bounding after imposing a cap and clipping the masses of sampled aliases. The two lower bounds concern local nomination, with unrestricted new simultaneous query distributions. They allow an inexpensive simultaneous solution that avoids nomination.

### Searching translated databases

[The signed cube check](cubes_check.py) tests the frequency ratio of all 255 nonempty cells and their error subsets on three bits. It compares the one-position and two-position hit probabilities through exact counting and a second moment at 128 fixed bits. It also verifies the difference between arithmetic in characteristics two and three under two-position substitution. See [the log](cubes.log) and [CUBES](CUBES.md).

[The certificate check](certify_check.py) tests all maps on three directions and a client who talks to A, then B, then A again on eight database bits, with both feedbacks masked. Both complete single-site views are tested. See [the log](certify.log) and [CERTIFY](CERTIFY.md). [Flats.lean](Flats.lean) proves the combinatorial common-direction lemma from a general one-step kernel count, with [axiom output](flats-lean.log). It does not assume independence across the forms. The model, top differences and sampling bounds are not formalized.

[Script-cell check](cells_check.py) compares the two complete local view laws in a three-contact protocol, with and without an erasure branch, and checks the character extraction without floating point. A separate one-equation cover has overlapping cells. [Log](cells.log) and [statement](SCRIPT-CELLS.md). The experiment does not certify the asymptotic upload inequalities.

[One table and row profiles](rowprofiles_check.py) verifies all 65,536 deletion patterns for a three-bit table, supplies the two-sided loading calculation for twelve singleton sites, and evaluates a nonlinear four-row example in $\mathbb Z/5$. The 1,848 operator checks use integer vectors. Bounds for the actual Hellinger deficits use integer square roots rounded outwards. [Log](rowprofiles.log), [construction test](ONE-TABLE.md), [row restriction](ROW-PROFILES.md). No asymptotic claim follows just from these examples.
