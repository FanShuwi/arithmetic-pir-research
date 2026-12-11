# Replaying the public-restriction checkpoint

Run from this directory on Python 3.10 or newer, using only its standard library. Each command recomputes the indicated experiment from scratch. The tree contains no database files or dependencies.

```bash
set -o pipefail
python3 -B seeded/check.py | diff -u seeded/exact.log -
python3 -B puncture/check.py | diff -u puncture/exact.log -
python3 -B connected/check.py | diff -u connected/exact.log -
python3 -B connected/native.py | diff -u connected/native.log -
```

* **Seeded hash and real restrictions.** Native integer recovery on a full affine coordinate-shift star (224 honest edges in a 256-record protocol); 57,344 physical coefficients. The binary star hash has 50,402 distinct images of catalogue two-sums. A coordinate cut and a dense cut each preserve the projected sketch rank 204 modulo every old edge. The second cut kills the old left row and doubles the number of old lifts examined. This checks one concrete set of sketch seeds, while the estimate uniform in each fixed restriction is proved in SEEDED.md. The native protocol identity holds also on exceptional seeds.
* **Public sparse exceptions.** All 4,096 target/seed draws and 32,768 integer coefficients on a triangular change of coordinates. The two named-query marginals stay private. Only 2 of the 56 principal minors tested are usable; the compound-matrix matching still treats the physical targets uniformly. The larger sparse-exception theorem uses an averaging proof, not this fixture.
* **Connected query support.** All 128 auxiliary draws in a four-seed fixture give 16 equally likely vertices on each side and 112 true pairs in a single bipartite component. On the 48 cases meeting the stated direct-sum criterion the script exhausts 192 row identities after a noncoordinate cut. Some common rows have nonzero contrast. This is why an argument which simply assumes the old intersection stays trivial after restriction is insufficient.
* **All-seed integer calibration.** The separate four-target protocol checks 32,768 integer coefficients on 8,192 complete target/seed draws, including coincident auxiliary seed values. It verifies 256 named queries per site with exact equal targetwise probabilities.

The proofs of asymptotic bounds, the hash-source estimate, and the compound-matrix matching are on paper. No new Lean result is asserted. The previous fixed restriction and flag argument is used only under the hypotheses stated at commit b76c9bd8153c52bff0fa9b94922a4b320871ba5f.
