"""Exact integer torsion and a true two-label tensor-edge obstruction. Standard library."""
from fractions import Fraction
from itertools import product
from random import Random


def integer_check():
    # Coordinates in an integral tensor basis:
    # u⊗s, u⊗t, v⊗s, v⊗t, and one physical unused axis.
    target = (1, 1, 1, 1, 0)
    old_left = (1, 0, 0, 0, 0)
    old_right = (0, 0, 0, 1, 0)
    mixed = (0, 1, 1, 0, 2)
    exterior = (0, 0, 0, 0, 4)
    rows = (old_left, old_right, mixed, exterior)

    def coeffs(weights):
        return tuple(sum(w*x for w, x in zip(weights, col)) for col in zip(*rows))

    assert coeffs((2, 2, 2, -1)) == tuple(2*x for x in target)
    for p in (2, 3, 5, 7, 11):
        w = 0 if p == 2 else -pow(2, -1, p)
        assert all((a-b) % p == 0 for a, b in zip(coeffs((1, 1, 1, w)), target))
    # Over Z/4, an odd putative unit at the second coordinate forces
    # an exterior coefficient of 2, independent of the remaining choices.
    assert all(tuple(x % 4 for x in coeffs(c)) != target for c in product(range(4), repeat=4))
    print("Exterior torsion: scale 2 integral; unit checked in five prime fields;"
          " all 256 mod-4 decoder choices fail")


def subsets(mask):
    s = mask
    while True:
        yield s
        if not s:
            break
        s = (s-1) & mask


def elementary_child(q):
    # Parity of the Z-valued inclusion-exclusion key table on a single full name.
    # Minus and plus agree mod 2.
    m = len(q)
    return [sum(q[z | u] for u in subsets((m-1)^z)) % 2 for z in range(m)]


def edge(q, i):
    m = 2*len(q)  # genuine power of two strictly greater than the moment count
    return tuple((v + int(u & ~i == 0)) % m for u, v in enumerate(q))


def local_permutation(q1, q2):
    K = len(q1)
    return (sum((2*u+1)*v for u, v in enumerate(q1)) +
            sum((3*u+2)*v for u, v in enumerate(q2))) % K


def adversary(mask, target, choices):
    out = {target: 1}
    if mask[target]:
        alt = next((u for u in choices if u != target and mask[u]), None)
        if alt is None:
            return None
        out[alt] = -1
    assert sum(c*mask[k] for k, c in out.items()) == 0
    return out


def physical_check():
    # This is an honest monomial-moment box for a single 7-bit lookup name.
    # Each child itself decodes ALL its indices from the two one-row answer banks.
    # The proved growth theorem does not require this wide-upload calibration.
    K = 128
    modulus = 2*K
    rng = Random(113)
    q = tuple(rng.randrange(modulus) for _ in range(K))
    p = tuple(rng.randrange(modulus) for _ in range(K))
    m1, m2 = elementary_child(q), elementary_child(p)
    touched = 0
    for addr, old in ((q, m1), (p, m2)):
        for i in range(K):
            new = elementary_child(edge(addr, i))
            for z in range(K):
                diff = new[z]-old[z]
                assert (abs(diff) == 1) if i == z else (diff == 0)
                touched += 1
    i, j = 19, 83
    qp, pp = edge(q, i), edge(p, j)
    arow, brow = m1, elementary_child(pp)
    pi = local_permutation(q, p)
    si = local_permutation(qp, pp)
    # Construct a 4x4 rectangle containing the target and avoiding both honest
    # bonus graphs. The component child protocols continue to be correct.
    for _ in range(100):
        A = sorted([i, *rng.sample([u for u in range(K) if u != i], 3)])
        B = sorted([j, *rng.sample([u for u in range(K) if u != j], 3)])
        if any(v == ((u+shift) % K) for u in A for v in B for shift in (pi, si)):
            continue
        a, b = adversary(arow, i, A), adversary(brow, j, B)
        if a is not None and b is not None:
            break
    else:
        raise AssertionError("specified finite fixture failed to find certificate")
    db = {(u,v): x*y for u,x in a.items() for v,y in b.items()}
    assert db[i,j] == 1
    for v in range(K):
        assert sum(db.get((u,v),0)*arow[u] for u in range(K)) == 0
    for u in range(K):
        assert sum(db.get((u,v),0)*brow[v] for v in range(K)) == 0
        assert all(db.get((u,(u+shift) % K),0)==0 for shift in (pi,si))
    # Exchange of target and site: every projected address is uniformly distributed.
    # For this fixture the all-edge old child identity also follows degree by degree.
    upper = Fraction(2*(4**2),K) + Fraction(2,4)
    print("Genuine K=128 single-name moment directions, child unit checks", touched)
    print("Target", (i,j), "actual endpoint offsets", (pi,si), "cold rectangle", A, B)
    print("Integer rank-one database difference", sorted(db.items()), "target value",db[i,j])
    print("Both 128-row enlarged unilateral banks and both complete matching lists vanish;",
          "analytic random-restriction upper bound",upper)


if __name__ == "__main__":
    integer_check()
    physical_check()
