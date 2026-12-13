"""Support bounds and triangular tree shifts, with independent end-to-end checks."""
from functools import lru_cache, reduce
from itertools import product, combinations
from math import comb
from operator import xor
from random import Random
from hashlib import sha256


def subs(v):
    i = v
    while True:
        yield i
        if not i:
            return
        i = (i - 1) & v


def bits(v):
    return [1 << i for i in range(v.bit_length()) if v >> i & 1]


def parity_change(S, x):
    if x in S:
        S.remove(x)
    else:
        S.add(x)


def test(n, c, samples):
    N = 1 << n
    r = n - c

    # Each tree is (one-bit root label, sorted tuple of child trees).
    @lru_cache(None)
    def forest(S):
        if not S:
            return [()]
        out = []
        for T in subs(S):
            if not (T & S & -S):
                continue
            for tree, rem in product(trees(T), forest(S ^ T)):
                out.append(tuple(sorted((tree,) + rem)))
        return out

    @lru_cache(None)
    def trees(S):
        return [(i, children) for i in bits(S) for children in forest(i ^ S)]

    names = [t for j in range(1, c+1) for S in range(N) if S.bit_count() == j
             for t in trees(S)]
    loc = {t: j for j, t in enumerate(names)}
    children = [sum(1 << loc[v] for v in vs) for i, vs in names]
    labels = []
    for j, (i, vs) in enumerate(names):
        assert children[j] < 1 << j
        labels.append(i+sum(labels[loc[v]] for v in vs))
    U = len(names)
    V = sum(comb(n, t) for t in range(r+1))
    assert len(loc) == U == sum(comb(n, j)*j**(j-1) for j in range(1, c+1))

    def send(x, y):
        return y ^ sum(1 << j for j, (i, vs) in enumerate(names)
                       if i & x and y & children[j] == children[j])

    def invert(x, z):
        y = z
        for j, (i, vs) in enumerate(names):
            if i & x and y & children[j] == children[j]:
                y ^= 1 << j
        assert send(x, y) == z
        return y

    # This uses two different target permutations.
    assert send(1, send(2, 0)) != send(2, send(1, 0))

    # Expand an arbitrary forest monomial by the unmodified query rule.
    def expand(mon):
        out = {(0, ())}
        used = 0
        for t in mon:
            i, vs = t
            L = labels[loc[t]]
            assert not used & L
            used |= L
            out = {(A | B, tuple(sorted(P + Q)))
                   for A, P in out for B, Q in ((0, (t,)), (i, vs))}
        return out

    scalar = {}
    coef = {}
    for W in range(N):
        right = set()
        residual = {(W, ())}

        def add(t):
            t = tuple(sorted(t))
            parity_change(right, t)
            residual.symmetric_difference_update(expand(t))

        if W.bit_count() > r:
            add([(i, ()) for i in bits(W)])
            for s in range(1, W.bit_count() - r):
                for A, P in sorted(residual):
                    if W.bit_count() - A.bit_count() == s:
                        i = A & -A
                        add([(i, P)] + [(t, ()) for t in bits(A ^ i)])
        # Build both answer tables with database columns expressed in the
        # Boolean monomial basis. Re-evaluate the saved right formula afresh.
        check = {(W, ())}
        for P in right:
            check.symmetric_difference_update(expand(P))
            m = sum(1 << loc[t] for t in P)
            scalar[m] = scalar.get(m, 0) ^ (1 << W)
        assert check == residual
        for A, P in residual:
            assert A.bit_count() <= r
            used = A
            for t in P:
                L = labels[loc[t]]
                assert not used & L
                used |= L
            assert used == W
            m = sum(1 << loc[t] for t in P)
            coef[A, m] = coef.get((A, m), 0) ^ (1 << W)
    print("n c r", n, c, r, "U", U, "downloads", V, 1,
          "binary bits", 2*U+V+1, "GF8 raw bits", 2*U+3*(V+1),
          "GF8 native words", 2*((U+2)//3)+V+1)
    print("right monomials", len(scalar), "left pairs", len(coef))
    rng = Random(1213+n+c)
    masks = range(1 << U) if not samples else [rng.getrandbits(U) for _ in range(samples)]
    db = [sha256(str(j).encode()).digest()[0] % 8 for j in range(N)]
    coeff = [reduce(xor, (db[j] for j in subs(S))) for S in range(N)]
    count = 0
    seen = False
    for y in masks:
        left = [0]*N
        for (A, m), v in coef.items():
            if y & m == m:
                left[A] ^= v
        for x in range(N):
            z = send(x, y)
            assert invert(x, z) == y
            L = reduce(xor, (left[A] for A in subs(x)))
            R = reduce(xor, (v for m, v in scalar.items() if z & m == m), 0)
            assert L ^ R == sum(1 << j for j in subs(x))
            count += N
            if not seen and x == 5:
                def contract(out):
                    return reduce(xor, (coeff[j] for j in range(N) if out >> j & 1), 0)
                a, b = contract(L), contract(R)
                assert a ^ b == db[x]
                print("sample x", x, "contractions", a, b, "record", db[x])
                seen = True
    print("basis checks", count, "sampled pads" if samples else "all pads")
    # For fixed y and pivot i, changing the target and pulling back the
    # right message can depend only on L(t) minus i in each changed cell.
    inspected = 0
    for y in [0, rng.getrandbits(U), rng.getrandbits(U)]:
        for I in bits(N-1):
            store = {}
            for x in range(N):
                if x & I:
                    continue
                z = send(x, y)
                y2 = invert(x | I, z)
                for j, S in enumerate(labels):
                    new = y2 >> j & 1
                    if not I & S:
                        assert new == (y >> j & 1)
                    else:
                        assert store.setdefault((j, x & S), new) == new
                    inspected += 1
    print("coupled coordinate checks", inspected, flush=True)


if __name__ == "__main__":
    test(3, 2, 0)
    test(4, 3, 50)
    test(7, 3, 5)
    print("PASS")
