"""Finite verification for MARGINS.md and SPARSE-AXES.md. Python 3.10+."""
from itertools import combinations, product
from fractions import Fraction as F


def xor_update(A, a):
    if a in A:
        A.remove(a)
    else:
        A.add(a)


def add(x, y):
    return tuple((a+b) % 3 for a, b in zip(x, y, strict=True))


def solve_columns(cols, target):
    # Independent sparse column elimination in characteristic two.
    piv, number = {}, 0
    for label, r in cols:
        number += 1
        cert = {label}
        while r:
            p = r.bit_length()
            if p not in piv:
                piv[p] = (r, cert)
                break
            v, s = piv[p]
            r ^= v
            cert ^= s
    cert = set()
    while target:
        p = target.bit_length()
        if p not in piv:
            return None, len(piv), number
        v, s = piv[p]
        target ^= v
        cert ^= s
    return cert, len(piv), number


def margins(T, d):
    """Expansion of T in products of e_0 and e_x+e_0. A subset is
    represented by a tuple of (slot, nonzero value) pairs."""
    C = set()
    for t in T:
        assert len(t) == d
        idx = tuple((j, x) for j, x in enumerate(t) if any(x))
        for k in range(len(idx)+1):
            for m in combinations(idx, k):
                xor_update(C, m)
    return C


def fibre(S, h, d, strength):
    zero = (0,)*len(h)
    assert zero in S and any(h)
    ids = {(): 0}

    def cols():
        for b in product(sorted(S), repeat=d-1):
            z = h
            for x in b:
                z = tuple((a-c) % 3 for a, c in zip(z, x, strict=True))
            if z not in S:
                continue
            t = b+(z,)
            support = [(j, x) for j, x in enumerate(t) if any(x)]
            c = 1
            for k in range(1, strength+1):
                for m in combinations(support, k):
                    c |= 1 << ids.setdefault(m, len(ids))
            yield t, c
    T, rank, n = solve_columns(cols(), 1)
    if T is not None:
        verify = margins(T, d)
        assert () in verify and all(not m or len(m) > strength for m in verify)
        for t in T:
            total = zero
            for s in t:
                assert s in S
                total = add(total, s)
            assert total == h
        for J in combinations(range(d), strength):
            out = set()
            for t in T:
                xor_update(out, tuple(t[j] for j in J))
            assert out == {(zero,)*strength}
    return T, rank, n


def conic():
    normals = [(1, i, i*i % 3) for i in range(3)] + [(0, 0, 1)]

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y, strict=True)) % 3
    A = list(product(range(3), repeat=3))
    for triple in combinations(normals, 3):
        assert sum(all(dot(x, r) == 0 for r in triple) for x in A) == 1
    S = {x for x in A if any(dot(x, r) == 0 for r in normals)}
    sizes = []
    for h in A[1:]:
        T, rank, n = fibre(S, h, 3, 1)
        assert T
        sizes.append((rank, n, len(T)))
    print("conic", len(S), len(A), len(sizes), "rank/fibre/support",
          min(sizes), max(sizes))
    for h in sorted(set(A)-S):
        T, _, _ = fibre(S, h, 3, 1)
        return S, h, T


def enlarge(S, h, d, T, tables, old_width):
    """Return the new exact d-slot table. Old symbols are padded on the
    right, new ones on the left. 'tables' contains shorter old tables."""
    z = (0,)*len(h)
    old = (0,)*old_width
    K = {tuple(old+x for x in t) for t in T}
    C = margins(T, d)
    assert () in C
    C.remove(())
    count = 0
    for m in sorted(C):
        pos = dict(m)
        k = d-len(pos)
        if k == 0:
            continue
        assert k in tables
        for a in tables[k]:
            for r in range(len(m)+1):
                for select in combinations(pos, r):
                    it = iter(a)
                    t = tuple((old+pos[j] if j in select else old+z)
                              if j in pos else next(it)+z for j in range(d))
                    xor_update(K, t)
                    count += 1
    return K, count


def verify_array(T, d, h, sizes, axes):
    z = (0,)*len(h)
    assert sum(sizes) == len(h)
    good = {z}
    for j, S in enumerate(axes):
        left = sum(sizes[:j])
        good.update((0,)*left+x+(0,)*(len(h)-left-len(x)) for x in S)
    for t in T:
        assert len(t) == d
        assert all(x in good for x in t)
        s = z
        for x in t:
            s = add(s, x)
        # At least one required axis supplied by the slot sum.
        a = 0
        flag = False
        for n in sizes:
            flag |= s[a:a+n] == h[a:a+n]
            a += n
        assert flag
    for j in range(d):
        projected = set()
        for t in T:
            xor_update(projected, t[:j]+t[j+1:])
        assert projected == {(z,)*(d-1)}


def build():
    S, h, T = conic()
    G = {(0,), (1,), (2,)}
    one = {0: {()}, 1: {((1,),)}}
    K, count = enlarge(S, h, 3, T, one, 1)
    H = (1,)+h
    verify_array(K, 3, H, (1, 3), [G, S])
    print("two axes, three slots", H, len(K), "raw added", count)
    # Construct the 7-slot example with a full last axis.
    T7, rank, n = fibre(G, (1,), 7, 3)
    assert T7
    bad, _, _ = fibre(G, (1,), 7, 4)
    assert bad is None
    print("seven-slot fibre rank/size/support", rank, n, len(T7))
    T2, _, _ = fibre(S, h, 2, 0)
    assert T2
    table2, _ = enlarge(S, h, 2, T2, one, 1)
    tables = {1: {((1, 0, 0, 0),)}, 2: table2, 3: K}
    for d, tab in tables.items():
        verify_array(tab, d, H, (1, 3), [G, S])
    J, count = enlarge(G, (1,), 7, T7, tables, 4)
    verify_array(J, 7, H+(1,), (1, 3, 1), [G, S, G])
    print("three axes, seven slots", H+(1,), len(J), "raw added", count)
    return H, K


def mul(x, y):
    # F4, alpha^2=alpha+1
    return ((x & 1)*y) ^ ((x >> 1)*((y << 1) ^ (7 if y & 2 else 0)))


def ch(a, x):
    return (1, 2, 3)[sum(u*v for u, v in zip(a, x, strict=True)) % 3]


def functional(H, K):
    # Test the functions on 81^2 pairs per slot, with a forced
    # equality at the origin. Also test all slots at
    # all targets using the exact Fourier sum on the touched dimension.
    A = list(product(range(3), repeat=4))
    n = 0
    for j in range(3):
        P = {}
        for t in K:
            a = tuple((H[k]-sum(x[k] for x in t)) % 3 for k in range(4))
            assert a[0] == 0 or not any(a[1:])
            p = t[:j]+t[j+1:]
            P.setdefault(p, []).append((a, t[j]))
        for y in A:
            for p, pairs in P.items():
                r = 0
                for a, v in pairs:
                    r ^= mul(ch(a, y), ch(v, y))
                assert r == (0 if any(any(w) for w in p) else ch(H, y))
                n += 1
    # The remaining two slots are arbitrary. Evaluate one entire grid at
    # y=0. Common translations then give every y by character covariance.
    zz = (0,)*4
    assert ch(H, zz) == 1
    terms = tuple(K)
    for j in range(3):
        P = {}
        for t in terms:
            xor_update(P.setdefault(t[:j]+t[j+1:], set()), 1)
        active = [k for k, val in P.items() if val]
        for x, y in product(A, repeat=2):
            v = 0
            for a, b in active:
                v ^= mul(ch(a, x), ch(b, y))
            assert v == 1
    print("F4 collapsed coefficient tests", n, "grid at origin", 3*len(A)**2)


def thirteen():
    U, H = (0, 2, 3, 4, 5, 12), {0, 1, 4}
    rows = []
    for a in range(13):
        # Linear check of the two marginal equations, then a different
        # graph check using the connected component of zero.
        t, _, _ = solve_columns(
            (((s, z), (1 << i) | (1 << (6+j)))
             for i, s in enumerate(U) for j, z in enumerate(U)
             if (a-s-z) % 13 in H), 1 | (1 << 6))
        active = {(0, 0)}
        for _ in range(12):
            active |= {(1-k, z) for k, s in active for z in U if (a-s-z) % 13 in H}
        assert ((1, 0) in active) == (t is not None)
        if t is not None:
            rows.append(a)
    assert len(rows) == 11 and 2*(len(rows)-len(H)) > len(H)*(len(U)-1)
    print("C13", rows)


def ratio():
    for k, q, n in [(1, 3**5, 3**2), (3, 3**9, 3**3), (6, 3**15, 3**4)]:
        from math import comb
        d = 2**(k+1)-1
        # One plane is a lower bound, the union bound an upper bound.
        b = sum(comb(n, i)*(q**3-1)**i for i in range(k+1))
        s = (d+1)*q**2
        small = q**2-1
        u = 1+n*small
        g = comb(n, k)*(q**3-1-s)**k*(n-k)*small
        assert s < q**3-1
        print("parameter bound", k, d, q, n, "ratio in basis points >=", int(10000*F(g, b*u)))


if __name__ == "__main__":
    thirteen()
    H, K = build()
    functional(H, K)
    ratio()
