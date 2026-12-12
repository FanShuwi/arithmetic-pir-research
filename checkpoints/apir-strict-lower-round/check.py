"""Exact checks for the strict-model lower-bound notes. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def solve(rows):
    n = len(rows)
    a = [list(map(F, row)) for row in rows]
    for j in range(n):
        i = next(i for i in range(j, n) if a[i][j])
        a[j], a[i] = a[i], a[j]
        a[j] = [x / a[j][j] for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x - a[i][j]*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def jets(n, h, t):
    return [comb(n, j)*t**(n-j) if j <= n else 0 for j in range(h+1)]


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def hermite():
    tests = 0
    for D in range(10):
        for l in range(D+1):
            r = D-l
            for t in [1, -1]:
                # Unknown weights for A jets at 0, B jets at t.
                # B = e-A. Require e=0,A=T^n and e=1,A=0.
                constraints = [jets(n, l, 0) + [-x for x in jets(n, r, t)] + [0]
                               for n in range(D+1)]
                constraints.append([0]*(l+1)+jets(0, r, t)+[1])
                w = solve(constraints)
                assert all(dot(w, c[:-1]) == c[-1] for c in constraints)
                # A=z^D times Laurent rows, slid by H -> H+zTv:
                # a generic coefficient modulo z^(D+1) has T-degree <=D.
                # Test simultaneous vector coordinates at every order.
                for j in range(D+1):
                    a = [(-1)**n * (n+2*j+1) for n in range(j+1)]
                    e = int(j == D)
                    b = [e-a[0]] + [-x for x in a[1:]]
                    u = [dot(a, [jets(n,l,0)[s] for n in range(j+1)])
                         for s in range(l+1)]
                    v = [dot(b, [jets(n,r,t)[s] for n in range(j+1)])
                         for s in range(r+1)]
                    assert dot(w, u+v) == e
                tests += 1
    # In characteristic 2, A=T^2, B=1-T^2 defeat 1+1 at nodes 0,1.
    assert jets(2,1,0) == [0,0]
    assert [(x-y)%2 for x,y in zip(jets(0,1,1), jets(2,1,1))] == [0,0]
    print("Two-point interpolation over Q: splits & orientations", tests,
          "D=0..9; characteristic-two failure at D=2 confirmed")
    for D in (1, 2, 4):
        constraints = [jets(n, D-1, 0)+jets(n, D-1, 1)+[int(n == 2*D-1)]
                       for n in range(2*D)]
        w = solve(constraints)
        assert all(x.denominator == 1 for x in w)
        assert all(dot(w, c[:-1]) == c[-1] for c in constraints)
        assert [int(x)%2 for x in w] == ([0]*(D-1)+[1])*2
        print("Integer top-coefficient weights D =", D, list(map(int, w)))


def pinned():
    # Nonuniform physical law, two seed bits, three cube bits.
    # This deliberately uses k below the theorem's generous cap.
    query = (1, 0, 0, 0)
    total = 0
    means = []
    for anchor in range(4):
        pairs = Counter()
        individual = Counter()
        tv = F(0)
        for M in product(range(4), repeat=3):
            b = [anchor]
            for v in M:
                b += [x^v for x in b]
            assert b[0] == anchor
            for y in range(1,8):
                individual[y,b[y]] += 1
                for u in range(1,y):
                    pairs[u,y,b[u],b[y]] += 1
            tv += abs(F(sum(query[x] for x in b),8)-F(1,4))
            total += 1
        assert len(individual) == 7*4 and set(individual.values()) == {16}
        assert len(pairs) == 21*16 and set(pairs.values()) == {4}
        assert tv/64 <= F(1,8)+F(1,4)
        means.append(str(tv/64))
    print("Pinned maps", total, "non-origin pair laws exact; mean TV by pin", means)


def span(xs):
    B = {}
    for x in xs:
        while x:
            j = x.bit_length()-1
            if j not in B:
                B[j] = x
                break
            x ^= B[j]
    return list(B.values())


def anf_degree(f):
    f = list(f)
    for j in range((len(f)-1).bit_length()):
        h = 1 << j
        for x in range(len(f)):
            if x & h:
                f[x] ^= f[x^h]
    return max((x.bit_count() for x,c in enumerate(f) if c), default=0)


def cubic(m=7):
    triples = list(combinations(range(m),3))
    labels = [sum(1<<j for j in B) for B in triples]
    seeds = list(range(1<<m))

    def bank(q):
        value = 0
        g = [0]*m
        for k, B in enumerate(triples):
            value |= int(q & labels[k] == labels[k]) << k
            for j in B:
                T = labels[k] ^ (1<<j)
                g[j] |= int(q & T == T) << k
        return g+[value]

    banks = [bank(q) for q in seeds]
    ranks = set()
    growth_tests = 0
    for i, I in enumerate(triples):
        assert sorted(q ^ labels[i] for q in seeds) == seeds
        selected = []
        for q in seeds:
            w = q ^ labels[i]
            a = b = 0
            for j in I:
                a ^= banks[q][j]
                b ^= banks[w][j]
            assert a ^ b == 1<<i
            selected.append(a)
        assert anf_degree(selected) == 2
        # Pin at the common right query zero. A surjective pinned
        # cube with extra unused input bits has the same value space.
        assert selected[labels[i]] == 1<<i
        W = span(selected)
        ranks.add(len(W))
        S = []
        for q in (0, 3, 10, 25, 60, 97):
            SW = span(S+W)
            if len(SW) > len(S):
                # Intersection grows exactly when the rank formula grows.
                increases = sum(
                    len(span(S+U)) - len(span(SW+U)) > len(S) - len(SW)
                    for U in banks)
                assert increases*4 >= len(seeds)
                growth_tests += 1
            S = span(S+banks[q])
    print("F2 cubic, widths", (m,m,m+1,m+1), "targets", len(triples),
          "whole edges", len(triples)*len(seeds), "ANF 2; share span dimensions",
          sorted(ranks), "strict growth tests", growth_tests)
    # Independently compute integer products at both translated addresses.
    terms = 0
    for q in product(range(-1,2), repeat=4):
        for I in combinations(range(4),3):
            for B in combinations(range(4),3):
                a,b,c = B
                def f(t):
                    x = [q[j]+t*(j in I) for j in range(4)]
                    return x[a]*x[b]*x[c], ((a in I)*x[b]*x[c] +
                            (b in I)*x[a]*x[c]+(c in I)*x[a]*x[b])
                v,d = f(0)
                w,e = f(1)
                assert d+e-2*(w-v) == int(B==I)
                terms += 1
    print("Cubic signed integer column identities", terms)


def wrapper():
    # Mask a real length-three inner product by a one-hot auxiliary block.
    m, K, D = 3, 8, 2
    seeds = list(product(range(1<<m), range(K)))
    right = Counter(q for q,_ in seeds)
    tests = 0
    for i in range(m):
        assert Counter(q^(1<<i) for q,_ in seeds) == right
        forced = 0
        for q,j in seeds:
            w = q ^ (1<<i)
            # Check every possible pair of coefficients on the two
            # physical primary rows. Auxiliary corrections are forced.
            options = [(a,b) for a,b in product(range(2),repeat=2)
                       if (a*q) ^ (b*w) == 1<<i]
            assert (1,1) in options
            if w != 1<<i:
                assert all(a == 1 for a,b in options)
                forced += 1
            for a,b in options:
                left = a*(q | (1<<(m+j)))
                assert left ^ (b*w) ^ (a<<(m+j)) == 1<<i
                tests += 1
        assert F(forced,len(seeds)) == F(7,8)
        assert F(1,K)+F(1,2**(D+3)) < F(1,2**D)
    print("Wrapper all decompositions", tests, "forced mass 7/8, "
          "each auxiliary coordinate supported on at most 1/8, D=2 threshold 1/4")


if __name__ == "__main__":
    hermite()
    pinned()
    cubic()
    wrapper()
