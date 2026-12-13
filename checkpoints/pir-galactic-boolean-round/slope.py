"""Finite checks for SLOPE and FOLD. Run with python3 -B slope.py."""

from itertools import product
from math import comb
from random import Random

from packing import Field, add


def anf(values):
    a = values[:]
    for j in range((len(values)-1).bit_length()):
        for i in range(len(values)):
            if i >> j & 1:
                a[i] ^= a[i ^ (1 << j)]
    return a


def deg(values):
    return max((i.bit_count() for i, c in enumerate(anf(values)) if c), default=-1)


def bits(t):
    return [j for j in range(t.bit_length()) if t >> j & 1]


def normal(K, d):
    # Use the first d elements of one normal basis.
    for a in K.elements:
        b = [K.power(a, 1 << j) for j in range(K.b)]
        cs = [add(b[j] for j in bits(z)) for z in K.elements]
        if len(set(cs)) == K.q:
            return cs[:1 << d]
    raise AssertionError


def weights(K, S, e):
    # Equations in (6). Free variables set to zero.
    terms = [x for x in range(e+1) if x & e == x]
    mat = [[K.power(c, j) for c in S]+[int(j == e)] for j in terms]
    red = K.eliminate(mat, len(S))
    assert len(red) == len(terms)
    w = [0]*len(S)
    for row in red:
        w[next(i for i, x in enumerate(row) if x)] = row[-1]
    for row in mat:
        assert add(K.m[a][b] for a, b in zip(row, w)) == row[-1]
    return w


def check_construction(K, n, d, method):
    U = range(1 << n)
    S = normal(K, d)
    t = 0
    if method == "reciprocal":
        b = (n+K.b)//(K.b+1)
        t = b*d
        mask = (1 << b)-1
        den = [sum(1 << i for i in range(K.b)
                   if u >> (b*i) & mask) for u in U]
        num = [int(not (u >> (b*K.b))) for u in U]
        slope = [K.m[num[u]][K.inv[den[u]]] for u in U]
    elif method == "spread":
        t = max(d, (n+1)//2)
        ext = Field({2: 7, 3: 11, 4: 19, 5: 37}[t])
        lines = [[(u >> (n-t)) == ext.m[j][u % (1 << (n-t))]
                  for u in U] for j in range(len(S))]
        slope = [add(S[i] for i, line in enumerate(lines) if u and line[u])
                 for u in U]
    elif method == "normal":
        assert n == d
        t = d-1
        slope = S[:]
    else:
        raise AssertionError

    count, actual = 0, -1
    for e in K.elements:
        if not 1 <= e.bit_count() <= d:
            continue
        h = [K.power(x, e) for x in K.elements]
        w = weights(K, S, e)
        if method == "spread":
            co = [add(w[j] for j in range(len(S)) if lines[j][u]) for u in U]
        for y, beta in product(K.elements, repeat=2):
            right = []
            V = [beta ^ K.m[s][y] for s in slope]
            if method == "spread":
                a = [K.m[w[j]][h[beta ^ K.m[c][y]]] for j, c in enumerate(S)]
            for u in U:
                if method == "normal":
                    p = K.m[w[u]][h[V[u]]]
                    z = p ^ (h[y] if not u else 0)
                elif method == "spread":
                    p = K.m[co[u]][h[V[u]]]
                    z = add(a[j] for j in range(len(S)) if lines[j][u])
                else:
                    p = h[K.m[den[u]][V[u]]]
                    z = h[K.m[den[u]][beta] ^ K.m[num[u]][y]]
                assert p ^ z == (h[y] if not u else 0)
                right.append(z)
            actual = max(actual, deg(right))
            count += len(U)
    assert actual <= t
    print(method, "n,m,d", n, K.b, d, "actual,max", actual, t, "points", count)


def gf4_sweep(n):
    # Test all assignments of s on 2^n labels for d=m=2 using the
    # full 4-column Vandermonde transform on each (t+1)-face.
    # Equivalently for that exponent, ws^j, j=0..3, invert to
    # one function w*1[s=c] per color c; each must be delta+R_t.
    # Test general w, not necessarily supported on a spread.
    U = range(1 << n)
    K = Field(7)
    vinv = K.eliminate([[K.power(c, j) for c in K.elements]+[int(j == 3)]
                        for j in K.elements], 4)
    assert [row[-1] for row in vinv] == [1]*4
    for t in (n-2, n-1):
        good = []
        # Existence of a function supported on B that equals delta mod R_t.
        # A binary solution suffices because both equations and target are binary.
        # Compute upward closure of the supports of delta+R_t.
        supports = {mask for mask in range(1 << len(U))
                    if deg([((mask ^ 1) >> j) & 1 for j in U]) <= t}
        for j in U:
            supports |= {x | (1 << j) for x in supports}
        for assignment in product(range(4), repeat=len(U)):
            by_color = [0]*4
            for j, c in enumerate(assignment):
                by_color[c] |= 1 << j
            if all(x in supports for x in by_color):
                good.append(assignment)
        expected = 0 if t < n-1 else sum((-1)**j*comb(4, j)*(4-j)**len(U)
                                        for j in range(5))
        assert len(good) == expected
        print("all GF4 slopes n,t", n, t, "admissible", len(good), "of", 4**len(U))


def beta_grid(K, b):
    # coefficients as linear functionals on field value vectors
    return [[K.interpolate([int(x == i) for x in K.elements], K.elements)[j]
             for i in K.elements] for j in K.elements]


def fold(K, b):
    rng = Random(K.q*b)
    r = 1 << (b-1).bit_length()
    e = 2*r-1
    assert 0 < e-r and e < K.q
    qi = beta_grid(K, b)
    pts = list(product(K.elements, repeat=b))
    alphas = [a for a in pts if sum(a) == r]
    wrong = 0
    for trial in range(16):
        v = [rng.randrange(1, K.q) for _ in range(b)]
        table = {pt: rng.randrange(K.q) for pt in pts}
        if trial == 0:
            # The only total degree is e+q-1, hence the linear extraction misses it.
            table = {pt: K.m[K.power(pt[0], K.q-1)][K.power(pt[1], e)]
                     for pt in pts}

        def value(y, beta):
            return table[tuple(x ^ K.m[t][y] for x, t in zip(beta, v))]

        def coeff(j, beta):
            return add(K.m[value(y, beta)][qi[j][y]] for y in K.elements)

        def mixed(k, indices):
            res = 0
            cm = [coeff(e-k, pt) for pt in pts]
            for a in indices:
                w = 1
                for x, j in zip(v, a):
                    w = K.m[w][K.power(x, j)]
                for c, pt in zip(cm, pts):
                    f = w
                    for j, x in zip(a, pt):
                        f = K.m[f][qi[j][x]]
                    res ^= K.m[f][c]
            return res

        target = coeff(e, (0,)*b)
        assert mixed(r, alphas) == target
        naive = mixed(1, [a for a in pts if sum(a) == 1])
        if not trial:
            assert naive == 0 and target
        wrong += (target != naive)
    print("fold q,b,r,e", K.q, b, r, e, "exact checks", 16,
          "wrong first derivatives", wrong)


if __name__ == "__main__":
    for n in (2, 3):
        gf4_sweep(n)
    for modulus, n, d, method in [
        (19, 3, 3, "normal"), (37, 3, 3, "normal"),
        (19, 4, 2, "reciprocal"), (11, 8, 2, "reciprocal"),
        (7, 7, 2, "spread"), (11, 7, 3, "spread")]:
        check_construction(Field(modulus), n, d, method)
    for b in (2, 3):
        fold(Field(11), b)
