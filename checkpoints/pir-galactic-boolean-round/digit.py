"""Small exact checks for DIGIT.md. Standard library, Python 3.10+."""
from itertools import product
from math import comb


def solve_basis(columns, p):
    # Basis made of original columns. Return its coordinates map on its span.
    pivots = {}
    B = []
    for vector in columns:
        v = list(vector)
        co = [0] * len(B) + [1]
        for i, (w, a) in pivots.items():
            f = v[i]
            v = [(x - f*y) % p for x, y in zip(v, w)]
            for j, y in enumerate(a):
                co[j] = (co[j] - f*y) % p
        if any(v):
            k = next(j for j, c in enumerate(v) if c)
            f = pow(v[k], -1, p)
            pivots[k] = ([f*x % p for x in v], [f*x % p for x in co])
            B.append(vector)

    def coord(vector):
        v = list(vector)
        out = [0] * len(B)
        for i, (w, a) in pivots.items():
            f = v[i]
            v = [(x - f*y) % p for x, y in zip(v, w)]
            for j, y in enumerate(a):
                out[j] = (out[j] + f*y) % p
        assert not any(v)
        return out
    return B, coord


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def matrix(L, Rcols, p, k, exhaustive=False):
    m = p**k
    r = len(L[0])
    H = [[dot(i, z) for z in Rcols] for i in L]
    D = [[x//m % p for x in row] for row in H]
    ind = [tuple(int(x % m == c) for x in col)
           for col in zip(*H) for c in range(m)]
    W, encode = solve_basis(ind, p)
    rows, _ = solve_basis(D, p)
    b = len(W)
    N = len(rows)
    if exhaustive:
        I = [D.index(row) for row in rows]
        # For each e_j solve rows * v_j = e_j.
        cols = list(zip(*rows))
        B, coeff = solve_basis(cols, p)
        assert len(B) == N
        pos = [cols.index(y) for y in B]
        pre = []
        for j in range(N):
            v = [0]*len(Rcols)
            for a, y in zip(pos, coeff([int(i == j) for i in range(N)])):
                v[a] = y
            pre.append(v)
        space = list(product(range(m*p), repeat=r))
        for i in I:
            assert {tuple((a+y) % (m*p) for a, y in zip(L[i], Y))
                    for Y in space} == set(space)
        cases = 0
        for X in product((0, 1), repeat=N):
            V = [dot(X, u) % p for u in zip(*pre)]
            for Y in space:
                E = [dot(Y, z) % (p*m) for z in Rcols]
                msg1 = encode([dot(V, [(a+x % m)//m
                                       for a, x in zip(E, row)]) % p
                               for row in H])
                for j, i in enumerate(I):
                    Q = tuple((y+c) % (p*m) for y, c in zip(Y, L[i]))
                    msg2 = dot(V, [(dot(Q, z) % (m*p))//m for z in Rcols]) % p
                    dec = (msg2-dot(msg1, [w[i] for w in W])) % p
                    assert dec == X[j]
                    cases += 1
        print("PIR p,k,r,b,N,cases", p, k, r, b, N, cases)
    return b, N


def cube(r):
    return list(product((0, 1), repeat=r))


def check_matrices():
    for r in range(1, 8):
        L = cube(r)
        cols = [tuple(-x for x in v) for v in L]
        b, N = matrix(L, cols, 2, 1, exhaustive=(r == 3))
        assert (b, N) == (r+1, r+comb(r, 2))
        assert N <= 1+r*b
        assert matrix(L, L, 2, 1) == (r+1, comb(r, 2))
    print("negative and positive dot product, r=1..7 OK")
    for p, k in [(2, 2), (3, 1)]:
        L = cube(2)
        c = [(x, y) for x in range(-3, 3) for y in range(-3, 3)]
        b, N = matrix(L, c, p, k, True)
        assert N <= 1+2*b


def column(w, mon):
    return sum(1 << x for x in range(1 << w) if x & mon == mon)


def all_quadratics(w):
    vs = [column(w, m) for m in range(1 << w) if m.bit_count() <= 2]
    f = 0
    yield f
    for i in range(1, 1 << len(vs)):
        f ^= vs[(i & -i).bit_length() - 1]
        yield f


def planes(w):
    # All affine planes, no multiplicity.
    return {sum(1 << (x ^ h) for h in (0, a, b, a ^ b))
            for a in range(1, 1 << w) for b in range(a+1, 1 << w)
            for x in range(1 << w)}


def cover_test(w):
    pls = list(planes(w))
    fails = total = 0
    for A in all_quadratics(w):
        parity = 0
        for u in pls:
            if u & A == u:
                parity ^= u
        total += 1
        fails += int(parity != A)
    print("affine planes: n,planes,quadratics,failures", w, len(pls), total, fails)
    if w == 5:
        assert fails == 0
    if w == 4:
        A = column(w, 0) ^ column(w, 3) ^ column(w, 12)
        at_origin = sum(1 for u in pls if u & A == u and u & 1)
        assert at_origin == 6 and fails > 0
        print("threshold example weight,planes through origin", A.bit_count(), at_origin)


def degree(F):
    f = list(F)
    for j in range(len(f).bit_length()-1):
        b = 1 << j
        for x in range(len(f)):
            if x & b:
                f[x] ^= f[x ^ b]
    return max(x.bit_count() for x, v in enumerate(f) if v)


def rational_restriction(w):
    # P = (sum of disjoint pair products)/2, integral only on A.
    P2 = [sum((x >> j & 3) == 3 for j in range(0, w, 2))
          for x in range(1 << w)]
    A = [int(y % 2 == 0) for y in P2]
    F = [(y//2) % 2 if a else 0 for y, a in zip(P2, A)]
    top = [(y//2) % 2 for y in P2]
    transformed = list(P2)
    for j in range(w):
        for x in range(1 << w):
            if not x >> j & 1:
                y = x ^ (1 << j)
                a, b = transformed[x], transformed[y]
                transformed[x], transformed[y] = a+b, a-b
    R = sum(y != 0 for y in transformed)
    h = R.bit_length()-1
    t = degree(A)
    J = h + sum((t-j)*comb(h, j) for j in range(min(h+1, t)))
    assert degree(F) <= J and degree(top) <= J
    print("w,R,t,J,deg(restricted),deg(next)", w, R, t, J, degree(F), degree(top))


if __name__ == "__main__":
    check_matrices()
    for dimension in (4, 5):
        cover_test(dimension)
    for dimension in (10, 12, 16):
        rational_restriction(dimension)
