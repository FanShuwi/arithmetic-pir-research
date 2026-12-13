"""Prime fields. Check exact span sizes, both label counts and a block trace."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod, log2
from random import Random


def exps(m, h):
    if not m:
        yield ()
    else:
        for i in range(h+1):
            for w in exps(m-1, h-i):
                yield (i,)+w


def mon(q, m, h):
    return [tuple(prod(pow(x, a, q) for x, a in zip(pt, e)) % q
                  for e in exps(m, h)) for pt in product(range(q), repeat=m)]


def rank(q, vecs):
    rows = {}
    for v in vecs:
        for i in sorted(rows):
            if v[i]:
                v = tuple((x-v[i]*y) % q for x, y in zip(v, rows[i]))
        j = next((i for i, x in enumerate(v) if x), None)
        if j is not None:
            rows[j] = tuple(x*pow(v[j], -1, q) % q for x in v)
    return len(rows)


def lex(q, m, h, k):
    if k >= comb(m+h, h):
        return q**m
    # Rank k, one-based exponent number k+1.
    ans = 0
    for s in reversed(range(m)):
        for a in range(h+1):
            t = comb(s+h-a, h-a)
            if k < t:
                ans = q*ans+a
                h -= a
                break
            k -= t
    assert k == 0
    return ans


def spans():
    for q, m, h in ((2, 3, 1), (3, 2, 1), (3, 2, 2), (5, 1, 4), (2, 4, 1)):
        v = mon(q, m, h)
        best = [0]*(len(v[0])+1)
        for s in range(1 << len(v)):
            r = rank(q, [x for i, x in enumerate(v) if (s >> i) & 1])
            best[r] = max(best[r], s.bit_count())
        assert best == [lex(q, m, h, k) for k in range(len(best))]
        print("span", (q, m, h), best)


def powers(q, m, d, k, p):
    # Count equality between two independent k-fold sums.
    v = mon(q, m, d)
    counter = Counter(tuple(sum(t) % q for t in zip(*w)) for w in product(v, repeat=k))
    rate = F(sum(x*x for x in counter.values()), q**(m*2*k))
    half = comb(2*k, k)*F(lex(q, m, d//2, 2*k), q**m)**k
    split = (F(1, q**p) + F(lex(q, m-p, d-1, 2*k), q**(m-p)))**(2*k)
    assert rate <= min(half, split)
    print("closure", (q, m, d, k, p), "true", rate, "half", half, "split", split)


# Pairs represent a+b*w for w^2+w+1=0.
def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c-b*d


def inner(x, y):
    terms = [mul(z, (a-b, -b)) for z, (a, b) in zip(x, y)]
    return tuple(sum(c) for c in zip(*terms))


def trace_test():
    v = mon(3, 2, 2)
    rng = Random(163)
    # Each y has two equiprobable client tapes.
    edges = [(y, int(y == 0 and not t) or 2+(y+t) % 2,
              (2*y+y//3+t) % 3,
              [[rng.choice((-1, 1)) for j in range(2)] for i in range(2)])
             for y in range(9) for t in (0, 1)]
    left = Counter(a for y, a, b, C in edges)
    right = Counter(b for y, a, b, C in edges)
    kept = [(y, a, b, C) for y, a, b, C in edges
            if 9*sum(w == y and u == a for w, u, _, _ in edges) <= 3*left[a]
            and 9*sum(w == y and u == b for w, _, u, _ in edges) <= 3*right[b]]
    assert len(kept) == 17
    exact = 0
    for coeff in product(range(3), repeat=6):
        mat = [[(0, 0)]*6 for _ in range(8)]
        for y, a, b, C in kept:
            t = sum(x*z for x, z in zip(v[y], coeff)) % 3
            c, d = [(1, 0), (0, 1), (-1, -1)][t]
            for i, j in product((0, 1), repeat=2):
                u, w = mat[2*a+i][2*b+j]
                mat[2*a+i][2*b+j] = (u+c*C[i][j], w+d*C[i][j])
        # tr((TT*)^2) = squared Frobenius norm of TT*.
        assert all(r == 6 for r in right.values())
        for i, j in product(range(2, 8), repeat=2):
            c, d = inner(mat[i], mat[j])
            exact += F(c*c-c*d+d*d, 36*left[i//2]*left[j//2])
    exact /= 3**6
    walk = F(0)
    counts = Counter()
    for (y, a, b, C), (x, e, f, J), (z, g, h, K), (s, l, n, L) in product(kept, repeat=4):
        if b != f or e != g or h != n or a != l:
            continue
        counts["closed"] += 1
        if any((i-j+k-t) % 3 for i, j, k, t in zip(v[y], v[x], v[z], v[s])):
            continue
        counts["survive"] += 1
        numerator = sum(C[i][j]*J[k][j]*K[k][r]*L[i][r]
                        for i, j, k, r in product((0, 1), repeat=4))
        walk += F(numerator, left[a]*right[b]*left[e]*right[h])
    assert walk == exact
    print("block trace", len(kept), "of", len(edges), "edges, closed", counts["closed"],
          "survive", counts["survive"], "mean trace", walk)


def calibration():
    # For I_* <= 2 nu m ell/d. Test a possible H, L_A=L_B=q, nu=1.
    for m, d, q in [(80, 10, 257), (320, 20, 257), (1280, 40, 257), (5120, 80, 257)]:
        p = 3*m//d + 5
        tau = (p-4)*log2(q)
        dim = comb(m+d, d)
        t = comb(m-2*p+d-1, d-1)
        k = (t-1)//2
        # If log2(H)<=2k then H^(1/(2k))<=2.
        bound = 2*m*log2(q)/d/(tau-log2(2.718281828459045)) + 2/q**2
        assert 2*k < t and bound < 1
        print("leaky", (m, d), "log2 D %.3f" % log2(dim),
              "log2 log2 H > %.3f" % log2(2*k), "test %.5f" % bound)


if __name__ == "__main__":
    spans()
    for params in [(3, 3, 2, 2, 1), (5, 3, 4, 2, 1), (5, 4, 3, 1, 1),
                   (7, 3, 5, 2, 1), (11, 2, 7, 2, 1)]:
        powers(*params)
    trace_test()
    calibration()
