"""Point-line lifting, differential constraints and a ternary 2-server PIR."""
from itertools import combinations, combinations_with_replacement, product
from math import prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(v, p):
    s = pow(next(z for z in v if z % p), -1, p)
    return tuple(z*s % p for z in v)


def frame(p):
    return [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]


def chain(p):
    pts = frame(p)
    def add(v):
        z = norm(v, p)
        if z not in pts:
            pts.append(z)
    add((0, 1, 1))
    add((1, 0, 1))
    def plus(a, b):
        add((a, 1, 1))
        add((b, -1, 0))
        add((a+b, 0, 1))
        return a+b
    a = 1
    for bit in bin(p)[3:]:
        a = plus(a, a)
        if bit == "1":
            a = plus(a, 1)
    assert a == p
    return pts


def dual(B, p):
    # V has N-3 rows. Its i-th column is V[i].
    return [tuple((-B[j][i] if i < 3 else int(i == j)) % p
                  for j in range(3, len(B))) for i in range(len(B))]


def lines(B, p):
    return sorted({norm((x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2],
                         x[0]*y[1]-x[1]*y[0]), p)
                   for x, y in combinations(B, 2)})


def add_scaled(v, r, d, p):
    for k, f in r.items():
        v[k] = (v.get(k, 0)+d*f) % p
        if not v[k]:
            del v[k]


def push(rows, eq, p, combination=None):
    v = {k: f % p for k, f in eq.items() if f % p}
    while v:
        i = max(v)
        if i not in rows:
            a = pow(v[i], -1, p)
            rows[i] = ({k: f*a % p for k, f in v.items()},
                       {k: f*a % p for k, f in (combination or {}).items()})
            return True
        d = -v[i]
        add_scaled(v, rows[i][0], d, p)
        if combination is not None:
            add_scaled(combination, rows[i][1], d, p)
    return False


def obstruction(B, p):
    N = len(B)
    H = lines(B, p)
    rows = {}
    count = 0
    for l, h in enumerate(H):
        for i, x in enumerate(B):
            if dot(h, x) % p:
                continue
            count += 1
            eq = {3*i+s: h[s] for s in range(3)}
            eq.update({3*(N+l)+s: x[s] for s in range(3)})
            eq[-1] = dot(h, x)//p
            push(rows, eq, p, {(l, i): 1})
    if -1 not in rows:
        return None
    C = [[rows[-1][1].get((l, i), 0) for i in range(N)] for l in range(len(H))]
    for l, h in enumerate(H):
        assert all(not z or dot(h, B[i]) % p == 0 for i, z in enumerate(C[l]))
        assert all(dot(C[l], x) % p == 0 for x in zip(*B))
    for c in zip(*C):
        assert all(dot(c, x) % p == 0 for x in zip(*H))
    assert sum(C[l][i]*(dot(h, x)//p) for l, h in enumerate(H)
               for i, x in enumerate(B)) % p == 1
    return [(h, c[3:]) for h, c in zip(H, C) if any(c)]


def phi(a, y, p):
    pp = p*p
    t = pow(dot(a, y), p, pp)-sum(pow(x*z, p, pp) for x, z in zip(a, y))
    assert not t % p
    return t//p % p


def value(stress, y, p):
    out = [0]*3
    for h, a in stress:
        z = phi(a, y, p)
        for s in range(3):
            out[s] += h[s]*z
    return tuple(t % p for t in out)


def direct(B, p):
    # Dimension of the output of the full p-form kernel, without stresses.
    V = dual(B, p)
    u = len(V[0])
    terms = list(combinations_with_replacement(range(u), p))
    cols = list(product(range(3), terms))
    rows, outs = {}, []
    for x, v in zip(B, V):
        deriv = {}
        ev = {}
        for k, (s, T) in enumerate(cols):
            if x[s] == 0:
                continue
            ev[k] = x[s]*prod(v[t] for t in T)
            for j, t in enumerate(T):
                if v[t]:
                    a = deriv.setdefault(T[:j]+T[j+1:], {})
                    a[k] = a.get(k, 0)+x[s]*v[t]
        for eq in deriv.values():
            push(rows, eq, p)
        outs.append(ev)
    return sum(push(rows, eq, p) for eq in outs)


def build(B, p, report=False):
    V, N = dual(B, p), len(B)
    stress = obstruction(B, p)
    rows, sel = {}, []
    for s, t in product(range(3), range(N-3)):
        col = {i: B[i][s]*V[i][t] for i in range(N)}
        if push(rows, col, p, {len(sel): 1}):
            sel.append((s, t))
    assert len(sel) == N-1
    if stress is None:
        return None
    z = [dot(x, value(stress, v, p)) % p for x, v in zip(B, V)]
    assert sum(z) % p == 1
    assert push(rows, dict(enumerate(z)), p, {N-1: 1})
    if report:
        print("prime", p, "points", N, "directions", N-3, "used lines", len(stress),
              "sum", sum(z) % p)
    return V, sel, stress, rows


def ternary():
    p = 3
    B = chain(p)
    V, sel, stress, rows = build(B, p)
    N = len(B)
    seeds = list(product(range(p), repeat=N-3))
    index = {x: j for j, x in enumerate(seeds)}
    shifted = [[index[tuple((y+a) % p for y, a in zip(z, v))] for z in seeds] for v in V]
    assert all(len(set(s)) == len(seeds) for s in shifted)
    F = [value(stress, z, p) for z in seeds]
    cols = [[(t, j) for j, (s, t) in enumerate(sel) if s == k] for k in range(3)]
    count = 0
    for db in range(1 << N):
        coeff = {}
        eq = {i: 1 for i in range(N) if db >> i & 1}
        assert not push(rows, eq, p, coeff)
        # push subtracted the pivots, so these are negatives of the encoding weights.
        c = [-coeff.get(k, 0) % p for k in range(N)]
        table = [tuple((c[-1]*f[k]+sum(y[t]*c[j] for t, j in cols[k])) % p
                       for k in range(3)) for y, f in zip(seeds, F)]
        for i, x in enumerate(B):
            left = [dot(x, z) % p for z in table]
            assert all((left[j]-left[l]) % p == (db >> i & 1)
                       for l, j in enumerate(shifted[i]))
            count += len(left)
    print("all ternary-query decodes on binary databases:", count)


def subconfigs():
    p = 3
    candidates = (norm(x, p) for x in product(range(p), repeat=3) if any(x))
    rest = sorted(set(candidates)-set(frame(p)))
    hist = {}
    for mask in range(1 << len(rest)):
        B = frame(p)+[v for j, v in enumerate(rest) if mask >> j & 1]
        ok = build(B, p) is not None
        key = (len(B), ok)
        hist[key] = hist.get(key, 0)+1
        assert direct(B, p) == len(B)-1+ok
    print("ternary frame subsets by (points, full):", sorted(hist.items()))


if __name__ == "__main__":
    for p in [3, 5, 7, 11, 17, 31, 127, 257, 1009, 65537]:
        assert build(chain(p), p, True) is not None
    ternary()
    subconfigs()
