"""One PIR over 63 bits. Local letters and all database basis vectors are actual bits."""
from itertools import product, combinations, combinations_with_replacement
from functools import lru_cache
from math import comb

N = 63
E = (1, 2, 4, 8, 9, 16, 18, 32, 36)
H = (3, 6, 9, 12, 18, 21, 24, 33, 36, 42, 48)


def orbits(S):
    unseen = set(S)
    out = []
    while unseen:
        x = min(unseen)
        a = []
        while x not in a:
            a.append(x)
            unseen.remove(x)
            x = (2*x) % N
        assert x == a[0]
        out.append(tuple(a))
    return out


def gate(*args):
    r = (len(args)+1)//2
    assert len(args) == 2*r-1 and r & (r-1) == 0
    # Keep every occurrence before any cancellation.
    return tuple(sum(term, ()) for J in combinations(args, r) for term in product(*J))


def sums(poly):
    return {sum(m) % N for m in poly}


def covers(poly, t):
    return all((t-x) % N in H for x in sums(poly))


def certificates():
    leaf = {i: ((i,),) for i in E}
    tbl = {t: next(leaf[i] for i in E if covers(leaf[i], t)) for t in range(N)
           if any(covers(a, t) for a in leaf.values())}
    assert len(tbl) == 56
    for i, j, k in combinations_with_replacement(E, 3):
        p = gate(leaf[i], leaf[j], leaf[k])
        for t in set(range(N))-tbl.keys():
            if covers(p, t):
                tbl[t] = p
    assert len(tbl) == 57
    print("leaf and height-one ternary", 56, 57, "missing", sorted(set(range(N))-tbl.keys()))
    assert covers(gate(leaf[9], leaf[18], leaf[36]), 0)
    p = gate(leaf[2], leaf[8], gate(leaf[1], leaf[4], leaf[16]))
    print("target 31 formal weights", sorted(sums(p)))
    pp = gate(*(leaf[x] for x in (1, 1, 1, 4, 4, 4, 16)))
    print("target 31 alternative one seven-input gate", sorted(sums(pp)))
    for j in range(6):
        def double(r):
            return tuple(tuple((x << j) % N for x in term) for term in r)
        t = (31 << j) % N
        assert t not in tbl and covers(double(p), t) and covers(double(pp), t)
        tbl[t] = double(p)
    assert len(tbl) == N
    return tbl


# Binary field modulo z^6+z+1. Elements use polynomial basis.
def xtime(x):
    return (x << 1) ^ (67 if x & 32 else 0)


def powers():
    a = [1]
    for _ in range(N-1):
        a.append(xtime(a[-1]))
    assert set(a) == set(range(1, 64)) and xtime(a[-1]) == 1
    return a


w = powers()
lg = {v: i for i, v in enumerate(w)}


def mul(a, b):
    return 0 if not a or not b else w[(lg[a]+lg[b]) % N]


def xor_list(a):
    v = 0
    for x in a:
        v ^= x
    return v


def basis_value(k, j):
    return w[(k*j) % N]


@lru_cache(None)
def coordinates(k, length):
    basis = [basis_value(k, j) for j in range(length)]
    table = {xor_list(b for j, b in enumerate(basis) if c >> j & 1): c
             for c in range(1 << length)}
    assert len(table) == 1 << length
    assert {w[k*j % N] for j in range(N)} <= table.keys()
    return table


def form_queries():
    queries = [{}]
    for orbit in orbits(E):
        k, l = orbit[0], len(orbit)
        queries = [r | {e: x for e, x in zip(orbit, conjugates(v, l))}
                   for r in queries for v in coordinates(k, l)]
    return queries


def conjugates(x, l):
    y = x
    for _ in range(l):
        yield y
        y = mul(y, y)
    assert y == x


@lru_cache(None)
def vector(t, value):
    # Output the constant polynomial-basis bit for all 63 databases X=e_j.
    # 1/63 = 1 in the field.
    return sum((mul(w[(-j*t) % N], value) & 1) << j for j in range(N))


def reply(r, table):
    coeffs = {h: [] for h in H}
    for t, poly in table.items():
        for term in poly:
            value = 1
            for e in term:
                value = mul(value, r[e])
            coeffs[(t-sum(term)) % N].append((t, value))
    bits = []
    for orbit in orbits(H):
        for j in range(len(orbit)):
            bits.append(xor_list(vector(t, mul(basis_value(h, j), value))
                                 for h in orbit for t, value in coeffs[h]))
    return bits


def all_bits():
    table = certificates()
    Q = form_queries()
    def key(r):
        return tuple(r[e] for e in E)
    code = {key(r): i for i, r in enumerate(Q)}
    assert len(Q) == len(code) == 512
    answers = [reply(r, table) for r in Q]
    assert all(len(a) == 11 for a in answers)
    probes = 0
    for x in range(N):
        chosen = []
        for orbit in orbits(H):
            k, l = orbit[0], len(orbit)
            c = coordinates(k, l)[basis_value(k, x)]
            chosen.extend((c >> j) & 1 for j in range(l))
        shift = tuple(basis_value(e, x) for e in E)
        image = set()
        for q, r in enumerate(Q):
            u = code[tuple(i ^ j for i, j in zip(key(r), shift))]
            image.add(u)
            assert xor_list(a ^ b for b, a, d in zip(answers[u], answers[q], chosen) if d) == 1 << x
            probes += N
        assert len(image) == len(Q)
    print("query orbits", orbits(E), "answer orbits", orbits(H))
    print("all", N, "shifts are permutations of", len(Q), "seeds")
    print("scalar basis tests", probes, "bits", (9, 9, 11, 11), "total", 2*(len(E)+len(H)))


def checks():
    # Verify the formal flip coefficients, testing by survivor subset size.
    for j in range(1, 10):
        r = 1 << j
        assert all(comb(2*r-1-t, r-t) % 2 == (t == 0) for t in range(r))
    # Check the elementary small-sum assertion, including proper subgroups.
    for n in (5, 6, 8):
        sets = [frozenset(j for j in range(n) if i >> j & 1) for i in range(1, 1 << n)]
        hits = 0
        for a, b in product(sets, repeat=2):
            if 3*min(len(a), len(b)) <= 2*max(len(a), len(b)):
                continue
            d = {(i+j) % n for i in a for j in b}
            if 3*min(len(a), len(b)) > 2*len(d):
                h = {(i-j) % n for i in a for j in a}
                assert h == {(i-j) % n for i in b for j in b}
                assert {(i-j) % n for i in h for j in h} == h
                assert len(d) == len(h)
                hits += 1
        print("dense sum pairs mod", n, hits)


if __name__ == "__main__":
    all_bits()
    checks()
