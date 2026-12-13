"""Exact masks over F_4096, and a finite certificate for unbounded-height formulas."""
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
from functools import lru_cache

n = 105
E = (7, 14, 15, 28, 30, 56, 60)
H = (7, 14, 15, 21, 28, 30, 35, 42, 56, 60, 63, 70, 84)
roots = [frozenset((i-h) % n for h in H) for i in range(n)]


def packets():
    # A short candidate certificate. Nothing from the original search is needed.
    def add(a, b):
        return frozenset((x+y) % n for x in a for y in b)

    bank = [frozenset([e]) for e in E]
    for _ in range(2):
        found = set()
        for a, b, c in combinations(bank, 3):
            u = add(a, b) | add(a, c) | add(b, c)
            if (len(u) <= len(H) and not any(v <= u for v in bank)
                    and any(u <= S for S in roots)):
                found.add(u)
        bank += sorted([v for v in found if not any(w < v for w in found)],
                       key=lambda u: tuple(sorted(u)))
    print("bank by cardinality", sorted(Counter(map(len, bank)).items()))
    assert sorted(Counter(map(len, bank)).items()) == [(1, 7), (3, 35), (7, 4)]
    covered = [t for t, S in enumerate(roots) if any(v <= S for v in bank)]
    assert len(covered) == 63 and 1 not in covered
    pairs = [(i, j, add(a, bank[j])) for i, a in enumerate(bank) for j in range(i+1)]
    tests = 0
    for S in roots:
        # Exhaust all subsets, using local bit numbers. All checks include loops.
        ix = {w: 1 << i for i, w in enumerate(sorted(S))}
        subset = lambda U: sum(ix[w] for w in U)
        contain = [subset(v) for v in bank if v <= S]
        e = [(i, j, subset(v)) for i, j, v in pairs if v <= S]
        for mask in range(1 << len(S)):
            if any((mask & v) == v for v in contain):
                continue
            tests += 1
            adj = {}
            for i, j, w in e:
                if (w & mask) == w:
                    adj.setdefault(i, []).append(j)
                    adj.setdefault(j, []).append(i)
            color = {}
            for i in adj:
                if i in color:
                    continue
                color[i] = 0
                stack = [i]
                while stack:
                    j = stack.pop()
                    for k in adj[j]:
                        if k not in color:
                            color[k] = 1-color[j]
                            stack.append(k)
                        else:
                            assert color[k] != color[j]
    print("root subsets", n << len(H), "bipartite tests", tests, "formal", len(covered))
    return set(covered)


def solve(E, H, moduli, degree=None):
    """All squarefree survivors, by ordinary binary elimination at each target."""
    u = len(E)
    if degree is None:
        degree = u
    if isinstance(moduli, int):
        v = [(x,) for x in E]
        basis = [(h,) for h in H]
        moduli = (moduli,)
    else:
        v = E
        basis = H
    def plus(x, y):
        return tuple((a+b) % m for a, b, m in zip(x, y, moduli))

    columns = {}
    for d in range(1, degree+1):
        for f in combinations(range(u), d):
            w = tuple(sum(v[i][j] for i in f) % m for j, m in enumerate(moduli))
            mask = sum(1 << j for j in f)
            # Difference P(Z+1)+P(Z), one row for each strict subset.
            t, col = (mask-1) & mask, 1
            while t:
                col |= 1 << t
                t = (t-1) & mask
            for h in basis:
                columns.setdefault(plus(w, h), []).append((col, 1 << mask))
    cert = {}
    for t, rows in columns.items():
        pivot = {}
        for x, expr in rows:
            while x and x != 1:
                j = x.bit_length()-1
                if j not in pivot:
                    pivot[j] = (x, expr)
                    break
                x, expr = x ^ pivot[j][0], expr ^ pivot[j][1]
            if x == 1:
                key = t[0] if len(moduli) == 1 else t
                cert[key] = tuple(tuple(E[i] for i in range(u) if (s >> i) & 1)
                                  for s in range(1, 1 << u) if (expr >> s) & 1)
                break
    return cert


def criterion(widths, profiles, w):
    if not any(w):
        return any(tuple(k//2 if i == j else 0 for j in range(len(w))) in profiles
                   for i, k in enumerate(widths))
    full = profiles | {tuple(0 for _ in w)}
    return all(s in full or tuple(x-y for x, y in zip(w, s)) in full
               for s in product(*(range(x+1) for x in w)))


def families():
    cases = 0
    for widths in [(3, 2), (3, 3), (4, 2), (2, 2, 2), (3, 2, 2)]:
        m = tuple((1 << k)-1 for k in widths)
        coords = list(product(*(range(x) for x in m)))
        profile = {x: tuple(t.bit_count() for t in x) for x in coords}
        units = {x for x in coords if sum(profile[x]) == 1}
        thresholds = list(product(*(range(k) for k in widths)))
        # Every unordered pair of rectangular weight bounds, plus the units.
        fams = set()
        for a, b in combinations_with_replacement(thresholds, 2):
            P = {x for x in thresholds if 0 < sum(x) and
                 (sum(x) == 1 or any(all(i <= j for i, j in zip(x, y)) for y in (a, b)))}
            fams.add(frozenset(P))
        for P in fams:
            for zero in (False, True):
                prof = set(P)
                if zero:
                    prof.add(tuple(0 for _ in m))
                H0 = [v for v in coords if profile[v] in prof]
                got = solve(sorted(units), H0, m)
                pred = {i for i in coords if criterion(widths, prof, profile[i])}
                assert pred == got.keys(), (widths, prof, set(got)^pred)
                cases += len(coords)
        print("profiles", widths, 2*len(fams))
    print("weight tests", cases)


def example():
    certs = [solve(E, H, n, d) for d in range(1, 8)]
    print("frequencies by degree", [len(t) for t in certs])
    assert list(map(len, certs)) == [50, 63, 75, 75, 75, 75, 75]
    assert certs[1].keys() == packets()
    target = {k: v for k, v in certs[2].items()}
    # A seven-term cubic for t=1, separated from every formal odd tree.
    a, b, c, d = 7, 28, 56, 15
    poly = ((a, d), (b, d), (c, d), *combinations((a, b, c, d), 3))
    extra = set()
    for j in range(12):
        x = (1 << j) % n
        extra.add(x)
        target[x] = tuple(tuple((e << j) % n for e in term) for term in poly)
    assert extra == set(certs[2])-set(certs[1])
    assert set(target) == {(7*i+15*j) % n for i in range(15) for j in range(7)
                           if min(i.bit_count(), j.bit_count()) <= 1}
    print("extra", sorted(extra))
    print("cubic t=1 residues", [(1-sum(t)) % n for t in poly])
    for x, Q in target.items():
        assert all((x-sum(term)) % n in H for term in Q)
        residual = Counter(tuple(sorted(v)) for term in Q for j in range(len(term))
                           for v in combinations(term, j))
        assert [v for v, c in residual.items() if c % 2] == [()]
    return target

# F_4096. Store vectors as twelve polynomial-basis bits.
power, lg = [], {}
v = 1
for i in range(4095):
    assert v not in lg
    power.append(v)
    lg[v] = i
    v = (v << 1) ^ (0x1053 if v & 2048 else 0)
assert v == 1


def mul(a, b):
    if a and b:
        return power[(lg[a]+lg[b]) % 4095]
    return 0


def char(t, x):
    return power[39*((t*x) % n)]


def xor_all(t):
    z = 0
    for x in t:
        z ^= x
    return z


def invert(T):
    m = len(T)
    G = [[char(t, x) for t in T]+[int(x == j) for j in range(m)] for x in range(m)]
    for j in range(m):
        i = next(i for i in range(j, m) if G[i][j])
        G[j], G[i] = G[i], G[j]
        y = power[(-lg[G[j][j]]) % 4095]
        G[j] = [mul(y, z) for z in G[j]]
        for i in range(m):
            if i != j and G[i][j]:
                y = G[i][j]
                G[i] = [x ^ mul(y, z) for x, z in zip(G[i], G[j])]
    return {t: G[i][m:] for i, t in enumerate(T)}


def orbits(S):
    left = set(S)
    while left:
        y = min(left)
        orb = []
        while y not in orb:
            left.remove(y)
            orb.append(y)
            y = 2*y % n
        assert y == orb[0]
        yield tuple(orb)


@lru_cache(None)
def subfield(orb):
    v = [char(orb[0], i) for i in range(len(orb))]
    key = {xor_all(y for j, y in enumerate(v) if x >> j & 1): x
           for x in range(1 << len(v))}
    assert len(key) == 1 << len(orb)
    assert all(char(orb[0], x) in key for x in range(n))
    return key


def addresses():
    queries = [{}]
    for orb in orbits(E):
        additions = []
        for val in subfield(orb):
            x = val
            row = {}
            for e in orb:
                row[e] = x
                x = mul(x, x)
            assert x == val
            additions.append(row)
        queries = [q | r for q, r in product(queries, additions)]
    return queries


def transcript_test(P):
    nbits = len(P)
    coeffs = invert(sorted(P))

    @lru_cache(None)
    def row(t, z):
        return sum((mul(x, z) & 1) << j for j, x in enumerate(coeffs[t]))

    def reply(r):
        ex = {h: [] for h in H}
        for t, poly in P.items():
            for term in poly:
                z = 1
                for j in term:
                    z = mul(z, r[j])
                ex[(t-sum(term)) % n].append((t, z))
        return [xor_all(row(t, mul(z, char(h, j))) for h in orb for t, z in ex[h])
                for orb in orbits(H) for j in range(len(orb))]

    queries = addresses()
    answers = {tuple(q[e] for e in E): reply(q) for q in queries}
    assert len(answers) == 128 and all(len(v) == 13 for v in answers.values())
    checks = 0
    for x in range(nbits):
        choice = []
        for orb in orbits(H):
            b = subfield(orb)[char(orb[0], x)]
            choice.extend((b >> j) & 1 for j in range(len(orb)))
        delta = [char(e, x) for e in E]
        image = set()
        for a, f in answers.items():
            b = tuple(y ^ z for y, z in zip(a, delta))
            image.add(b)
            assert xor_all(u ^ v for u, v, c in zip(f, answers[b], choice) if c) == 1 << x
            checks += nbits
        assert image == answers.keys()
    print("query orbits", list(orbits(E)))
    print("reply orbits", list(orbits(H)))
    print("basis tests", checks, "permutations", nbits, "database bits", nbits,
          "widths", (7, 7, 13, 13), "total", 40)


if __name__ == "__main__":
    transcript_test(example())
    families()
