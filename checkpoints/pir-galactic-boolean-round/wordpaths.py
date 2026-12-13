"""Independent finite checks for WORDS and ONEPRODUCT. Pure Python 3."""
from itertools import combinations


def submasks(s):
    while s:
        yield s
        s = (s - 1) & s
    yield 0


def indices(s):
    return [i for i in range(s.bit_length()) if (s >> i) & 1]


def mobius(f):
    for j in range(len(f).bit_length() - 1):
        b = 1 << j
        for s in range(len(f)):
            if s & b:
                f[s] ^= f[s ^ b]


def rank_of_conditions(n, r, m, query):
    # P_R is arbitrary of degree <= r separately at each input seed R.
    # Eliminate ALL 2^m table bits of the scalar server. The other 2^n
    # columns refer to the ANF of the target f. No ansatz on the answers.
    piv = {}
    q = 1 << n
    high = [i for i in range(q) if i.bit_count() > r]
    for seed in range(1 << m):
        rows = [1 << (q + query(seed, x)) for x in range(q)]
        mobius(rows)
        for mask in high:
            v = rows[mask] ^ (1 << mask)
            while v:
                k = v.bit_length() - 1
                if k not in piv:
                    piv[k] = v
                    break
                v ^= piv[k]
    return [piv[j] for j in sorted(piv) if j < q]


def bilinear(n, op):
    q = 1 << n
    tab = [[op(a, x) << n for x in range(q)] for a in range(q)]
    return lambda seed, x: seed ^ x ^ tab[seed % q][x]


def graph_check():
    total = 0
    for n in (2, 3):
        edges = [(i, j) for i in range(n) for j in range(n) if i != j]
        for m in range(1 << len(edges)):
            E = [edges[j] for j in indices(m)]
            shift = bilinear(n, lambda a, x: sum(
                ((a >> i) & (x >> j) & 1) << k for k, (i, j) in enumerate(E)))
            for r in range(n):
                rel = rank_of_conditions(n, r, n + len(E), shift)
                bad = {s for s in range(1 << n) if any(
                    sum((i, j) in E for j in indices(s)) < 2 * (s.bit_count() - r) - 3
                    for i in indices(s))}
                assert len(rel) == len(bad)
                assert all(set(indices(v)) <= bad for v in rel)
                total += 1
    print("all graphs and caps n=2,3", total)


def toggle(d, x):
    d.symmetric_difference_update((x,))


def cycle_check():
    count = 0
    for k in range(1, 11):
        full = (1 << k) - 1
        for r in range(k):
            identity = set()
            for cuts in range(1, 1 << k):
                segments = []
                for i in indices(cuts):
                    s = 1
                    while not cuts >> ((i + s) % k) & 1:
                        s += 1
                    segments.append((i, s))
                if max(t for _, t in segments) > k - r:
                    continue
                # Substitute every mask word. Keep its entire seed variable or
                # take its last letter times the seed variable for its prefix.
                for take in range(1 << len(segments)):
                    masks, x = [], 0
                    for j, (i, t) in enumerate(segments):
                        if take >> j & 1:
                            x |= 1 << ((i + t - 1) % k)
                            t -= 1
                        if t:
                            masks.append((i, t))
                    toggle(identity, (tuple(sorted(masks)), x))
            assert {(a, x) for a, x in identity if x.bit_count() > r} == {((), full)}
            count += 1
    print("cycle identities through k=10", count)


def majority_terms(cells):
    L = len(cells)
    vals = [int(mask.bit_count() > L // 2) for mask in range(1 << L)]
    mobius(vals)
    return {frozenset(cells[i] for i in indices(m))
            for m, v in enumerate(vals) if v}


def flat(rows, slots, allowed, t):
    if not rows:
        return {frozenset()}
    i = rows[0]
    use = [j for j in slots if (i, j) in allowed]
    assert len(use) >= 2 * t + len(rows)
    poly, last = set(), set()
    for d in range(t + 1):
        sel = use[:2*d+1]
        maj = majority_terms([(i, j) for j in sel])
        rest = flat(rows[1:], [j for j in slots if j not in sel], allowed, t - d)
        for a in maj ^ last:
            for b in rest:
                toggle(poly, a | b)
        last = maj
    return poly


def graph_construction(n, r, E):
    # Variables v_ij are substituted as beta_ij + alpha_i u_j. Verify all
    # coefficients of degree > r in u, treating beta, alpha as actual bits.
    high = 0
    largest = 0
    full = (1 << n) - 1
    for S in range(1, full + 1):
        s = S.bit_count()
        if s <= r:
            continue
        for T in submasks(full ^ S):
            poly = flat(indices(T), indices(S), E, s-r-1)
            largest = max(largest, len(poly))
            expansion = set()
            for term in poly:
                cells = sorted(term)
                assert len({j for _, j in cells}) == len(cells)
                for mask in range(1 << len(cells)):
                    u, a, noise = S, 0, []
                    for h, (i, j) in enumerate(cells):
                        if mask >> h & 1:
                            noise.append((i, j))
                            u ^= 1 << j
                        else:
                            a |= 1 << i
                    if u.bit_count() > r:
                        toggle(expansion, (u, a, tuple(noise)))
            assert expansion == {(S, T, ())}
            high += 1
    print("sparse graph (n,r,edges), high split terms, largest polynomial",
          (n, r, len(E)), high, largest)


def mul(a, b, n):
    modulus = {2: 7, 3: 11, 4: 19, 5: 37}[n]
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a >> n:
            a ^= modulus
    return c


def power(a, k, n):
    for _ in range(k):
        a = mul(a, a, n)
    return a


def field_checks():
    for n in (2, 3, 4, 5):
        for r in sorted({0, (n-1)//2, n-2}):
            row = []
            for j in range(n):
                shift = bilinear(n, lambda a, x: mul(a, power(x, j, n), n))
                rel = rank_of_conditions(n, r, 2*n, shift)
                allowed = {s for s in range(1 << n)
                           if s.bit_count() <= r+1 or
                           (j and s.bit_count() == r+2 and
                            all(s >> ((i+j) % n) & 1 for i in indices(s)))}
                assert len(rel) == (1 << n) - len(allowed)
                row.append(len(allowed))
            print("one field product (n,r), solvable dimensions j=0,...,n-1",
                  (n, r), row)


if __name__ == "__main__":
    graph_check()
    cycle_check()
    for n, r in [(4, 1), (5, 2), (7, 3), (8, 5)]:
        degree = 2*(n-r) - 3
        graph_construction(n, r, {(i, (i+j) % n) for i in range(n)
                                   for j in range(1, degree+1)})
    field_checks()
