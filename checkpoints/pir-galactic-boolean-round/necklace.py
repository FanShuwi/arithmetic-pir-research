"""Signed-power masks. Python >=3.10. No packages or external files."""
from collections import Counter, deque
from math import comb


def distances(m, E):
    parent = {0: ()}
    q = deque([0])
    while q:
        t = q.popleft()
        for e in E:
            j = (t + e) % m
            if j not in parent:
                parent[j] = parent[t] + (e,)
                q.append(j)
    assert len(parent) == m
    return parent


def pack(n, sign, t):
    if not t:
        return [], False
    d = t if sign < 0 else t - 1
    bits = [(d >> i) & 1 for i in range(n)]
    adj = [a != b for a, b in zip(bits, bits[1:] + [bits[0] ^ (sign > 0)])]
    if all(adj):
        return list(range(0, n - 1, 2)), bool(n % 2)
    start = (adj.index(False) + 1) % n
    ret = []
    i = 0
    while i < n:
        j = (start + i) % n
        if adj[j]:
            ret.append(j)
            i += 2
        else:
            i += 1
    return ret, False


def subsets(m, keys):
    z = 1
    mask = (1 << m) - 1
    for k in sorted(keys):
        k %= m
        z |= ((z << k) & mask) | (z >> (m - k))
    return z


def check(n, sign):
    m = (1 << n) + sign
    E = tuple(s * (1 << i) for i in range(n) for s in (1, -1))
    reps = distances(m, E)
    hist = Counter(map(len, reps.values()))
    dmax = (n + (sign > 0)) // 2
    assert max(hist) == dmax
    for j in range(dmax):
        assert hist[j] == (1 << j) * n * comb(n-j, j) // (n-j)
    if sign > 0 and n % 2:
        assert hist[dmax] == 2
    else:
        j = dmax
        assert hist[j] == (1 << j) * n * comb(n-j, j) // (n-j) - 2 * (sign < 0 and n % 2 == 0)
    H = [sum(1 << h for h, v in reps.items() if len(v) <= j) for j in range(dmax)]
    mask = (1 << m) - 1
    cache = {}

    def excludes(t, keys, r):
        # Rotate the symmetric ball by t. Check ordinary subset sums,
        # not the carry DP used in the proof.
        if keys not in cache:
            cache[keys] = subsets(m, keys)
        return not cache[keys] & (((H[r] << t) & mask) | (H[r] >> (m-t)))

    count = exceptional = 0
    for t, v in reps.items():
        starts, odd = pack(n, sign, t)
        assert len(v) == len(starts) + odd
        # At fixed t it suffices to check all maximal forbidden radii.
        for a in range(len(v) - 1):
            b = len(v) - 2 - a
            if odd:
                assert sign > 0 and t in (m//3, 2*m//3)
                h = 2*b + 1
                left = frozenset(e for e in E if abs(e) < 1 << h or
                                 ((abs(e).bit_length()-1) % 2 and (e < 0) == (t == m//3)))
                exceptional += 1
            else:
                # Left free arc contains b+1 pairs. Right contains a+1.
                u, v0 = starts[0], starts[b+1]
                left = frozenset(e for e in E if (abs(e).bit_length()-1-u) % n < (v0-u) % n)
            right = frozenset(E) - left
            assert excludes(t, left, a) and excludes(t, right, b), (n, sign, t, a, b)
            count += 1
    print(f"m={m:5}  layers={','.join(str(hist[j]) for j in range(dmax+1)):32}"
          f"  cuts={count:6}  twist={exceptional:2}")
    return count


def field(k):
    # Find an irreducible polynomial with T of exact order 2^k-1.
    q = 1 << k
    M = q-1
    for p in range(q+1, 2*q, 2):
        ex = []
        log = [None] * q
        v = 1
        while v and log[v] is None:
            log[v] = len(ex)
            ex.append(v)
            v = v << 1
            if v >= q:
                v ^= p
        if len(ex) == M and v == 1:
            break
    else:
        raise AssertionError("no primitive polynomial")
    return ex, lambda a, b: ex[(log[a]+log[b]) % M] if a and b else 0


def binary(a, b):
    return (a & b).bit_count() % 2


def protocol(n, sign, a, b):
    """Explicit binary table evaluation, including compression to a fixed basis."""
    m = (1 << n) + sign
    k = n if sign < 0 else 2*n
    ex, mul = field(k)
    roots = ex[::len(ex)//m]
    assert len(set(roots)) == m
    E = tuple(s * (1 << i) for i in range(n) for s in (1, -1))
    reps = distances(m, E)
    assert max(map(len, reps.values())) <= a+b+1
    H = [{h for h, w in reps.items() if len(w) <= r} for r in (a, b)]

    # Public binary bases: coordinate projections of characters.
    bases = []
    for S in H:
        piv = {}
        for e in sorted(S):
            for bit in range(k):
                row = sum(((roots[x*e % m] >> bit) & 1) << x for x in range(m))
                while row:
                    j = row.bit_length()-1
                    if j not in piv:
                        piv[j] = row
                        break
                    row ^= piv[j]
        assert len(piv) == len(S)
        bases.append([v for j, v in sorted(piv.items(), reverse=True)])

    def mask(q):
        z, w = q & ((1 << k)-1), q >> k
        if sign > 0:
            w = z
            for _ in range(n):
                w = mul(w, w)
        coords = {}
        for i in range(n):
            coords[1 << i] = z
            coords[-(1 << i)] = w
            z, w = mul(z, z), mul(w, w)
        return coords

    def shift(x):
        q = roots[x] | ((roots[-x] << n) if sign < 0 else 0)
        Y = mask(q)
        assert all(Y[e] == roots[e*x % m] for e in E)
        return q

    shifts = list(map(shift, range(m)))
    tests = []
    if n <= 3:
        tests = [1 << i for i in range(m)]  # all databases by linearity
        seeds = range(1 << (2*n))
    else:
        tests = [sum((((i+17)**3 % 131) & 1) << i for i in range(m)), 1 << (m//2)]
        seeds = [0, (1 << (2*n))-1, 1905, 6111, 11049]
    cases = 0
    for table in tests:
        enc = [{}, {}]
        for t, w in reps.items():
            weight = 0
            for x in range(m):
                if (table >> x) & 1:
                    weight ^= roots[-t*x % m]
            for r in range(1 << len(w)):
                # The r-set is the part initially written with right masks.
                side = int(r.bit_count() > a)
                rem = r ^ (((1 << len(w))-1) if side else 0)
                sub = rem
                while True:
                    h = sum(e for j, e in enumerate(w) if (sub >> j) & 1) % m
                    keys = tuple(e for j, e in enumerate(w) if not (sub >> j) & 1)
                    assert h in H[side]
                    enc[side][h, keys] = enc[side].get((h, keys), 0) ^ weight
                    if not sub:
                        break
                    sub = (sub-1) & rem

        def answer(q, side):
            Y = mask(q)
            poly = {}
            for (h, keys), v in enc[side].items():
                for e in keys:
                    v = mul(v, Y[e])
                poly[h] = poly.get(h, 0) ^ v
            row = 0
            for h, v in poly.items():
                row ^= sum((mul(v, roots[x*h % m]) & 1) << x for x in range(m))
            msg = 0
            for j, vec in enumerate(bases[side]):
                if (row >> (vec.bit_length()-1)) & 1:
                    row ^= vec
                    msg |= 1 << j
            assert not row and msg < 1 << len(H[side])
            return msg

        beta = [[sum(((v >> x) & 1) << j for j, v in enumerate(basis)) for x in range(m)]
                for basis in bases]
        right = {}
        for q in seeds:
            left = answer(q, 0)
            for x in range(m):
                y = q ^ shifts[x]
                if y not in right:
                    right[y] = answer(y, 1)
                z = binary(beta[0][x], left) ^ binary(beta[1][x], right[y])
                assert z == (table >> x) & 1
                cases += 1
    lens = (2*n, 2*n, len(H[0]), len(H[1]))
    print("PIR", m, lens, sum(lens), "checks", cases)


if __name__ == "__main__":
    print("total cuts", sum(check(n, s) for n in range(3, 14) for s in (-1, 1)))
    for args in [(3,-1,0,0), (3,1,0,1), (7,-1,1,1), (7,1,1,2)]:
        protocol(*args)
