"""Exact Boolean slot checks and exterior products, using Python integers."""
from itertools import combinations
from random import Random


def insert(piv, vector, representation):
    while vector:
        k = vector.bit_length()
        if k not in piv:
            piv[k] = vector, representation
            return True
        v, r = piv[k]
        vector ^= v
        representation ^= r
    return False


def solve(piv, v):
    z = 0
    while v:
        x, r = piv[v.bit_length()]
        v ^= x
        z ^= r
    return z


def walsh(a):
    k = 1
    while k < len(a):
        for u in range(0, len(a), 2*k):
            for j in range(u, u+k):
                a[j], a[j+k] = a[j] + a[j+k], a[j] - a[j+k]
        k *= 2
    return a


def check(n):
    N = 1 << n
    points = range(N)
    X = [sum((x >> j & 1) << x for x in points) for j in range(n)]
    slots = X[:n-1] if n >= 3 else []
    if n == 4:
        slots.append((X[0] & X[1]) ^ (X[2] & X[3]))
    k = len(slots)
    m = n + k + 1
    one = (1 << N) - 1
    affine = [one] + X
    piv, ranks, offsets = {}, [], []
    for i, theta in enumerate([one] + slots):
        if i:
            co = solve(piv, theta)
            assert co.bit_length() <= i * (n+1)
            offsets.append(co)
        for j, r in enumerate(affine):
            insert(piv, theta & r, 1 << (i*(n+1)+j))
        ranks.append(len(piv))
    assert ranks[-1] == N - 1
    assert all(v.bit_count() % 2 == 0 for v, _ in piv.values())
    shifts = [0]
    for off in offsets:
        shifts += [s ^ off for s in shifts]

    def name(u, co, y, p):
        out = u
        for i in range(k + 1):
            poly = (co >> (i*(n+1))) & ((1 << (n+1))-1)
            value = ((poly & (2*u+1)).bit_count() & 1)
            out |= (value ^ (p if i == 0 else y >> (i-1) & 1)) << (i+n)
        return out

    tests = range(1 << N) if n <= 3 else [0] + [1 << i for i in points]
    odd = 0
    for f in tests:
        g = []
        for a in range(1 << m):
            u = a & (N-1)
            b = (f >> u) ^ (a >> n)
            for i, theta in enumerate(slots):
                b ^= (theta >> u) & (a >> (n+1+i))
            g.append(b & 1)
        if f.bit_count() & 1:
            assert all(w % N == 0 for w in walsh([1-2*b for b in g]))
            odd += 1
        seen = [set() for _ in points]
        for x in points:
            dx = f ^ sum((f >> (x ^ u) & 1) << u for u in points)
            c = solve(piv, dx)
            for y, s in enumerate(shifts):
                for p in range(2):
                    a = [name(t ^ x, c ^ s, y, p) for t in points]
                    for t in points:
                        assert g[a[t]] ^ p == (f >> t & 1)
                        seen[t].add(a[t])
                        low = t & -t
                        assert a[t] == a[t ^ low] ^ a[low] ^ a[0]
        assert all(len(h) == 1 << m for h in seen)
    C = m + n + (n+1)*(k+1) + 1 + 1
    print("slots", n, ranks, "m", m, "C", C, "words", len(tests),
          "odd", odd, "runs", len(tests) << (n+m))


def exterior(n, rng):
    # Rank every homogeneous layer until full, without a support assumption.
    numbers = []
    for k in range(2, n):
        forms = [sum(1 << j for j in v)
                 for v in combinations(range(n), k - 1)]
        rows = {sum(1 << j for j in v): i
                for i, v in enumerate(combinations(range(n), k))}
        piv = {}
        for count in range(1, 2001):
            value = rng.getrandbits(len(forms))
            prod = [0]*n
            for rem, term in enumerate(forms):
                if (value >> rem) & 1:
                    for j in range(n):
                        if not (term >> j) & 1:
                            prod[j] ^= 1 << rows[term | (1 << j)]
            for v in prod:
                insert(piv, v, 0)
            if len(piv) == len(rows):
                numbers.append(count)
                break
        else:
            raise AssertionError("rank shortfall")
    print("wedge", n, numbers, "total", sum(numbers),
          "dimension lower", ((1 << n)-3)//n)


if __name__ == "__main__":
    for i in (2, 3, 4):
        check(i)
    rng = Random(27053)
    for n in (5, 6, 7, 8, 9, 10, 11, 12):
        exterior(n, rng)
