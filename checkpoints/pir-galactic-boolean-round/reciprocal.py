"""Proof checks for RECIPROCAL.md. Only Python 3 and its standard library."""
from collections import Counter
from functools import reduce, lru_cache
from itertools import combinations
from operator import xor


def total(xs):
    return reduce(xor, xs, 0)


@lru_cache(None)
def powers(h):
    vals = [1]
    while True:
        z = vals[-1] << 1
        if z.bit_length() == h.bit_length():
            z ^= h
        if z == 1:
            return vals
        vals.append(z)


def insert(basis, x):
    while x:
        p = x.bit_length()-1
        if p not in basis:
            basis[p] = x
            return True
        x ^= basis[p]
    return False


def rank(items):
    basis = {}
    return sum(insert(basis, x) for x in items)


def edges(T, F):
    m = len(T)
    adj = [0]*m
    # For delta=j-k check (6) simultaneously for all j.
    for delta in range(1, m//2+1):
        B = {}
        for a in F:
            insert(B, T[a])
            insert(B, T[(a+delta) % m])
        for j, z in enumerate(T):
            while z:
                i = z.bit_length()-1
                if i not in B:
                    break
                z ^= B[i]
            if not z:
                k = (j-delta) % m
                adj[j] |= 1 << k
                adj[k] |= 1 << j
    return adj


def best_set(h, F):
    T = powers(h)
    n = h.bit_length()-1
    adj = edges(T, F)
    best = []

    def visit(P, basis, accepted):
        nonlocal best
        if len(accepted) > len(best):
            best = accepted
            if len(best) == n:
                return True
        if len(accepted) + P.bit_count() <= len(best):
            return False
        order, uncolored, colors = [], P, 0
        while uncolored:
            colors += 1
            available = uncolored
            while available:
                v = available.bit_length()-1
                available ^= 1 << v
                uncolored ^= 1 << v
                available &= ~adj[v]
                order.append((v, colors))
        for v, upper in reversed(order):
            if upper + len(accepted) <= len(best):
                break
            B = basis.copy()
            if insert(B, T[v]) and visit(P & adj[v], B, accepted+[v]):
                return True
            P ^= 1 << v
        return False

    visit((1 << len(T))-1, {}, [])
    assert all(adj[j] >> k & 1 for j, k in combinations(best, 2))
    assert rank(T[j] for j in best) == len(best)
    return best


def sweep(h, r):
    m = len(powers(h))
    hist = Counter()
    for tail in combinations(range(1, m), r-1):
        F = (0, *tail)
        # Normalise under translation, including sets with a stabiliser.
        if any(tuple(sorted((j-i) % m for j in F)) < F for i in F):
            continue
        hist[len(best_set(h, F))] += 1
    print(hex(h), 'period', m, 'number of powers', r,
          'ranks:counts', sorted(hist.items()))
    return hist


def verify_product(T, F, J):
    m = len(T)
    sums = {0}
    S = []
    for j in J:
        more = {(z+j) % m for z in sums}
        if not (sums & more):
            sums |= more
            S.append(j)
    d = len(S)
    assert 2**d == len(sums) <= m
    A = {0}
    for _ in range(2*d-2):
        A |= {(a+b) % m for a in A for b in F}
    B = A | {(a+b) % m for a in A for b in F}
    upper = 1+d*(rank(T[i] for i in A)+rank(T[i] for i in B))
    assert len(J) <= upper
    R = [1]+[T[(s+i) % m] for s in S for i in B]
    R += [T[(2*s+i) % m] for s in S for i in A]
    assert rank(R) == rank(R+[T[(j+sum(S)) % m] for j in J])
    print('dissociated exponents', S, 'span after reduction', rank(R))


def protocol():
    T = powers(0x117)
    n, m = 8, 15
    assert len(T) == m
    F, J = [0, 1, 3, 13], [0, 1, 3, 5, 6, 10, 13, 14]
    assert rank(T[j] for j in J) == n and rank(T[i] for i in F) == 4
    assert len(best_set(0x117, range(4))) == 7
    verify_product(T, F, J)
    # GF(16) with primitive element z satisfying z^4=z+1.
    pw = powers(0x13)
    lg = {x: i for i, x in enumerate(pw)}
    assert len(lg) == m

    def mul(a, b):
        return pw[(lg[a]+lg[b]) % m] if a and b else 0

    def dot(a, b):
        return total(mul(i, j) for i, j in zip(a, b))

    exps = [a for a in range(m)
            if total(pw[(a*i) % m] for i in (0, 1, 2, 4, 8)) == 0]
    V = [[pw[(a*j) % m] for j in J] for a in exps]
    evals = [[pw[(a*j) % m] for j in F] for a in exps]
    assert len(exps) == n
    inv = [row + [int(i == j) for j in range(n)] for i, row in enumerate(V)]
    for i in range(n):
        j = next(j for j in range(i, n) if inv[j][i])
        inv[i], inv[j] = inv[j], inv[i]
        c = pw[-lg[inv[i][i]]]
        inv[i] = [mul(x, c) for x in inv[i]]
        for j in range(n):
            if j != i:
                z = inv[j][i]
                inv[j] = [a ^ mul(z, b) for a, b in zip(inv[j], inv[i])]
    inv = [row[n:] for row in inv]

    # Use binary elimination in the quotient ring to find both banks.
    coeff = {}
    for j in J:
        for k in J:
            if j == k:
                continue
            slots = [T[(i-k) % m] for i in F]+[T[(i-j) % m] for i in F]
            mask = next(a for a in range(256) if
                        total(z for i, z in enumerate(slots) if a >> i & 1) == 1)
            coeff[j, k] = [mask >> i & 1 for i in range(8)]

    def answer(q, D, right):
        msg = [0]*4
        for (j, k), both in coeff.items():
            # p_j/p_k at q or s_k/s_j at r.
            v = mul(pw[(q*(k-j)) % m], D[J.index(k)])
            for i, a in enumerate(both[4:] if right else both[:4]):
                msg[i] ^= v if a else 0
        if right:
            msg.append(dot([pw[(q*j) % m] for j in J], D))
        return msg

    count = 0
    for data in range(1 << n):
        X = [data >> i & 1 for i in range(n)]
        D = [dot(row, X) for row in inv]
        assert [dot(row, D) for row in V] == X
        left = [answer(q, D, False) for q in range(m)]
        right = [answer(r, D, True) for r in range(m)]
        for i, a in enumerate(exps):
            assert sorted((q+a) % m for q in range(m)) == list(range(m))
            for q in range(m):
                R = right[(q+a) % m]
                scalar = total(pw[(-q*j) % m] for j in J)
                got = mul(scalar, R[-1]) ^ dot(evals[i], left[q]) ^ dot(evals[i], R[:4])
                assert got == X[i]
                count += 1
    print('orders of evaluation in exponent coordinates', exps)
    print('J', J, 'F', F, 'decodes', count, 'bits', (4, 4, 16, 20))


if __name__ == '__main__':
    for h, r, goal in [(0x103, 2, 5), (0x103, 3, 7), (0x117, 3, 5),
                       (0x117, 4, 8), (0x10117, 3, 4), (0x10117, 4, 6)]:
        hist = sweep(h, r)
        assert max(hist) == goal
    protocol()
