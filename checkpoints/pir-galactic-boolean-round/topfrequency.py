"""Exact tests for TOP-FREQUENCY and BINARY-MATRICES. Standard library."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from random import Random
from functools import reduce
from operator import xor


def dot(a, b):
    return (a & b).bit_count() % 2


def sign(a, x):
    return 1 - 2 * dot(a, x)


def span(basis):
    s = {0}
    for a in basis:
        s |= {x ^ a for x in s}
    return s


def outer(a, v):
    return sum(v << (3 * i) for i in range(3) if a >> i & 1)


def dual(basis):
    return tuple(next(v for v in range(1, 8)
                      if all(dot(v, b) == (a == b) for b in basis))
                 for a in basis)


def product(a, b):
    g = 0
    for i in range(3):
        for j in range(3):
            if a >> (3 * i + j) & 1:
                g ^= (b >> (3 * j) & 7) << (3 * i)
    return g


def matrices():
    bases = [b for b in combinations(range(1, 8), 3) if len(span(b)) == 8]
    rows = [(u, v) for u in range(1, 8) for v in range(1, 8) if dot(u, v)]
    cols = [tuple(zip(b, dual(b))) for b in bases]
    assert len(rows) == len(cols) == 28
    assert all(sum(pair in c for c in cols) == 3 for pair in rows)
    R = []
    for b in bases:
        # A vector has odd weight in b iff its coordinates in b sum to 1.
        R.append({(u, v): 3 * dot(u, reduce(xor, dual(b)))
                  * dot(v, reduce(xor, b)) - 1 for u, v in rows})
    for i, coeff in enumerate(R):
        assert all((coeff[row] - R[0][row]) % 3 == 0 for row in rows)
        for j, col in enumerate(cols):
            assert sum(coeff[row] for row in col) == 6 * (i == j)
    print("J rows=28 columns=28 degree=3; R J=6 I; R constant mod 3")
    return [tuple(outer(*pair) for pair in c) for c in cols]


def rank(t):
    return len(span([(t >> (3*i)) & 7 for i in range(3)])).bit_length() - 1


def lengths(p, s):
    return tuple((p**m - 1).bit_length() for m in [s, s, 1, s])


def formal(cols):
    D = [a for a in range(512) if rank(a) <= 1]
    assert len(D) == 50
    small = {a ^ b: (a, b) for a, b in combinations(D, 2)}
    terms = {}
    for t in range(512):
        r = rank(t)
        if r < 2:
            terms[t] = [(t,)]
        elif r == 2:
            terms[t] = [small[t]]
        else:
            terms[t] = [tuple(product(u, t) for u in c) for c in cols]
            assert len({tuple(sorted(mon)) for mon in terms[t]}) == 28
        poly = Counter()
        for mon in terms[t]:
            assert all(a in D for a in mon)
            for bits in range(1 << len(mon)):
                kept, shift = [], 0
                for i, a in enumerate(mon):
                    if bits >> i & 1:
                        shift ^= a
                    else:
                        kept.append(a)
                poly[tuple(sorted(kept)), shift] += 1
        assert poly[(), t] % 3 == 1
        assert all(h in D or (not k and h == t) or w % 3 == 0
                   for (k, h), w in poly.items())
        if r <= 2:
            assert poly[(), t] == 1
            assert all(h in D or (not k and h == t) for k, h in poly)
    print("binary ranks", sorted(Counter(map(rank, range(512))).items()))
    for p, c in [(3, 3), (5, 2)]:
        four = lengths(p, len(D))
        print("p", p, "targets", sum(rank(t) <= c for t in terms),
              "lengths", four, "total", sum(four))
    return D, terms


def true_bits(D, terms):
    rng = Random(731)
    f = [rng.randrange(2) for x in range(512)]
    coeff = {t: pow(512, -1, 3) * sum(bit * sign(t, x) for x, bit in enumerate(f)) % 3
             for t in terms}
    polys = [(coeff[t], mon) for t in terms if coeff[t] for mon in terms[t]]

    def eval_f(y):
        ans = 0
        for w, mon in polys:
            for a in mon:
                w *= y[a]
            ans += w
        return ans % 3

    for _ in range(2):
        y = {h: rng.randrange(3) for h in D}
        # For targets of rank 0,1 there are no mixed terms to remove.
        corr = defaultdict(int)
        corr[0] = eval_f(y)
        for weight, mon in polys:
            if len(mon) >= 2:
                for i, a in enumerate(mon):
                    w = weight
                    for b in mon[:i] + mon[i+1:]:
                        w *= y[b]
                    corr[a] += w
        reply = {a: corr[a] % 3 for a in D}
        for x in range(512):
            left = eval_f({a: (y[a] + sign(a, x)) % 3 for a in D})
            right = sum(reply[a] * sign(a, x) for a in D)
            assert (left - right) % 3 == f[x]
    print("p=3: actual replies correct for 2 masks x all 512 addresses")


def windows(p, w, k):
    M = p**w-1
    starts = defaultdict(set)
    for s in range(w):
        for a in range(1, p**k):
            starts[a * pow(p, s, M) % M].add(s)
    freq = sorted(starts)
    h = Counter((a+b) % M for a, b in combinations_with_replacement([0]+freq, 2))
    tested = 0
    for a, b in combinations(freq, 2):
        if any(min((i-j) % w, (j-i) % w) > (1 if k == 1 else 3*k)
               for i in starts[a] for j in starts[b]):
            assert (a+b) % M not in starts and h[(a+b) % M] == 1
            tested += 1
    print("windows", (p, w, k), "labels", len(freq)+1, "unique separated pairs", tested)
    assert tested


if __name__ == "__main__":
    true_bits(*formal(matrices()))
    for example in [(2, 4, 1), (3, 9, 1), (7, 11, 1), (2, 19, 2),
                    (3, 20, 2), (2, 29, 3), (5, 19, 2)]:
        windows(*example)
