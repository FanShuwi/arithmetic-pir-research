"""Checks for CERTIFICATE.md. All counts are integral until the entropy check."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, log2


def waiting():
    cases = 0
    for n in range(1, 9):
        for weights in combinations_with_replacement(range(5), n):
            total = sum(weights)
            mean = sum((F(sum(sum(v) < 4 for v in combinations(weights, j)),
                          comb(n, j)) for j in range(n+1)), F(0))
            lower = F(4*(n+1), 4+total)
            assert mean >= lower
            if set(weights) <= {0, 4}:
                assert mean == lower
            cases += 1
    print("weights multiples of 1/4, sorted cases", cases)


def partitions(points, k):
    if not points:
        yield ()
        return
    x = min(points)
    for z in combinations(sorted(points-{x}), k):
        v = {x, *z}
        for p in partitions(points-v, k):
            yield (tuple(sorted(v)),)+p


def parity(x, block):
    return sum(x >> j & 1 for j in block) % 2


def calibration(n, k):
    records = list(partitions(set(range(n)), k))
    laws = []
    base = list(range(n))
    checks = 0
    for i in base:
        peers = Counter()
        for p in records:
            b = next(w for w in p if i in w)
            s = tuple(j for j in b if j != i)
            peers[s] += 1
            for x in range(1 << n):
                assert parity(x, b) ^ parity(x, s) == (x >> i & 1)
                checks += 1
        jd = {a: F(n-k, n)*v/len(records) for a, v in peers.items()}
        for a in combinations(base, k):
            if i in a:
                jd[a] = F(k, n)/comb(n-1, k-1)
                for x in range(1 << n):
                    raw = tuple(x >> j & 1 for j in a)
                    assert raw[a.index(i)] == x >> i & 1
                    checks += 1
        assert set(jd.values()) == {F(1, comb(n, k))}
        assert len(jd) == comb(n, k)
        laws.append(jd)
    assert all(j == laws[0] for j in laws)
    print("partition n,k", n, k, "partitions", len(records), "raw sets", len(laws[0]), "checks", checks)


def maj(x):
    return int((x & 7).bit_count() >= 2)


def cert(x, j):
    # The predicate fixes x_j and majority on the first three. Fractional
    # certificates in half units. Opposite inputs give constraints.
    bits = sorted({0, 1, 2, j})
    expected = (x >> j & 1, maj(x))
    opp = [y ^ x for y in range(64) if (y >> j & 1, maj(y)) != expected]
    candidates = [v for v in product(range(3), repeat=len(bits)) if all(
        sum(a for a, i in zip(v, bits) if z >> i & 1) >= 2 for z in opp)]
    opt = min(map(sum, candidates))
    sets = list(set(z for z in opp if not any(zz != z and z & zz == zz for zz in opp)))
    dual = max(sum(t) for t in product(range(3), repeat=len(sets)) if all(
        sum(a for a, s in zip(t, sets) if s >> i & 1) <= 2 for i in bits))
    assert dual == opt
    return F(opt, 2), set(opp)


def entropy(p):
    return -sum(x*log2(x) for x in p if x)


def interleaved():
    # B sends maj. Client sends maj with probability 3/4, its complement
    # otherwise, to A. A draws a random pairing, returns its name and
    # parities (in the order directed by that incoming bit). Client uses
    # a peer except with probability 1/6 when it reads its target at B.
    n = 6
    parts = list(partitions(set(range(n)), 1))
    block = {(r, i): next(b for b in p if i in b) for r, p in enumerate(parts) for i in range(n)}
    zeros = Counter()
    tube = defaultdict(Counter)
    costs = Counter()
    other = {}
    for x in range(64):
        for j in range(n):
            f, other[x, j] = cert(x, j)
            costs[f] += 1
        A0 = B0 = None
        for i in range(n):
            A, B = Counter(), Counter()
            for r, p in enumerate(parts):
                peer = next(j for j in block[r, i] if j != i)
                for code, mass in [(maj(x), 3), (1-maj(x), 1)]:
                    ordered = p[::-1] if code else p
                    ans = tuple(parity(x, b) for b in ordered)
                    w = (r, code, ans)
                    for j, h in ((peer, 5), (i, 1)):
                        y = x >> j & 1
                        A[w] += mass*h
                        B[maj(x), j, y] += mass*h
                        if i == 0:
                            tube[w][x] += mass*h
                        out = y if j == i else y ^ ans[ordered.index(block[r, i])]
                        assert out == x >> i & 1
                        zeros["paths"] += 1
            if not i:
                A0, B0 = A, B
            assert A == A0 and B == B0
    k = sum(a*v for a, v in costs.items())/sum(costs.values())
    # Evaluate the two posteriors for the reference target.
    total = sum(sum(t.values()) for t in tube.values())
    delta = 0
    info = 0
    tv = F(0)
    for (r, code, ans), cnt in tube.items():
        p = parts[r][::-1] if code else parts[r]
        ok = {x for x in range(64) if tuple(parity(x, a) for a in p) == ans}
        assert ok == set(cnt)
        prob = F(sum(cnt.values()), total)
        mu = [F(v, sum(cnt.values())) for v in cnt.values()]
        tv += prob*sum(abs(v-F(1, len(ok))) for v in mu)/2
        info += float(prob)*(n-entropy(mu))
        delta += float(prob)*(log2(len(ok))-entropy(mu))
    assert tv > 0 and 0 < delta <= 1 and abs(info-3-delta) < 1e-9
    # Exact suffix certificate probabilities. Their sum lower-bounds
    # information via the chain rule in the zero-error instance.
    suffix = []
    for m in range(1, n+1):
        num = 0
        for (x, j), ops in other.items():
            for s in combinations(range(n), m):
                mask = sum(1 << t for t in s)
                num += not any(z & mask == z for z in ops)
        suffix.append(F(num, len(other)*comb(n, m)))
    assert (n-k)/(1+k) <= sum(suffix) <= info
    print("B-A-B", zeros["paths"], "paths, k", k, "TV between actual and uniform posterior", tv)
    print("posterior KL", round(delta, 8), "information", round(info, 8),
          "certified suffix sum", sum(suffix), "lower", (n-k)/(k+1))


if __name__ == "__main__":
    waiting()
    for n, k in [(6, 1), (6, 2), (8, 3), (9, 2)]:
        calibration(n, k)
    interleaved()
