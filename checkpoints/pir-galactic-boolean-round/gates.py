"""Exhaust small flip identities and check the algebra of the variable collapse."""
from collections import Counter, defaultdict
from itertools import product
from math import comb


def parity(items):
    return {s for s, n in Counter(items).items() if n % 2}


def verify(poly):
    q = Counter()
    for term in poly:
        for j in range(1 << len(term)):
            if j != (1 << len(term))-1:
                q[tuple(x for i, x in enumerate(term) if j >> i & 1)] += 1
    assert {s for s, n in q.items() if n % 2} == {()}


def polynomials(m):
    # One orientation of every complementary pair, P(0)=0.
    end = (1 << m)-1
    for x in range(1 << (end//2)):
        table = [0]*(end+1)
        table[end] = 1
        for j in range(1, end//2+1):
            table[j] = x >> (j-1) & 1
            table[end-j] = 1-table[j]
        for i in range(m):
            b = 1 << i
            for j in range(1 << m):
                if b & j:
                    table[j] ^= table[j-b]
        yield {tuple(i for i in range(m) if s >> i & 1) for s in range(end+1) if table[s]}


def collapse(poly, weights, marks, q):
    """Use a subgraph: join the contributors to each fixed derivative coefficient."""
    original = set(marks)
    W = list(weights)
    # A label is (index in the initial assignment, number of doublings).
    sources = [(i, 0) for i in range(len(W))]
    length = []
    while True:
        d = max(map(len, poly))
        length.append(d)
        assert all(marks.intersection(a) for a in poly)
        if d == 1:
            t = min(poly)[0]
            i, k = sources[t]
            assert i in original and W[t] == weights[i]*(2**k) % q
            return tuple(length), t, W[t]
        fields = defaultdict(list)
        for a in poly:
            if len(a) == d:
                for j in range(d):
                    fields[a[:j]+a[j+1:]].append(a[j])
        part = list(range(len(W)))
        for v in fields.values():
            assert len(v) % 2 == 0
            labels = {part[i] for i in v}
            lead = min(labels, key=lambda i: (i not in marks, i))
            part = [lead if i in labels else i for i in part]
        # Collapse polynomial in ordinary powers, before splitting the bits.
        merged = parity(tuple(sorted(part[i] for i in a)) for a in poly)
        assert all(all(j % 2 == 0 for j in Counter(a).values())
                   for a in merged if len(a) == d)
        digits = [[(i, j) for i, k in Counter(a).items()
                   for j in range(k.bit_length()) if (k >> j) & 1] for a in merged]
        levels = sorted({s for a in digits for s in a})
        idx = {x: j for j, x in enumerate(levels)}
        W = [W[i]*(2**j) % q for i, j in levels]
        sources = [(sources[i][0], sources[i][1]+j) for i, j in levels]
        marks = {k for k, (i, j) in enumerate(levels) if i in marks}
        poly = {tuple(sorted(idx[x] for x in a)) for a in digits}
        verify(poly)
        assert max(map(len, poly)) < d


def gates():
    for m in [3, 4, 5]:
        tests = inputs = 0
        hist = Counter()
        for poly in polynomials(m):
            verify(poly)
            inputs += 1
            if min(map(len, poly)) == 1:
                continue
            for bits in range(1, 1 << m):
                mark = {i for i in range(m) if bits >> i & 1}
                if not all(mark.intersection(a) for a in poly):
                    continue
                tests += 1
                chain, _, _ = collapse(poly, [2**i for i in range(m)], mark, 127)
                hist[chain] += 1
        print("arity", m, "identities", inputs, "pruned marked cases", tests,
              "degree paths", sorted(hist.items()))


def cubic():
    poly = {(0, 3), (1, 3), (2, 3), (0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)}
    # Every choice of marked set meeting all terms of the cancellation example.
    count = 0
    for s in range(1, 16):
        marked = {i for i in range(4) if s >> i & 1}
        if all(marked.intersection(a) for a in poly):
            path, _, v = collapse(poly, [7, 28, 56, 15], marked, 105)
            count += 1
            assert v in (7, 14, 28, 56, 15, 30, 60)
    print("cubic", path, "markings", count)
    # Exact quotient test in three cyclic groups.
    z = 0
    for q in [3, 4, 5]:
        for w in product(range(q), repeat=4):
            vals = {sum(w[i] for i in a) % q for a in poly}
            if len(vals) == 1:
                for mark in [{0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}]:
                    assert collapse(poly, w, mark, q)[2] in vals
                    z += 1
    print("equal-weight marked tests", z)


def budget():
    tests = 0
    for j in range(1, 101):
        for d in [2, 3, 5, 9, 127, 2**100]:
            for k in range(0, min(d, j+1)+1):
                if k > 1 and j*(k-1) > comb(j+1, 2):
                    continue
                cost = 2**j  # all inexpensive terms together, in units of 4db
                if k == 1:
                    cost += j*(2**(j-1))
                if k >= 2:
                    i = j-k+1
                    assert comb(j+1, 2)-j*(k-1) <= comb(i+1, 2)
                    cost += k*(i+1)*(2**i)
                assert cost <= (j+1)*(2**j)
                tests += 1
    print("triangular budget checks", tests)


if __name__ == "__main__":
    gates()
    cubic()
    budget()
