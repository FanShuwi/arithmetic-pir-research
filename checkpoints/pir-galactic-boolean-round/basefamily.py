"""Greatest allowed family on a binary direction set. No libraries needed."""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import or_


def bound(m, h):
    a, b = divmod(m, h)
    return (h-b)*(2**a-1)+b*(2**(a+1)-1)


def span(B):
    s = {0}
    for x in B:
        s |= {v ^ x for v in s}
    return frozenset(s)


def constraints(b, d):
    # The unchosen lines and span of chosen lines must stay the same.
    return [(b.difference(s), span(s)) for s in combinations(b, d)]


def core(family, d):
    incidences = {b: constraints(b, d) for b in family}
    while True:
        counts = Counter(row for rows in incidences.values() for row in rows)
        new = {b: rows for b, rows in incidences.items()
               if all(counts[row] >= 2 for row in rows)}
        if len(new) == len(incidences):
            return set(new)
        incidences = new


def verify_minimum(m, d):
    # Linear change of variables puts one allowed basis at the coordinate basis.
    I = frozenset(1 << i for i in range(m))
    flats = [sum(s) for s in combinations(I, d)]
    extra = sorted(set(range(1, 1 << m)) - I)
    hit = {x: sum(1 << i for i, a in enumerate(flats) if (x & a) == x)
           for x in extra}
    need = (1 << len(flats))-1
    seen, full = 0, 0
    for k in range(bound(m, d-1)-m+1):
        for C in combinations(extra, k):
            seen += 1
            if reduce(or_, (hit[x] for x in C), 0) != need:
                continue
            full += 1
            B = {frozenset(b) for b in combinations(I.union(C), m)
                 if len(span(b)) == (1 << m)}
            A = core(B, d)
            if I in A:
                assert len(I)+k == bound(m, d-1)
                print("m,d", (m, d), "minimum", m+k, "sets visited", seen,
                      "pruning tests", full, "witness extra", C, "core", len(A))
                return
    raise AssertionError("no witness")


def planes(A, B):
    return {frozenset(u + v) for u in combinations(A, 2) for v in combinations(B, 2)}


def example():
    family = planes([1, 2, 3], [4, 8, 12]) | planes([1, 4, 5], [2, 8, 10])
    assert all(len(span(b)) == 16 for b in family)
    assert family == core(family, 3)
    E = set().union(*family)
    S = {1, 10, 12}
    assert len(span(S)) == 8 and E.intersection(span(S)) == S
    assert not any(S <= b for b in family)
    print("allowed bases", len(family), "directions", len(E), "independent flat", sorted(S))


if __name__ == "__main__":
    for h in range(1, 14):
        for m in range(h+1, 101):
            assert bound(m, h) == min(k+2*bound(m-k, h) for k in range(1, h+1))
    print("recurrences checked for h<=13, h<m<=100")
    for args in [(3, 2), (4, 2), (4, 3), (5, 3), (5, 4), (6, 4)]:
        verify_minimum(*args)
    example()
