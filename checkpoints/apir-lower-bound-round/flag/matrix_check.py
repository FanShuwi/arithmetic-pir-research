"""Exact test of bilateral cleaning on the joint edges of a private three-row matrix query."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

N = 4
d = 3
directions = (1, 2, 4, 7)
sites = tuple(product(range(1 << N), repeat=d))


def span(rows):
    out = {0}
    for row in rows:
        out |= {a ^ row for a in out}
    return frozenset(out)


def right(site, i):
    return tuple(row ^ ((1 << i) if (directions[i] >> j) & 1 else 0)
                 for j, row in enumerate(site))


def kernel(rows):
    return frozenset(a for a in range(1 << N)
                     if all(not ((a & row).bit_count() % 2) for row in rows))


if __name__ == "__main__":
    banks = {q: span(q) for q in sites}
    table = Counter()
    for i in range(N):
        assert {right(q, i) for q in sites} == set(sites)
        for q in sites:
            U, V = banks[q], banks[right(q, i)]
            assert any((a ^ (1 << i)) in V for a in U)
            table[(len(U).bit_length()-1, len(V).bit_length()-1,
                   len(U & V).bit_length()-1)] += 1
    print("seeds per target", len(sites), "named full marginals uniform on both roles")
    print("full private edges", sum(table.values()), "with ranks 3,3 and intersection 2", table[3, 3, 2])
    reports = []
    for J in combinations(range(N), 2):
        rows = [1 << j for j in range(N) if j not in J]
        K = kernel(rows)
        small = {q: banks[q] & K for q in sites}
        good = exact = failures_elsewhere = 0
        for i in J:
            for q in sites:
                Q = right(q, i)
                U, V = banks[q], banks[Q]
                T = U & V
                if (len(U), len(V), len(T)) != (8,8,4):
                    continue
                # Surjectivity of the common two-row map on T.
                if len(T & K) == 1:
                    good += 1
                    assert len(small[q]) == len(small[Q]) == 2
                    assert any((a ^ (1 << i)) in small[Q] for a in small[q])
                    exact += 1
                elif not any((a ^ (1 << i)) in small[Q] for a in small[q]):
                    failures_elsewhere += 1
        reports.append((J,good,exact,failures_elsewhere))
    print("target subsets; certified clean edges; exact recovered; genuine misses outside event")
    for row in reports:
        print(*row)
    assert sum(x[1] for x in reports) > 0
    assert sum(x[3] for x in reports) > 0
    # A more aggressive one-row cap makes unequal-prefix honest edges visible.
    # The general theorem uses slack for its probability bound.
    for J in combinations(range(N), 2):
        rows = [1 << j for j in range(N) if j not in J]
        prefixes = [kernel(rows[:h]) for h in range(3)]
        ranks = {q: len(U).bit_length()-1 for q,U in banks.items()}
        h = {q: max(0,r-1) for q,r in ranks.items()}
        clean = {q: U & prefixes[h[q]] for q,U in banks.items()}
        unequal = total = 0
        for i in J:
            for q in sites:
                Q = right(q,i)
                H = max(h[q],h[Q])
                T = banks[q] & banks[Q]
                if len(T)//len(T & prefixes[H]) != (1 << H):
                    continue
                total += 1
                unequal += h[q] != h[Q]
                assert len(clean[q]) <= 2 and len(clean[Q]) <= 2
                assert any((a ^ (1 << i)) in clean[Q] for a in clean[q])
        assert unequal > 0
        print("own prefixes", J, "jointly surjective", total, "unequal lengths", unequal)
