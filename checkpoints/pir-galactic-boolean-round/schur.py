"""Mixed binary product ranks in SCHUR.md and PATHS.md. Python >=3.10."""
from itertools import product
from math import comb
from functools import cache


def reduced(rows):
    piv = {}
    for r in sorted(rows, reverse=True):
        while r:
            j = r.bit_length()-1
            if j in piv:
                r ^= piv[j]
            else:
                piv[j] = r
                break
    for a in sorted(piv):
        for b in piv:
            if b > a and piv[b] >> a & 1:
                piv[b] ^= piv[a]
    return tuple(sorted(piv.values()))


def star(*sets):
    out = (-1,)
    for W in sets:
        out = reduced({x & y for x in out for y in W})
    return out


def all_spaces(n):
    # BFS through the lattice of subspaces containing the unit.
    one = (1 << n)-1
    seen = {(one,)}
    stack = list(seen)
    while stack:
        W = stack.pop()
        yield W
        if len(W) == n:
            continue
        for x in range(1, 1 << (n-1)):
            Y = reduced(W+(x,))
            if Y not in seen:
                seen.add(Y)
                stack.append(Y)


def fibre(W, n):
    buf = {}
    for j in range(n):
        vx = tuple(w >> j & 1 for w in W)
        buf[vx] = buf.get(vx, 0)+1
    return max(buf.values())


@cache
def F(n, k):
    return sum(int(i.bit_count() <= k) for i in range(n))


def binary():
    count = 0
    for a in range(1, 257):
        for b in range(1, a+1):
            for k in range(1, 10):
                assert F(a, k)+F(b, k-1) >= F(a+b, k)
                count += 1
    print("interval inequalities", count)
    for n, depth in [(4, 4), (5, 3), (6, 3)]:
        # Products with repetitions. Collapse only literally equal spans
        # and identical maximum multiplicities on the previous levels.
        spaces = {W: fibre(W, n) for W in all_spaces(n)}
        pos = {(((1 << n)-1,),0)}
        tests = 0
        for k in range(1, depth+1):
            nxt = set()
            best = [n+1]*(n+1)
            for V, s in pos:
                for W, t in spaces.items():
                    X = star(V, W)
                    cap = max(s, t)
                    tests += 1
                    assert len(X) >= F((n+cap-1)//cap, k)
                    best[cap] = min(best[cap], len(X))
                    nxt.add((X, cap))
            for cap in range(1, n+1):
                assert min(best[1:cap+1]) == F((n+cap-1)//cap, k)
            pos = nxt
        print("spaces", n, len(spaces), "depth", depth, "tested", tests)


def flag(m, sizes):
    # Direct enumeration, with no recursion in the claimed formula.
    p = (m-1).bit_length()
    ends = [p]
    for n in sizes:
        ends.append(ends[-1]+n)
    masks = set()
    for idx in product(*(range(-1, a) for a in ends)):
        u = sum(1 << j for j in set(idx) if j >= 0)
        if u % (1 << p) < m:
            masks.add(u)
    return len(masks)


def prefix_spaces(m, sizes):
    # Enumerate permitted prefix codes at each level, pulling them
    # back to the Cartesian product by repeating columns.
    levels = [m]
    for n in sizes:
        levels.append(levels[-1] << n)
    spaces = []
    for s in levels:
        scale = levels[-1]//s
        U = []
        for W in all_spaces(s):
            if fibre(W, s) > 1:
                continue
            U.append(tuple(sum(((1 << scale)-1) << (scale*i)
                               for i in range(s) if r >> i & 1) for r in W))
        spaces.append(U)
    return spaces


def test_prefix():
    cases = ((2, [1, 0]), (3, [1]), (2, [0, 0, 1]), (1, [1, 1]),
             (3, [0, 1]), (5, [0]), (3, [0, 0]))
    for m, sizes in cases:
        ref = flag(m, sizes)
        W = prefix_spaces(m, sizes)
        ranks = [len(star(*v)) for v in product(*W)]
        print("prefix", m, sizes, "mixed", len(ranks), "min,max", min(ranks), max(ranks))
        assert min(ranks) == ref
    from random import Random
    rng = Random(72913)
    count = 0
    for m, sizes in ((3, [2, 2]), (6, [1, 2]), (2, [3, 1]), (8, [1, 0, 1])):
        floor = flag(m, sizes)
        ranks = []
        svalues = [m]
        for n in sizes:
            svalues.append(svalues[-1] << n)
        for rep in range(101):
            rows = []
            for s in svalues:
                seq = list(range(s))
                if rep:
                    rng.shuffle(seq)
                mul = svalues[-1]//s
                words = [(1 << svalues[-1])-1]
                words += [sum(((1 << mul)-1) << (i*mul)
                               for i, x in enumerate(seq) if x >> j & 1)
                          for j in range((s-1).bit_length())]
                rows.append(words)
            r = len(star(*rows))
            assert r >= floor and (rep or r == floor)
            ranks.append(r)
            count += 1
        print("permuted", m, sizes, "formula,min,max", floor, min(ranks), max(ranks))
    print("permutation tests (including canonical)", count)


def formulas():
    for a in [4, 8, 16, 32, 64, 128]:
        n = 1 << a
        standard = sum(comb(n, i) for i in range(a+2))
        nested = 1 << (a*(a-1)//2)
        print("a", a, "ceil log2 global", (standard-1).bit_length(),
              "nested crude", (nested-1).bit_length())


def adaptive():
    from random import Random
    rnd = Random(1331)
    tests = 0
    # Use row-dependent descendants. Restrict the example to a bound on
    # maximal preimage independent of parent support.
    for n, width, depth in [(7, 3, 3), (16, 5, 2), (37, 6, 3), (128, 8, 2)]:
        vals = []
        for trial in range(32):
            def gen(length):
                if not length:
                    return ((1 << n)-1,)
                g = rnd.sample(range(1, 1 << width), n)
                rows = tuple(sum(1 << j for j, x in enumerate(g) if x >> t & 1)
                             for t in range(width))
                assert fibre(rows, n) == 1
                out = []
                for row in rows:
                    out.extend(row & z for z in gen(length-1))
                return reduced(out)
            R = gen(depth)
            h = 0
            while (4*width)**(h+1) <= n:
                h += 1
            assert len(R) >= F(1 << h, depth)
            vals.append(len(R))
            tests += 1
        print("branching", n, width, depth, min(vals), max(vals))
    print("tree tests", tests)


if __name__ == "__main__":
    binary()
    test_prefix()
    adaptive()
    formulas()
