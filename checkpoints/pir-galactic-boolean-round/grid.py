"""Exact F_2 certificates. No packages or network. Use python3 without -O."""
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random


def toggle(s, obj):
    if obj in s:
        s.remove(obj)
    else:
        s.add(obj)


def bits(v):
    while v:
        yield (v & -v).bit_length()-1
        v &= v-1


def shift(poly, n):
    # Expand the edge substitutions one at a time. Tuples are H,I,J.
    out = set()
    for h, x, z in poly:
        terms = [(0, x, z)]
        for b in bits(h):
            i, j = divmod(b, n)
            terms = [new for a, u, v in terms for new in
                     ((a | (1 << b), u, v), (a, u | (1 << i), v | (1 << j)))]
        for term in terms:
            toggle(out, term)
    return out


def orbit(m, n, seed):
    # The fourth row or sixth column is fixed when present.
    h, x, z = seed
    for a, b in product(range(3), range(5)):
        def row(i):
            return (i+a) % 3 if i < 3 else i

        def col(j):
            return (j+b) % 5 if j < 5 else j

        yield (sum(1 << (row(e//n)*n+col(e % n)) for e in bits(h)),
               sum(1 << row(i) for i in bits(x)), sum(1 << col(j) for j in bits(z)))


def read_seeds(m, n):
    path = Path(__file__).with_name(f'grid-{m}{n}.txt')
    return [tuple(map(int, line.split())) for line in path.read_text().splitlines()]


def low(poly, index, bound):
    return {d for d in poly if d[index].bit_count() <= bound}


def target(m, n):
    return {(0, (1 << m)-1, (1 << n)-1)}


def check(m, n, p, q, t=1, r=1):
    assert low(p, 2, t) == p and low(q, 1, r) == q
    for h, x, z in p | q:
        assert h < 1 << (m*n) and x < 1 << m and z < 1 << n
    assert (shift(p, n) ^ q) == target(m, n)
    assert (shift(q, n) ^ p) == target(m, n)
    print(f'{m}x{n} t={t} r={r} P={len(p)} Q={len(q)}',
          f'edge-degree={max(h.bit_count() for h, x, z in p | q)}')


def certificate(m, n):
    seeds = read_seeds(m, n)
    k = set()
    for seed in seeds:
        for term in orbit(m, n, seed):
            toggle(k, term)
    assert k == low(low(k, 1, 1), 2, 1)
    q = low(shift(k, n), 1, 1)
    p = low(shift(q, n), 2, 1)
    print(f'{len(seeds)} seeds -> K={len(k)}')
    check(m, n, p, q)
    return p, q


def color(m, c):
    # color 0 is direct z, other colors are V rows
    sizes = [(1 << c)-1] + [1 << (c+i) for i in range(m)]
    n = sum(sizes)
    p = set()

    def rec(j, slots, h, z):
        if j == len(sizes):
            p.add((h, 0, z))
            return
        for subset in combinations(slots, sizes[j]):
            index = sum(1 << i for i in subset)
            more = index << ((j-1)*n) if j else 0
            rec(j+1, [s for s in slots if s not in subset],
                h | more, z if j else index)
    rec(0, list(range(n)), 0, 0)
    q = shift(p, n) ^ target(m, n)
    check(m, n, p, q, sizes[0], m-1)
    return p, q


def recurse(m, n):
    # Simultaneously take all m row differences. Dummy column = 1 if needed.
    p = {(0, 0, (1 << n)-1)}
    for i in range(m):
        new = set()
        for h, x, z in p:
            slots = list(bits(z))
            if len(slots) % 2 == 0:
                slots.append(None)
            for j in range(1+len(slots)//2):
                if comb(len(slots)-1-j, len(slots)//2) % 2 == 0:
                    continue
                for direct in combinations(slots, j):
                    nz = sum(1 << d for d in direct if d is not None)
                    nh = sum(1 << (i*n+d) for d in slots if d is not None and d not in direct)
                    nx = (1 << i) if None in slots and None not in direct else 0
                    toggle(new, (h | nh, x | nx, nz))
        p = new
    q = shift(p, n) ^ target(m, n)
    check(m, n, p, q, n >> m, m-1)


def direct_checks():
    # Check the one-row coefficient formula at every subset size.
    pascal = [[1]]
    for _ in range(513):
        a = pascal[-1]
        pascal.append([u ^ v for u, v in zip(a+[0], [0]+a)])
    for t in range(257):
        for size in range(1, 2*t+2):
            lhs = sum(pascal[size][j]*pascal[2*t-j][t]
                      for j in range(min(t+1, size))) % 2
            assert lhs == int(size == 2*t+1)
    print('one-row binomial identities for t=0..256')
    for m, n in [(1, 4), (2, 6), (2, 10), (3, 5), (3, 7)]:
        recurse(m, n)
    color(3, 0)


def evaluate(p, w, y, z):
    return sum(h & w == h and x & y == x and d & z == d for h, x, d in p) % 2


def exercise(m, n, pair):
    # All 2^9 assignments. Also check local affine output (constant + linear coefficients).
    rng = Random(100*m+n)
    p, q = pair
    for y, z in product(range(1 << m), range(1 << n)):
        w = rng.getrandbits(m*n)
        v = w ^ sum(z << (n*i) for i in bits(y))
        def by_mask(poly, mask, local, remote, is_p):
            # In each server computation only local variables are substituted.
            coeffs = 0
            for h, x, d in poly:
                a, b = (x, d) if is_p else (d, x)
                if a & local == a and h & mask == h:
                    coeffs ^= 1 if not b else b << 1
            return (coeffs & (1 | (remote << 1))).bit_count() % 2
        left = by_mask(p, v, y, z, True)
        right = by_mask(q, w, z, y, False)
        assert left == evaluate(p, v, y, z)
        assert right == evaluate(q, w, y, z)
        assert (left ^ right) == int(y+1 == 1 << m and z+1 == 1 << n)
    print(f'{m}x{n} checked {1 << (m+n)} direct evaluations with sampled masks')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    direct_checks()
    exercise(2, 7, color(2, 1))
    for u, v in [(3, 6), (4, 5)]:
        exercise(u, v, certificate(u, v))
