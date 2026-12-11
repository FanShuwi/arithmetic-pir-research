"""Exact rational moment reconstruction on true integer-count query edges."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

n = 6
N = 1 << n
d = 2
K = 1 << d
words = range(N)
masks = lambda t: tuple(u for u in words if u.bit_count() <= t)
names, mons = masks(2 * d), masks(d)
v = [[int(z & u == u) for u in mons] for z in words]
qbase = tuple((z.bit_count() & 1) for z in words)
base_cells = {u: sum(qbase[z] for z in words if z & u == u) for u in names}


def moncounts(bits):
    # Each count used is the FULL true table's all-ones key.
    return {u: sum(bits[z] for z in words if z & u == u) for u in names}


def basis(cols):
    B = {}
    for col in cols:
        rem = eliminate(B, col)
        if any(rem):
            p = next(i for i, a in enumerate(rem) if a)
            B[p] = [Q(a, rem[p]) for a in rem]
    return B


def eliminate(B, c):
    c = list(c)
    for p in sorted(B):
        if c[p]:
            a = c[p]
            c = [x - a * y for x, y in zip(c, B[p])]
    return c


def solve(cols, values):
    # columns are independent, solve using exact elementary row operations
    aug = [list(map(Q, a)) + [Q(value)] for a, value in zip(zip(*cols), values)]
    for i in range(len(cols)):
        j = next(j for j in range(i, len(aug)) if aug[j][i])
        aug[i], aug[j] = aug[j], aug[i]
        c = aug[i][i]
        aug[i] = [x / c for x in aug[i]]
        for j, row in enumerate(aug):
            if j != i and row[i]:
                c = row[i]
                aug[j] = [x - c * y for x, y in zip(row, aug[i])]
    assert all(not row[-1] for row in aug[len(cols):])
    return [r[-1] for r in aug[:len(cols)]]


@lru_cache(maxsize=None)
def recover(bits):
    cnt = moncounts(bits)
    m = {u: cnt[u] - base_cells[u] for u in names}
    H = [[m[u | w] for u in mons] for w in mons]
    B = basis(H)
    S = [z for z in words if not any(eliminate(B, v[z]))]
    assert len(S) <= K
    weights = solve([v[z] for z in S], [m[u] for u in mons]) if S else []
    out = {z: a for z, a in zip(S, weights) if a}
    assert out == {z: bits[z] - qbase[z] for z in words if bits[z] != qbase[z]}
    return out


def perturb(positions):
    return tuple(b ^ (z in positions) for z, b in enumerate(qbase))


seeds = [(), (1,), (1,3), (1,3,18), (2,21,47)]
edges = 0
for offsets in seeds:
    bits = perturb(offsets)
    one = recover(bits)
    for i in words:
        edge = set(offsets) ^ {i}
        two = recover(perturb(edge))
        cols = [two.get(z, 0) - one.get(z, 0) for z in words]
        sign = 1 - 2 * bits[i]
        assert cols == [int(z == i)*sign for z in words]
        edges += 1
print('d=2, n=6, K=4, 57 overlapping degree≤4 tables, 22 x 22 signed rational Hankel matrices')
print(f'{len(seeds)} bases of genuine Bernoulli seeds, {edges} full direction checks, {recover.cache_info().currsize} distinct reconstruction calls')
print('All support weights reconstructed exactly; 64 integer column identities checked on each edge.')
