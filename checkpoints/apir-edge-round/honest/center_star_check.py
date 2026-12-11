"""Exhaustive true center-star and restricted rank test, F3, n=5."""
from itertools import combinations

n = 5
labels = range(1 << n)
tables = [(0, 1), (2, 3)]  # deliberately no table sees bit 4
J = (0, 4)
gamma = (0, 1)


def bits(z, u):
    return sum(((z >> a) & 1) << j for j, a in enumerate(u))


def query(s):
    return tuple(tuple(sum(s[z] for z in labels if bits(z, u) == a)
                       for a in range(1 << len(u))) for u in tables)


def rank3(rows):
    basis = {}
    for row in rows:
        row = [v % 3 for v in row]
        for p in sorted(basis):
            c = row[p]
            row = [(x - c * y) % 3 for x, y in zip(row, basis[p])]
        if any(row):
            p = next(j for j, x in enumerate(row) if x)
            basis[p] = [(x * pow(row[p], -1, 3)) % 3 for x in row]
    return len(basis)


edges = 0
for theta in labels:
    base = [((z ^ theta).bit_count() % 2) for z in labels]
    center = base.copy()
    center[theta] = 1
    target_query = query(center)
    for i in labels:
        s = center.copy()
        if not s[i]:
            fixed = next(j for j in range(n) if ((i ^ theta) >> j) & 1)
            free = [j for j in range(n) if j != fixed][:3]
            mask = sum(1 << j for j in free)
            for z in labels:
                if (z & ~mask) == (i & ~mask):
                    s[z] ^= 1
        assert s[i] == 1 and query(s) == target_query
        s[i] = 0
        nbr = query(s)
        if bits(i, gamma) == bits(theta, gamma):
            for T, u in zip(nbr, tables):
                for z in labels:
                    for j in J:
                        assert T[bits(z, u)] == T[bits(z ^ (1 << j), u)]
        edges += 1

scores = []
for theta0 in (0, 1):
    score = 0
    for free in range(4):
        zz = [z for z in labels if ((z >> 1) & 1) == 0 and bits(z, (2, 3)) == free]
        ix = [j for j, z in enumerate(zz) if (z & 1) == theta0]
        rows = [[int((z & 1) == 0) for z in zz], [(z >> 4) & 1 for z in zz]]
        outside = [[row[j] for j in range(len(zz)) if j not in ix] for row in rows]
        score += len(ix) - (rank3(rows) - rank3(outside))
    scores.append(score)
assert max(scores) >= 4
print(f'{edges} honest seed-star edges verified, every eligible lookup constant on each J-fiber.')
print(f'Projected kernel dimensions over F3 for the two active colors: {scores}; claimed minimum 4.')
