"""Replay the true-neighbor, heavy-mass inequality with exact probabilities."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

rows, cols = 2, 3
n = rows * cols
names = list(product(range(4), range(2)))
seeds = list(product(range(4), range(4)))
left_mass = Counter((mask, int(coin == 3)) for mask, coin in seeds)
den = len(seeds)
edges = []
for row, col in product(range(rows), range(cols)):
    pairs = [((v, int(c == 3)), (v ^ (1 << row), int(c == 3))) for v, c in seeds]
    assert Counter(left for left, _ in pairs) == left_mass
    assert Counter(right for _, right in pairs) == left_mass
    edges.append(set(pairs))

tests = 0
for s in range(1, len(names) + 1):
    for a in combinations(names, s):
        tau = Fraction(sum(left_mass[x] for x in a), den)
        neighborhoods = [{y for x, y in ep if x in a} for ep in edges]
        for nbh in neighborhoods:
            assert sum(left_mass[y] for y in nbh) >= tau * den
        for t in (1, 2):
            expected_hits = Fraction()
            for bt in product(names, repeat=t):
                probability = Fraction(1)
                for y in bt:
                    probability *= Fraction(left_mass[y], den)
                captured = sum(not nbh.isdisjoint(bt) for nbh in neighborhoods)
                assert captured <= cols * (len(a) + len(set(bt)))
                expected_hits += probability * captured
            assert n * (1 - (1 - tau) ** t) <= expected_hits <= cols * (s + t)
            tests += 1
print(f"{tests} exact left-table/sample-size tests; {n} distinct targets with 16 genuine seeds each")
