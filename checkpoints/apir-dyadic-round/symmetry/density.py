"""Sharp partial-recovery example on true moment queries including a mixed moment."""
from collections import Counter
from itertools import product

m = 8
states = list(product(range(m), repeat=4))
for target in product(range(2), repeat=2):
    a, b = target
    direction = (1, a, b, a*b)
    right = Counter()
    successes = 0
    for x in states:
        y = tuple((u+v) % m for u,v in zip(x,direction))
        right[y] += 1
        successes += (x[1] % 2, x[2] % 2) == target
    assert len(right) == len(states) and set(right.values()) == {1}
    assert successes * 4 == len(states)
    print(f"target {target}, {successes}/{len(states)} integer unit edges, right marginal uniform")
