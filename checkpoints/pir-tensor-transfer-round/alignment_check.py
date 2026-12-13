"""Exact check of ALIGN-LIMIT. Compare exponentials of entropies using integers."""
from itertools import product, combinations
from collections import Counter
from math import prod

rows = cols = 2
ys = range(2 ** cols)
us = range(2 ** rows)
def mask(u,y):
    return sum((y if (u >> i) & 1 else 0) << (i * cols) for i in range(rows))
shift = [[mask(u,y) for y in ys] for u in us]
subsets = [s for m in range(1,len(us)+1) for s in combinations(us,m)]
counts = [0]*len(subsets)
num = [0]*len(subsets)
for b in product(range(2 ** (rows*cols)), repeat=len(ys)):
    images = [Counter(b[y] ^ shift[u][y] for y in ys) for u in us]
    # 2^(|ys| H(Y|L_u)) = product of fiber sizes with multiplicity.
    entropy = [prod(z**z for z in image.values()) for image in images]
    assert prod(entropy) <= len(ys)**len(ys)
    sizes = [len(image) for image in images]
    for j,s in enumerate(subsets):
        # The subset entropy check follows by the bound on all rows.
        m = len(s)
        t = prod(sizes[u] for u in s)
        assert t >= len(ys)**(m-1)
        counts[j] += int(t == len(ys)**(m-1))
        w = sum(sizes[u] for u in s)
        assert w**m >= m**m*len(ys)**(m-1)
        num[j] += int(w**m == m**m*len(ys)**(m-1))
assert min(counts) > 0
assert all((n > 0) == (cols % len(s) == 0) for n,s in zip(num,subsets))
print("2 x 2 masks, 65536 complete arrays, all 15 subsets per array")
for m in range(1,5):
    print("m, product equalities, sum equalities",m,
          sorted({(counts[j],num[j]) for j,s in enumerate(subsets) if len(s)==m}))
