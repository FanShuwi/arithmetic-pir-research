"""Exact sparse, directed checks for the anchored-flat graph lemma over F3."""
from itertools import product
from math import comb, prod
from random import Random


def rank3(rows):
    basis = {}
    for row in rows:
        values = [v % 3 for v in row]
        for j in sorted(basis):
            if values[j]:
                c = values[j]
                values = [(x-c*y) % 3 for x,y in zip(values,basis[j])]
        j = next((j for j,v in enumerate(values) if v), None)
        if j is not None:
            c = values[j]
            basis[j] = [(v*c) % 3 for v in values]
    return len(basis)


def subspaces(n, k):
    spaces = {frozenset([0])}
    for _ in range(k):
        spaces = {old | frozenset(x^d for x in old)
                  for old in spaces for d in range(1, 1<<n) if d not in old}
    return sorted(spaces, key=sorted)


def check_graphs(n, width, seed):
    rng = Random(seed)
    N = 1<<n
    factors = [v for v in product(range(3),repeat=width) if any(v)]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y)) % 3
    cols = [rng.choice(factors) for _ in range(N)]
    rows = [rng.choice([v for v in factors if dot(v,c)]) for c in cols]
    matrix = [[dot(row,col) for col in cols] for row in rows]
    r = rank3(matrix)
    assert 0 < r <= width
    cases = edges_checked = 0
    for k in range(3):
        for U in subspaces(n,k):
            cosets = sorted({tuple(sorted(x^a for a in U)) for x in range(N)})
            good = []
            for P in cosets:
                z = next((z for z in P if all(matrix[x][z] for x in P)), None)
                if z is not None:
                    good.append((P,z))
            B = [[prod(matrix[x][z] for x in P) % 3 for _,z in good] for P,_ in good]
            D = rank3(B)
            assert D <= comb(r+len(U)-1, len(U))
            assert all(B[i][i] for i in range(len(good)))
            direction_edges = {}
            e = 0
            for j,(Q,zq) in enumerate(good):
                for i,(P,zp) in enumerate(good[:j]):
                    if not (B[i][j] or B[j][i]):
                        continue
                    anchor = zq if B[i][j] else zp
                    assert all(matrix[x][anchor] for x in P+Q)
                    d = min(zp^zq^a for a in U)
                    merged = frozenset(P+Q)
                    assert len(merged) == 2*len(U)
                    assert {anchor^x for x in merged} == U.union(x^d for x in U)
                    merges = direction_edges.setdefault(d,set())
                    assert merged not in merges
                    merges.add(merged)
                    e += 1
            g = len(good)
            assert 2*e*D >= g*(g-D)
            edges_checked += e
            cases += 1
    return cases, edges_checked


if __name__ == "__main__":
    C = E = 0
    for n,width,seed in [(4,2,1),(4,3,2),(5,2,3),(5,3,4),(5,4,5)]:
        c,e = check_graphs(n,width,seed)
        C += c
        E += e
    print(f"F3 anchored-flat lemma: {C} coset graphs; {E} certified oriented merges.")
