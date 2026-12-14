"""Exact finite checks for LAYERS.md. Python 3.10+, standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod, factorial
from random import Random


def rank(rows, p):
    basis = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            z = v[i]
            if not z:
                continue
            if i not in basis:
                inv = pow(z, -1, p)
                basis[i] = tuple(y*inv % p for y in v)
                break
            v = [(a-z*b) % p for a, b in zip(v, basis[i])]
    return len(basis)


@lru_cache(None)
def phi(x, j, p):
    return tuple(prod(z) % p for z in combinations(x, j))


def edge(a, b, x, i, p):
    y = tuple((v-(i == k)) % p for k, v in enumerate(x))
    return (a, b), i, (x, y)


def local(graph):
    stars = defaultdict(list)
    for t, (v, i, x) in enumerate(graph):
        for s in (0, 1):
            stars[s, v[s]].append((t, i, x[s]))
    return stars


def delete(graph, h, k, p):
    # Search all subsets at every local star. Return the very first deletion.
    for (s, v), items in local(graph).items():
        labels = sorted({i for _, i, _ in items})
        for j in range(k+1):
            r = rank([phi(x, j, p) for _, _, x in items], p)
            for c in range(1, len(labels)+1):
                if c >= h[s, j]*r:
                    break
                for drop in combinations(labels, c):
                    after = rank([phi(x, j, p) for _, i, x in items if i not in drop], p)
                    if c < h[s, j]*(r-after):
                        return {t for t, i, _ in items if i in drop}
    return set()


def verify(graph, n, p, k, h):
    # Check exact difference map, projected growth, both quotient bounds.
    prev = 1
    losses = 0
    for j in range(k+1):
        coords = list(combinations(range(n), j))
        dim = len(coords)
        rows = [[phi(x[s], j, p) for _, _, x in graph] for s in (0, 1)]
        all_rows = rows[0] + rows[1]
        d = rank(all_rows, p)
        assert d >= prev
        cuts = [[t for t, (_, a, _) in enumerate(graph) if a == i] for i in range(n)]
        both = [[rows[s][t] for t in cut for s in (0, 1)] for cut in cuts]
        side = [rank(a, p) for a in rows]
        for s in (0, 1):
            # Identity, opposite-side quotient and a separate coordinate quotient.
            unit = [tuple(int(a == 0) for a in range(dim))]
            for kernel in ([], rows[1-s], unit):
                r0 = rank(kernel, p)
                total = rank(rows[s] + kernel, p) - r0
                sliced = sum(rank([rows[s][t] for t in cut]+kernel, p)-r0 for cut in cuts)
                assert sliced >= h[s,j]*total
            assert h[1-s, j]*(d-side[s]) <= j*d
        used = sum(rank(z, p) for z in both)
        trunc = 0
        lost = 0
        for i, cut in enumerate(cuts):
            keep = [m for m, S in enumerate(coords) if i not in S]
            def project(vec):
                return tuple(vec[m] for m in keep)
            trunc += rank([project(row) for row in both[i]], p)
            lost += d-rank([project(row) for row in all_rows], p)
            if j < k:
                new = list(combinations(range(n), j+1))
                for t in cut:
                    x, y = graph[t][2]
                    dif = [(a-b) % p for a, b in zip(phi(x, j+1, p), phi(y, j+1, p))]
                    expected = [prod(x[a] for a in S if a != i) % p if i in S else 0 for S in new]
                    assert dif == expected
        assert used-trunc <= lost <= j*d
        losses += used-trunc
        assert used >= max(h[s,j]*side[s] for s in (0, 1))
        prev = Q(trunc, j+1)
    return losses


def finite():
    rng = Random(314159)
    for p in (2, 3, 5):
        kept = deleted = losses = 0
        for trial in range(48):
            n, k = 5, 3
            graph = []
            # Repeated labels, asymmetric stars, and nonuniform endpoint dimensions.
            for a in range(3):
                w = tuple(rng.randrange(p) for _ in range(n))
                for i in range(n):
                    for repeat in range(1 + (a == i)):
                        x = w if trial%2 == 0 else tuple(rng.randrange(p) for _ in range(n))
                        graph.append(edge(a, rng.randrange(3), x, i, p))
            h = {(s,j): Q(rng.randrange(3, 8), 5) for s in (0,1) for j in range(k+1)}
            while (bad := delete(graph, h, k, p)):
                deleted += len(bad)
                graph = [e for t, e in enumerate(graph) if t not in bad]
            if graph:
                kept += 1
                losses += verify(graph, n, p, k, h)
        assert deleted and kept and losses
        print(f"F_{p} random: surviving graphs={kept}/48 deleted edges={deleted} projection losses={losses}")


def cube():
    # In the complete scalar graph the local stopping condition holds for h=n.
    # Directly check stable-graph identities, without assuming (4) for this h.
    for p, n in ((2, 6), (3, 4)):
        k = 3
        h = {(s,j): n for s in (0,1) for j in range(k+1)}
        graph = []
        for x in product(range(p), repeat=n):
            for i in range(n):
                y = tuple((a-(i == j)) % p for j, a in enumerate(x))
                graph.append(edge(x, y, x, i, p))
        assert not delete(graph, h, k, p)
        # All vectors at one vertex coincide, so no rank drop until all n labels go.
        assert verify(graph, n, p, k, h) == sum(j*comb(n,j) for j in range(k+1))
        print(f"F_{p} scalar: edges={len(graph)} full ranks={[comb(n,j) for j in range(k+1)]}")


def both_costs():
    # Compare (7) and its finite non-log version against (5) with rational arithmetic.
    checks = 0
    for L, a, b, k in product((25, 40, 64, 120), (1, 3, 20, 50), (1, 4, 25, 130), range(1, 17)):
        n, mass = 1 << L, Q(7, 9)
        B = {(s,j): comb(w+j-1,j) for s,w in enumerate((a,b)) for j in range(k+1)}
        if 16*k*(k+1)*max(B.values()) > mass*n:
            continue
        h = {key: mass*n/(4*(k+1)*v) for key,v in B.items()}
        assert sum(h[t]*B[t] for t in B) < mass*n
        f = prod((max(h[s,j]*(1-j/h[1-s,j]) for s in (0,1))-j)/(j+1) for j in range(k))
        small = prod(min(B[s,j] for s in (0,1)) for j in range(k))
        for s in (0,1):
            rhs = (mass*n/(8*(k+1)))**k / (2*factorial(k)*small*B[s,k])
            assert (1-k/h[1-s,k])*f/B[s,k] >= rhs
            checks += 1
    print(f"rational parameter inequalities={checks}")


if __name__ == "__main__":
    finite()
    cube()
    both_costs()
