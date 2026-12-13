"""Odd-cycle tests. No external packages or inputs."""
from collections import deque
from itertools import product
from math import comb


def dclose(vectors, mod):
    seen = set(vectors)
    todo = list(seen)
    while todo:
        p = todo.pop()
        z = tuple(2*i % m for i, m in zip(p, mod))
        if z not in seen:
            seen.add(z)
            todo.append(z)
    return seen


def shortest(E, allowed, mod):
    # BFS on the two parity copies gives the shortest odd closed walk.
    vertices = sorted(E)
    ind = {v: i for i, v in enumerate(vertices)}
    adj = []
    for v in vertices:
        x = {tuple((j-i) % m for i, j, m in zip(v, w, mod)) for w in allowed}
        adj.append([ind[u] for u in x if u in ind])
    best = len(E)+2
    for i in range(len(E)):
        if not adj[i]:
            continue
        q = deque([2*i])
        dist = {2*i: 0}
        while q:
            a = q.popleft()
            if dist[a]+1 >= best:
                break
            parity = 1-(a & 1)
            for v in adj[a//2]:
                b = 2*v+parity
                if b in dist:
                    continue
                dist[b] = dist[a]+1
                if b == 2*i+1:
                    best = dist[b]
                    q.clear()
                    break
                q.append(b)
    assert best <= len(E)
    return best


def floor_log_three_halves(h):
    j = 0
    while 3**(j+1) <= h*2**(j+1):
        j += 1
    return j


def walk(B, k=None):
    mod = (3*B, 3*B, 3)
    def pt(x, y, c):
        return (x % mod[0], y % mod[1], c % 3)
    steps = [1]*B if k is None else [4**i for i in range(k)]
    assert sum(steps) == B
    x, y = B, 0
    vertices = [pt(x, y, 2)]
    for dx, dy in ([(0, t) for t in steps]+[(-t, 0) for t in steps*2]+[(0, -t) for t in steps]):
        vertices.append(pt(max(-dx, 0)-x, max(-dy, 0)-y, 2))
        x, y = x+dx, y+dy
        vertices.append(pt(x, y, 2))
    assert (x, y) == (-B, 0)
    E = dclose(vertices, mod)
    H = {pt(0, 0, 0), pt(-1, 0, 0), pt(0, -1, 0)}
    if k is not None:
        H = dclose(H, mod)
        assert len(H) == 4*k+1 and len(E) <= 2*k*(8*k+1)
    allowed = {pt(-a, -b, 1-c) for a, b, c in H}
    assert not E & allowed
    assert all(a in (B, 2*B) or b in (B, 2*B) for a, b, _ in E)
    assert all(tuple((i+j) % m for i, j, m in zip(u, v, mod)) in allowed
               for u, v in zip(vertices, vertices[1:]+vertices[:1]))
    # Exact girth within the single gate model.
    length = shortest(E, allowed, mod)
    assert length <= len(vertices)
    if k is None:
        assert length >= 2*B-1
    else:
        assert 3+(length-1)*(1+floor_log_three_halves(len(H))) >= k
    print("literal" if k is None else "closed", B if k is None else k,
          "u,h", len(E), len(H), "witness", len(vertices), "shortest", length)


def signed():
    for k in range(1, 9):
        n = 2*k
        m = (1 << n)-1
        dist = {0: 0}
        q = deque([0])
        while q:
            v = q.popleft()
            for i in range(n):
                for w in ((v+(1 << i)) % m, (v-(1 << i)) % m):
                    if w not in dist:
                        dist[w] = dist[v]+1
                        q.append(w)
        assert dist[m//3] == k == dist[2*m//3]
    print("signed distances to both alternating words", list(range(1, 9)))


def interval():
    for r in (2, 4, 8, 16, 32, 64):
        n = 2*r-1
        intervals = [frozenset((i*(r-1)+t) % n for t in range(r-1)) for i in range(n)]
        assert len(set(intervals)) == n
        assert all(not u & v for u, v in zip(intervals, intervals[1:]+intervals[:1]))
    print("majority via consecutive intervals", "thresholds 2 through 64 by doubling")


def dimensions():
    # Check the stopping bound and maximal dissociated covering on all oriented
    # pairs of nonempty sets in two small groups.
    for n in [7, 8]:
        sets = [tuple(j for j in range(n) if m >> j & 1) for m in range(1, 1 << n)]
        tested = 0
        worst = 0
        for A in sets:
            L = []
            sums = {0}
            for a in A:
                x = (a-A[0]) % n
                added = {(v+x) % n for v in sums}
                if sums.isdisjoint(added):
                    L.append(x)
                    sums |= added
            diffs = {(a-b) % n for a, b in product(A, repeat=2)}
            assert set(L) <= diffs
            span = {sum(t*y for t, y in zip(z, L)) % n for z in product(range(-2, 3), repeat=len(L))}
            assert diffs <= span
            for B in sets:
                h = len({(a+b) % n for a, b in product(A, B)})
                b = (h-1).bit_length()+1
                assert len(L)*len(B) <= 2*b*h
                if len(L) >= b:
                    assert comb(len(L), b)*len(B)**(b-1) <= h**b
                tested += 1
                worst = max(worst, len(L))
        print("dimension pairs mod", n, tested, "largest greedy set", worst)


if __name__ == "__main__":
    interval()
    dimensions()
    for b in (3, 5, 7, 17, 31):
        walk(b)
    for j in (2, 3, 5, 8, 12, 16, 24):
        walk((4**j-1)//3, j)
    signed()
