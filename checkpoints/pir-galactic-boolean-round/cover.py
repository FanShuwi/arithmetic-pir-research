"""Finite checks for the projection argument. Python 3.10+, standard library."""
from collections import Counter
from itertools import combinations, product
from math import log2, sqrt


def coordinates(n, k):
    return [sum(1 << j for j in a)
            for d in range(1, k+1) for a in combinations(range(n), d)]


def power_row(x, masks):
    return sum(1 << j for j, m in enumerate(masks) if x & m == m)


def xor(values):
    r = 0
    for x in values:
        r ^= x
    return r


def make(n, k):
    # Group edges into paths varying k-1 bits per path. The endpoints
    # use a split of the other bits, since the sum along a path is affine.
    masks = coordinates(n, k)
    rows = [power_row(x, masks) for x in range(1 << n)]
    w = 1 << (k-1)
    q = 1 << ((n-k+1)//2)
    out = []

    def total(i):
        return xor(rows[i*w:i*w+w])

    for i in range(1, (1 << n)//w):
        cur = total(i % q)
        end = total(i//q*q) ^ total(0)
        for j in range(w):
            x = i*w+j
            out.append((cur, cur ^ rows[x], x) if j % 2 == 0 else
                       (cur ^ rows[x], cur, x))
            cur ^= rows[x]
        assert cur == end
    assert max(Counter(x for a, b, x in out).values()) == 1
    assert all(a ^ b == rows[x] for a, b, x in out)
    return masks, out


def project(n, k, masks, edges):
    eta = 1 / (1 << (k-1))
    m = len(edges)
    deg = Counter((j, edge[j]) for edge in edges for j in range(2))
    v = len(deg)
    z_hist = Counter()
    pairs = Counter()
    info = [0., 0.]
    weight = [0, 0]
    mean = 0.
    trials = 0
    ind = {x: j for j, x in enumerate(masks)}
    for labs in product(range(1 << n), repeat=k-1):
        trials += 1
        # Form each coordinate of x (l1.x)...(l_{k-1}.x) in the
        # actual monomial basis, cancelling all duplicate supports.
        polys = []
        for i in range(n):
            p = {1 << i}
            for a in labs:
                t = set()
                for j in range(n):
                    if a >> j & 1:
                        for h in p:
                            t.symmetric_difference_update({h | (1 << j)})
                p = t
            polys.append(sum(1 << ind[s] for s in p))
        color = {u: sum(((u[1] & b).bit_count() & 1) << j
                        for j, b in enumerate(polys)) for u in deg}
        mass = Counter()
        for u, count in deg.items():
            mass[color[u]] += count
        mono = Counter()
        seen = set()
        bright = []
        for a, b, x in edges:
            c, d = color[0, a], color[1, b]
            z = int(all((l & x).bit_count() & 1 for l in labs))
            assert c ^ d == x*z
            if z:
                assert (c, d) not in seen
                seen.add((c, d))
                bright.append(x)
                z_hist[x] += 1
            else:
                mono[c] += 1
            info[z] += log2(2*m/mass[c]) + log2(2*m/mass[d])
            weight[z] += 2
        pairs.update(combinations(sorted(bright), 2))
        mean += sum(count*log2(2*count) for count in mono.values())
    assert all(z_hist[x] == trials*eta for _, _, x in edges)
    assert len(pairs) == m*(m-1)//2
    assert all(z == trials*eta**2 for z in pairs.values())
    i0, i1 = [a/b for a, b in zip(info, weight)]
    avg = 2 * mean / weight[0]
    T = log2(2*m)
    assert i1 >= log2(eta*m)/2-1e-8
    assert abs(i0-i1) <= T*sqrt(v/(2*m*eta*(1-eta)))+1e-8
    assert avg <= T-i0+1e-8
    print("n,k,M,V,seeds", n, k, m, v, trials,
          "mono I %.6f cross I %.6f E[log2(2m_c)] %.6f" % (i0, i1, avg))


if __name__ == "__main__":
    for n, k in [(5, 2), (7, 2), (8, 2), (5, 3), (6, 3), (4, 4)]:
        masks, graph = make(n, k)
        project(n, k, masks, graph)
    # Distinct pairs of nonzero binary rank-one directions have distinct sums.
    masks = coordinates(8, 2)
    rows = [power_row(x, masks) for x in range(1, 256)]
    diffs = Counter(a ^ b for a, b in combinations(rows, 2))
    assert max(diffs.values()) == 1
    print("unordered binary rank-one pair sums", len(diffs))
